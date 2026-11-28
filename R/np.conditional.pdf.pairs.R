# Explicit experimental fixed-bandwidth conditional density pairs inference.
.np_conditional_pdf_pairs_admit <- function(bws, method, law, calibration, gradients,
                                             quantreg, proper, pointwise, simultaneous) {
  sensitivity <- identical(simultaneous, "scale-sensitivity")
  kernel <- bws[["cykertype", exact = TRUE]]
  mixed <- bws$xncon == 1L && identical(kernel, "gaussian") &&
    ((bws$xnord == 1L && identical(bws$oxkertype, "liracine")) ||
     (bws$xnuno == 1L && identical(bws$uxkertype, "aitchisonaitken")))
  profile <- bws$xndim == 2L &&
    ((bws$xncon == 2L && kernel %in% c("gaussian", "epanechnikov", "uniform")) || mixed) &&
    is.null(simultaneous) && !any(is.finite(c(bws$cxkerlb, bws$cxkerub)))
  epanechnikov.profile <- profile && bws$xncon == 2L &&
    identical(kernel, "gaussian") && identical(bws$cxkertype, "epanechnikov")
  scalar.gaussian <- bws$xndim == 1L && bws$xncon == 1L && identical(kernel, "gaussian") &&
    is.null(simultaneous) && !any(is.finite(c(bws$cxkerlb, bws$cxkerub)))
  spec <- npConditionalRegEngineSpec(bws, where = "conditional density pairs bands")
  if (method != "bootstrap" || !identical(law, "inid") || !identical(calibration, "default") ||
      !is.null(pointwise) || (!is.null(simultaneous) && !sensitivity) ||
      isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
      !.np_conditional_scalar_level(bws, spec, require.lc.label = TRUE, profile = profile) ||
      (!profile && (bws$xndim != 1L || bws$xncon != 1L)) || bws$yndim != 1L || bws$yncon != 1L ||
      !identical(bws$type, "fixed") || (!identical(bws$cxkertype, "gaussian") && !epanechnikov.profile) ||
      bws$cxkerorder != 2L || bws$cykerorder != 2L ||
      any(is.finite(c(bws$cykerlb, bws$cykerub))) ||
      !(scalar.gaussian || profile || identical(kernel, "epanechnikov") || (identical(kernel, "uniform") && sensitivity)))
    stop(paste0("conditional density pairs-score requires an inid percentile bootstrap, ",
      "fixed local-constant Gaussian2 X and Epanechnikov2 Y, or uniform Y ",
      "with simultaneous='scale-sensitivity', and one continuous X and Y without gradients or projection; ",
      "two continuous unbounded Gaussian2 predictors admit Gaussian2, Epanechnikov2 or uniform responses with ordinary pairs-score controls; ",
      "central profiles with two continuous Epanechnikov2 predictors admit a Gaussian2 response; ",
      "a Gaussian2 response also admits one continuous Gaussian2 predictor and one Li-Racine ordered or Aitchison-Aitken unordered predictor; ",
      "one unbounded Gaussian2 predictor and Gaussian2 response admit pointwise pairs-score percentiles"), call. = FALSE)
  TRUE
}

.np_conditional_pdf_pairs_prepare <- function(x, y, grid, h, alpha, response.kernel, sensitivity, conditioning = NULL) {
  gx <- unique(grid$x)
  gy <- unique(grid$y)
  ix <- match(grid$x, gx)
  iy <- match(grid$y, gy)
  if (is.null(conditioning)) dx <- outer(x, gx, "-")
  else group <- match(gx, conditioning$targets)
  dy <- abs(outer(y, gy, "-"))
  uniform <- identical(response.kernel, "uniform")
  peak <- if (uniform) .5 else .75/sqrt(5)
  layer <- function(factor) {
    hx <- factor*h[1L]
    hy <- factor*h[2L]
    if (is.null(conditioning)) {
      weights <- dnorm(dx/hx)
      mass <- colSums(weights)
      if (any(!is.finite(mass) | mass <= 0))
        stop("conditional density has zero or nonfinite predictor mass", call. = FALSE)
      weights <- sweep(weights, 2L, mass, "/")
    } else {
      weights <- if (factor == 1) conditioning$main else conditioning$wide
      weights <- weights[, group, drop = FALSE]
    }
    response <- if (uniform) (dy < hy) * (.5/hy) else
      peak/hy * pmax(1 - (dy/hy)^2/5, 0)
    list(weights = weights, numerator = weights[, ix, drop = FALSE] * response[, iy, drop = FALSE])
  }
  main <- layer(1)
  wide <- layer(sqrt(2))
  center <- 2*colSums(main$numerator) - colSums(wide$numerator)
  # On each support segment a signed donor is constant or affine in squared
  # distance. Its extrema occur at zero or either kernel's support boundary.
  a <- 2*main$weights/h[2L]
  b <- wide$weights/(sqrt(2)*h[2L])
  middle <- (a - b)*peak
  side <- -b * if (uniform) peak else peak/2
  lower <- pmin(middle, side, 0)
  ranges <- pmax(middle, side, 0) - lower
  span <- colSums(ranges)
  if (any(!is.finite(span) | span <= 0))
    stop("conditional density donor range is undefined", call. = FALSE)
  q <- sweep(ranges, 2L, span, "/")
  bounds <- list(lower = colSums(lower)[ix], span = span[ix],
                 q = q[, ix, drop = FALSE], qmax = apply(q, 2L, max)[ix])
  pilot <- if (sensitivity)
    2*colSums(layer(.75)$numerator) - colSums(layer(.75*sqrt(2))$numerator)
  else center
  list(plan = list(density = TRUE, ix = ix, w = main$weights, jw = wide$weights, main = main$numerator,
                   wide = wide$numerator, center = center),
       score = .np_conditional_range_interval(center, bounds, "sharp-score", alpha),
       pilot = pilot)
}

.np_conditional_pdf_pairs_bands <- function(center, original, pilot, point, cuts, raw, se,
                                             h, grid, B, alpha, bytes, kernel, sensitivity, family.size) {
  joint <- cbind(lower = pmin(center - raw, point[, 1L], pilot - raw),
                 upper = pmax(center + raw, point[, 2L], pilot + raw))
  bonf <- cbind(lower = pmin(center + cuts[1L, ], joint[, 1L]),
                upper = pmax(center + cuts[4L, ], joint[, 2L]))
  list(center = center, original = original, se = se,
       bands = list(pointwise = point, simultaneous = joint, bonferroni = bonf),
       critical = raw, critical.raw = raw, critical.units = "density",
       alpha = alpha, B = B, physical.bandwidth = h, grid = grid, law = "inid",
       correction = "pairs-score", calibration = "percentile",
       primary = "signed two-scale conditional density with percentile and sharp-score pointwise hull",
       conditioning = "selected bandwidths fixed; pairs resample X and Y together",
       endpoint.construction = if (sensitivity)
         "whole-grid absolute maximum around both the corrected center and its 0.75-scale sensitivity center, with outward nesting"
         else "whole-grid absolute maximum around the corrected center, with outward nesting",
       scope = paste("experimental fixed local-constant conditional density, Gaussian2 X and", kernel, "Y"),
       resolution.limited = B*alpha/(2*family.size) < 1, estimated.numerical.bytes = bytes)
}

# Sharp ranges of a two-scale signed Gaussian density at a fixed predictor
# profile. Zero donor weights are legal as long as total predictor mass is positive.
.np_conditional_gaussian_pdf_profile <- function(y, grid, hy, alpha, conditioning) {
  z <- .np_conditional_pairs_context(NULL, y, grid, NULL, conditioning)
  gy <- unique(grid$y)
  iy <- match(grid$y, gy)
  dy <- outer(y, gy, "-")
  main <- z$w[, z$ix, drop=FALSE] * dnorm(dy, sd=hy)[, iy, drop=FALSE]
  wide <- z$jw[, z$ix, drop=FALSE] * dnorm(dy, sd=sqrt(2)*hy)[, iy, drop=FALSE]
  center <- 2*colSums(main) - colSums(wide)
  a <- 2*z$w/hy
  b <- z$jw/(sqrt(2)*hy)
  middle <- (a-b)*dnorm(0)
  extreme <- middle
  # For t = (y - Y_i)/hy the nonzero stationary points solve
  # t^2 = 4*log(2*a/b). A one-sided surviving term peaks at zero.
  positive <- which(a>0 & b>0)
  radius2 <- 4*(log(2) + log(a[positive]) - log(b[positive]))
  at <- positive[radius2>0]
  u <- sqrt(radius2[radius2>0])
  extreme[at] <- a[at]*dnorm(u) - b[at]*dnorm(u/sqrt(2))
  lower <- pmin(middle, extreme, 0)
  ranges <- pmax(middle, extreme, 0) - lower
  span <- colSums(ranges)
  if (any(!is.finite(span) | span<=0))
    stop("conditional density donor range is undefined", call.=FALSE)
  q <- sweep(ranges, 2L, span, "/")
  bounds <- list(lower=colSums(lower)[z$ix], span=span[z$ix],
                 q=q[, z$ix, drop=FALSE], qmax=apply(q,2L,max)[z$ix])
  list(plan=list(density=TRUE, ix=z$ix, w=z$w, jw=z$jw, main=main, wide=wide, center=center),
       score=.np_conditional_range_interval(center, bounds, "sharp-score", alpha))
}


# At a fixed target, both beta kernels peak at that target. After division
# by their respective peaks the fitted kernel is the square of the wide one.
.np_conditional_beta_pdf_range <- function(main, wide) {
  if (any(!is.finite(main)) || any(!is.finite(wide)) || any(main < 0) || any(wide < 0))
    stop("unrepresentable signed beta density range", call. = FALSE)
  minimum <- rep(1, length(main))
  inside <- main > wide / 2
  minimum[inside] <- (wide[inside] / main[inside]) / 2
  list(lower = minimum * (main * minimum - wide), upper = pmax(0, main - wide))
}

.np_conditional_beta_pdf_profile <- function(y, grid, h, alpha, conditioning, bounds) {
  span <- diff(bounds)
  if (length(bounds) != 2L || !is.finite(span) || span <= 0 ||
      any(y < bounds[1L] | y > bounds[2L]) || any(grid$y < bounds[1L] | grid$y > bounds[2L]))
    stop("beta density requires responses and targets inside known finite support", call. = FALSE)
  targets <- unique(grid$y)
  iy <- match(grid$y, targets)
  unit <- (targets - bounds[1L]) / span
  upper <- (bounds[2L] - targets) / span
  donor <- (y - bounds[1L]) / span
  z <- .np_conditional_pairs_context(NULL, y, grid, h, conditioning)
  layer <- function(width) {
    precision <- (span / width)^2
    if (!is.finite(precision) || precision <= 0)
      stop("beta density bandwidth exceeds representable precision", call. = FALSE)
    a <- 1 + unit * precision
    b <- 1 + upper * precision
    response <- vapply(seq_along(targets), function(i) dbeta(donor, a[i], b[i]) / span, numeric(length(y)))
    list(response = response, peak = dbeta(unit, a, b) / span)
  }
  first <- layer(h[2L])
  second <- layer(sqrt(2) * h[2L])
  main <- z$w[, z$ix, drop = FALSE] * first$response[, iy, drop = FALSE]
  wide <- z$jw[, z$ix, drop = FALSE] * second$response[, iy, drop = FALSE]
  center <- 2 * colSums(main) - colSums(wide)
  score <- matrix(0, length(center), 2L)
  for (i in seq_along(center)) {
    limits <- .np_conditional_beta_pdf_range(2 * z$w[, z$ix[i]] * first$peak[iy[i]],
                                            z$jw[, z$ix[i]] * second$peak[iy[i]])
    ranges <- limits$upper - limits$lower
    total <- sum(ranges)
    if (!is.finite(total) || total <= 0)
      stop("undefined signed beta density range", call. = FALSE)
    q <- matrix(ranges / total, ncol = 1L)
    score[i, ] <- .np_conditional_range_interval(center[i], list(lower = sum(limits$lower),
      span = total, q = q, qmax = max(q)), "sharp-score", alpha)
  }
  list(plan = list(density = TRUE, ix = z$ix, w = z$w, jw = z$jw,
                   main = main, wide = wide, center = center), score = score, pilot = center)
}
