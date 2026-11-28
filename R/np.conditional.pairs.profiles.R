# Map every pair of coordinates, retaining factor levels and formula order.
.np_conditional_profile_rows <- function(ex) {
  first <- match(ex[[1L]], unique(ex[[1L]]))
  if (ncol(ex) == 1L)
    return(list(index = first, first = !duplicated(first)))
  second <- match(ex[[2L]], unique(ex[[2L]]))
  key <- first + as.double(nrow(ex)) * (second - 1)
  list(index = match(key, unique(key)), first = !duplicated(key))
}

.np_conditional_profile_weights <- function(bws, x, ex) {
  h <- .npcdhat_physical_bandwidth(bws, "x")
  g <- untangle(x)
  wide <- h * ifelse(g$icon, sqrt(2), 2)
  upper <- rep(Inf, length(h))
  upper[g$iuno] <- vapply(x[g$iuno], function(v) 1 - 1 / nlevels(v), numeric(1L))
  upper[g$iord] <- 1
  if (any(!is.finite(wide)) || any(wide > upper))
    stop("widened categorical bandwidth is outside the fitted kernel's domain", call. = FALSE)
  weights <- function(width) {
    kbw <- .npcdhat_retained_kbandwidth(bw = width, ckertype = bws$cxkertype,
      ckerorder = bws$cxkerorder, bwtype = bws$type, bwscaling = FALSE,
      ckerbound = bws$cxkerbound, ckerlb = bws$cxkerlb, ckerub = bws$cxkerub,
      ukertype = bws$uxkertype, okertype = .np_density_okertype(bws$oxkertype),
      nobs = nrow(x), xdati = g, xnames = names(x))
    mat <- .np_conditional_literal_density_matrix(kbw, x, ex, "normal")
    total <- rowSums(mat)
    if (any(!is.finite(total)) || any(total <= 0) || any(mat < 0))
      stop("undefined conditioning mass on the requested panel", call. = FALSE)
    t(mat / total)
  }
  list(targets = seq_len(nrow(ex)), main = weights(h), wide = weights(wide))
}

.np_conditional_profile_inference <- function(bws, x, y, ex, ey, B, alpha, pointwise, simultaneous = NULL, density = FALSE, band = NULL) {
  bounded.response <- .np_conditional_bounded_response_profile(bws)
  compact.density <- density && ncol(x) == 2L && identical(bws$cxkertype, "epanechnikov")
  beta.profile <- ncol(x) == 2L && identical(bws$cxkertype, "beta")
  partial <- if (ncol(x) == 2L && bws$xncon == 2L)
    .np_conditional_partial_profile_scopes(bws$cxkertype, bws$cykertype, !density)
  response.profile <- ncol(x) == 2L && bws$xncon == 2L &&
    bws$cykertype %in% c("beta", "epanechnikov", "uniform") &&
    (!density || length(partial) > 0L || identical(bws$cxkertype, "beta") || identical(bws$cykertype, "beta") ||
       (compact.density && identical(bws$cykertype, "epanechnikov")))
  bounded.radial <- ncol(x) == 2L && bws$xncon == 2L &&
    bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform") &&
    bws$cxkerbound %in% c("fixed", "range")
  if (bounded.response || compact.density || beta.profile || response.profile || bounded.radial) {
    for (j in seq_along(x)) {
      if (bounded.radial &&
          (min(x[[j]], ex[[j]]) < bws$cxkerlb[j] || max(x[[j]], ex[[j]]) > bws$cxkerub[j]))
        stop("conditional profile data and targets must lie inside each fitted predictor support", call. = FALSE)
      limits <- quantile(x[[j]], c(.1, .9), names = FALSE)
      if (min(ex[[j]]) < limits[1L] || max(ex[[j]]) > limits[2L])
        stop(if ((bounded.response || response.profile || bounded.radial) && density) "conditional density profiles require both predictors within their sample deciles; use xtrim=0.1 or interior targets"
             else if (bounded.response || response.profile || bounded.radial) "conditional CDF profiles require both predictors within their sample deciles; use xtrim=0.1 or interior targets"
             else if (beta.profile) "beta conditional profiles require both predictors within their sample deciles; use xtrim=0.1 or interior targets"
             else "Epanechnikov conditional density profiles require both predictor coordinates within their sample deciles; use xtrim=0.1 or interior targets", call. = FALSE)
    }
  }
  coordinates <- .np_conditional_profile_rows(ex)
  grid <- data.frame(x = coordinates$index, y = ey[[1L]])
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  continuous <- which(vapply(x, is.numeric, logical(1L)))
  h <- c(hx[continuous[1L]], hy)
  training <- x[[continuous[1L]]]
  allocation <- .np_conditional_workspace(training, y[[1L]], grid, h, B, TRUE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)
  response.kernel <- if (density || response.profile || bounded.response) bws$cykertype else "gaussian"
  if (npLogicalOption("np.largeh", TRUE)) {
    tol <- getOption("np.largeh.rel.tol", 1e-3)
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= .1)
      stop("invalid np.largeh.rel.tol", call. = FALSE)
    cutoff <- sqrt(2) * sqrt(-2 * log(1 - tol))
    x.cutoff <- if (identical(bws$cxkertype, "epanechnikov")) sqrt(2 * tol) else cutoff
    near <- vapply(continuous, function(j) diff(range(x[[j]], ex[[j]])) <= x.cutoff * hx[j], logical(1L))
    y.cutoff <- switch(response.kernel, uniform=sqrt(2), epanechnikov=sqrt(2 * tol), cutoff)
    # On the finite radial-response LC route, native XY and X sums both
    # retain their literal continuous kernel factors at either fitted width.
    if (!bounded.response && ((!beta.profile && any(near)) ||
        (!identical(response.kernel, "beta") && diff(range(y[[1L]], ey[[1L]])) <= y.cutoff * hy)))
      stop(if (density) "conditional density inference does not admit the near-constant kernel substitution" else
        "experimental conditional CDF inference does not admit the near-constant kernel substitution", call. = FALSE)
  }
  .np_conditional_runtime_admit(nrow(x), allocation$B)
  prepare <- function() .np_conditional_profile_weights(bws, x, ex[coordinates$first, , drop = FALSE])
  separate.peaks <- density && bounded.radial && bounded.response &&
    response.kernel %in% c("epanechnikov", "uniform") && all(is.finite(c(bws$cykerlb, bws$cykerub)))
  # The previously qualified one-sided-X, fitted-Y interval keeps its original endpoints.
  scale.hull <- separate.peaks && identical(response.kernel, "uniform") &&
    identical(bws$cxkertype, "gaussian") &&
    (is.null(band) || band %in% c("pointwise", "all")) &&
    !(identical(bws$cykerbound, "range") &&
      all(xor(is.finite(bws$cxkerlb), is.finite(bws$cxkerub))))
  answer <- .np_conditional_pairs_score(training, y[[1L]], grid, h, allocation$B, alpha,
    original = NULL, bytes = allocation$estimated.bytes, tile.size = allocation[["tile.size"]],
    pointwise = pointwise, profile.weights = prepare, simultaneous = simultaneous, density = density,
    response.kernel = response.kernel,
    compact.cdf.profile = response.profile && !density,
    separate.peaks = separate.peaks, scale.hull = scale.hull,
    fitted.response.bounds = bounded.response && identical(bws$cykerbound, "range"),
    response.bounds = if (bounded.response || identical(response.kernel, "beta")) c(bws$cykerlb, bws$cykerub))
  if (density && ncol(x) == 1L) {
    answer$scope <- "experimental pointwise LC conditional density, one Gaussian2 predictor and a Gaussian2 response"
    answer$bands <- answer$bands["pointwise"]
    answer$critical <- answer$critical.raw <- NULL
    answer$endpoint.construction <- "pointwise hull of sharp-score and signed basic pairs limits"
    answer$resolution.limited <- B * alpha / 2 < 1
  }
  if (!density && ncol(x) == 1L)
    answer$scope <- sprintf("experimental LC conditional CDF, fixed %s2 X and Gaussian2 Y; positive mass in all requested pairs", bws$cxkertype)
  if (density && length(continuous) == 1L && ncol(x) == 2L) {
    discrete <- if (bws$xnord == 1L) "ordered Li-Racine" else "unordered Aitchison-Aitken"
    answer$scope <- paste("experimental LC conditional density, one Gaussian2 predictor, one",
                          discrete, "predictor and a Gaussian2 response")
  }
  if (compact.density)
    answer$scope <- "experimental LC conditional density, two fixed Epanechnikov2 predictors within their sample deciles and a Gaussian2 response"
  if (beta.profile)
    answer$scope <- paste("experimental LC conditional", if (density) "density" else "CDF",
                          "with two fixed-bandwidth beta2 predictors on known finite intervals and a Gaussian2 response")
  if (response.profile)
    answer$scope <- sprintf("experimental fixed-bandwidth LC conditional %s, two %s2 predictors and a %s2 response; central predictor profiles",
                            if (density) "density" else "CDF", bws$cxkertype, response.kernel)
  if (bounded.response) {
    partial <- NULL
    fitted.bounds <- identical(bws$cykerbound, "range")
    support <- if (fitted.bounds) "its fitted sample range" else if (all(is.finite(c(bws$cykerlb, bws$cykerub))))
      "a known finite interval" else "a declared half-line"
    answer$scope <- sprintf("experimental fixed-bandwidth conditional %s with two Gaussian predictors within their sample deciles and a %s response on %s",
                            if (density) "density" else "CDF", response.kernel, support)
    fixed <- if (fitted.bounds) "fitted response support held fixed in all pairs draws" else
      "declared response support held fixed in all pairs draws"
    answer$conditioning <- paste(answer$conditioning, fixed, sep = "; ")
  }
  if (bounded.radial) {
    scopes <- .np_conditional_bounded_profile_scopes(bws, !density)
    if (!("all" %in% scopes)) partial <- scopes
    response <- if (bounded.response) sprintf("a %s2 response on %s", response.kernel, support)
    else if (identical(response.kernel, "beta"))
      "a beta2 response on a known finite interval" else
      sprintf("an unbounded %s2 response", if (identical(response.kernel, "gaussian")) "Gaussian" else response.kernel)
    predictor <- if (identical(bws$cxkertype, "gaussian")) "Gaussian" else bws$cxkertype
    answer$scope <- sprintf("experimental fixed-bandwidth conditional %s with two bounded %s2 predictors within their sample deciles and %s",
                            if (density) "density" else "CDF", predictor, response)
    answer$conditioning <- paste(answer$conditioning, "fitted predictor supports held fixed in all pairs draws", sep = "; ")
  }
  if (separate.peaks && identical(response.kernel, "epanechnikov"))
    answer$endpoint.construction <- paste(answer$endpoint.construction,
      "finite-support Epanechnikov density score bounded by the separate fitted and pilot peaks", sep = "; ")
  if (length(partial)) {
    answer$bands <- answer$bands[partial]
    if (!("simultaneous" %in% partial))
      answer$critical <- answer$critical.raw <- answer$critical.units <- NULL
    answer$scope <- paste(answer$scope, paste(partial, collapse = " and "), sep = "; ")
    answer$endpoint.construction <- "jackknife center; hull of sharp-score and signed basic pairs limits"
    if ("bonferroni" %in% partial)
      answer$endpoint.construction <- paste(answer$endpoint.construction,
        "Bonferroni order-statistic limits include the common maximum-deviation envelope", sep = "; ")
    if (!is.null(answer$range.construction))
      answer$endpoint.construction <- paste(answer$endpoint.construction, answer$range.construction, sep = "; ")
    if (identical(band, "pointwise")) {
      answer$resolution.scope <- band
      answer$resolution.limited <- B * alpha / 2 < 1
    }
  }
  if (separate.peaks && identical(response.kernel, "uniform"))
    answer$endpoint.construction <- paste(answer$endpoint.construction,
      "Hoeffding protection from signed uniform donor ranges over the finite target family", sep = "; ")
  if (scale.hull)
    answer$endpoint.construction <- paste(answer$endpoint.construction,
      "pointwise sensitivity to the fitted and wider response scales, bounded by the simultaneous band", sep = "; ")
  answer$physical.bandwidth <- c(hx, hy)
  answer$grid <- cbind(ex, ey)
  answer
}

# The response density is target-normalized; the CDF integrates each donor
# over the known support. Both use the same paired counts and conditioning weights.
.np_conditional_bounded_radial_profile <- function(y, grid, h, alpha, conditioning,
                                                  kernel, bounds, density, fitted.bounds = FALSE, separate.peaks = FALSE, family.size = NULL, scale.hull = FALSE) {
  lo <- bounds[1L]
  hi <- bounds[2L]
  if (length(bounds) != 2L || anyNA(bounds) || !any(is.finite(bounds)) || lo >= hi ||
      any(y < lo | y > hi) || any(grid$y < lo | grid$y > hi))
    stop("bounded radial pairs require responses and targets inside the fitted support", call. = FALSE)
  z <- .np_conditional_pairs_context(NULL, y, grid, h, conditioning)
  target <- unique(grid$y)
  iy <- match(grid$y, target)
  cdf <- switch(kernel, gaussian=pnorm, epanechnikov=.np_conditional_epan_cdf,
                uniform=function(u) punif(u,-1,1))
  if (density) {
    pdf <- switch(kernel, gaussian=dnorm, epanechnikov=function(u) .75/sqrt(5)*pmax(1-u*u/5,0),
                  uniform=function(u) .5*(abs(u)<1))
    layer <- function(width) {
      mass <- cdf((hi-target)/width) - cdf((lo-target)/width)
      if (any(!is.finite(mass) | mass <= sqrt(.Machine$double.eps)))
        stop("unresolved density normalization on the declared response interval", call. = FALSE)
      observed <- pdf(outer(y,target,"-")/width)
      list(observed=sweep(observed,2L,width*mass,"/"), peak=pdf(0)/(width*mass))
    }
  } else {
    donor <- y
    layer <- function(width) {
      a <- (lo-donor)/width
      b <- (hi-donor)/width
      mass <- cdf(b)-cdf(a)
      if (any(!is.finite(mass) | mass <= sqrt(.Machine$double.eps)))
        stop("unresolved donor probability on the declared response interval", call. = FALSE)
      v <- vapply(target,function(t) {
        if (t==lo) return(numeric(length(donor)))
        if (t==hi) return(rep.int(1,length(donor)))
        u <- (t-donor)/width
        if ((t-lo)<=(hi-t)) (cdf(u)-cdf(a))/mass else 1-(cdf(-u)-cdf(-b))/mass
      }, numeric(length(donor)))
      list(observed=v)
    }
  }
  first <- layer(h[2L])
  second <- layer(sqrt(2)*h[2L])
  w <- z$w[,z$ix,drop=FALSE]
  jw <- z$jw[,z$ix,drop=FALSE]
  main <- w*first$observed[,iy,drop=FALSE]
  wide <- jw*second$observed[,iy,drop=FALSE]
  center <- 2*colSums(main)-colSums(wide)
  score <- matrix(0,length(center),2L)
  scale.interval <- if (scale.hull) matrix(NA_real_, length(center), 2L)
  half <- any(!is.finite(bounds))
  joint.protection <- 0
  score.interval <- function(lower, upper, idx, allowance = NULL) {
    ranges <- upper-lower
    if (!is.null(allowance)) {
      lower <- lower-allowance
      ranges <- ranges+2*allowance
    }
    totals <- colSums(ranges)
    if (any(!is.finite(totals) | totals<=0))
      stop("undefined signed range on the response support", call. = FALSE)
    q <- sweep(ranges,2L,totals,"/")
    .np_conditional_range_interval(center[idx],list(lower=colSums(lower),
      span=totals,q=q,qmax=apply(q,2L,max)),"sharp-score",alpha)
  }
  for (j in seq_along(target)) {
    idx <- which(iy==j)
    if (!density && !fitted.bounds && (target[j]==lo || target[j]==hi)) {
      score[idx,] <- as.numeric(target[j]==hi)
      next
    }
    a <- 2*w[,idx,drop=FALSE]
    b <- jw[,idx,drop=FALSE]
    if (density) {
      a <- a*first$peak[j]
      b <- b*second$peak[j]
      if (separate.peaks || (half && kernel %in% c("gaussian", "uniform"))) {
        outer <- score.interval(-b, a, idx)
        if (separate.peaks && identical(kernel, "uniform")) {
          # A donor contributes zero, -b or a-b under the nested windows.
          # Its range is max(a,b). Scale columns before squaring their ranges.
          ranges <- pmax(a, b)
          peak <- apply(ranges, 2L, max)
          if (any(!is.finite(peak) | peak <= 0) || length(family.size) != 1L ||
              !is.finite(family.size) || family.size < 1)
            stop("undefined finite-family uniform density protection", call. = FALSE)
          size <- peak * sqrt(colSums(sweep(ranges, 2L, peak, "/")^2) / 2)
          margin <- size * sqrt(log(2) - log(alpha))
          joint.protection <- max(joint.protection, size * sqrt(log(2 * family.size) - log(alpha)))
          if (scale.hull) {
            # Both normalized weights are positive and bounded by the signed range peak.
            factor <- peak * sqrt((log(2) - log(alpha)) / 2)
            main.radius <- (factor / 2) * sqrt(colSums(sweep(a, 2L, peak, "/")^2))
            wide.radius <- factor * sqrt(colSums(sweep(b, 2L, peak, "/")^2))
            fitted.mean <- colSums(main[, idx, drop = FALSE])
            wide.mean <- colSums(wide[, idx, drop = FALSE])
            scale.interval[idx, 1L] <- pmin(fitted.mean - main.radius, wide.mean - wide.radius)
            scale.interval[idx, 2L] <- pmax(fitted.mean + main.radius, wide.mean + wide.radius)
            if (any(!is.finite(scale.interval[idx, , drop = FALSE])))
              stop("undefined two-scale conditional density interval", call. = FALSE)
          }
          if (any(!is.finite(margin)) || !is.finite(joint.protection))
            stop("nonfinite uniform density concentration radius", call. = FALSE)
          outer[, 1L] <- pmin(outer[, 1L], center[idx] - margin)
          outer[, 2L] <- pmax(outer[, 2L], center[idx] + margin)
        }
        if (separate.peaks || identical(kernel, "uniform")) {
          score[idx,] <- outer
          next
        }
        joint.protection <- max(joint.protection, abs(outer-center[idx]))
      }
      if (identical(kernel,"gaussian")) {
        # Relative to its wider peak, t lies in [0,1]. The narrow
        # Gaussian is t^2, so the signed contribution is a*t^2-b*t.
        limits <- .np_conditional_beta_pdf_range(a,b)
        lower <- limits$lower
        upper <- limits$upper
      } else {
        middle <- a-b
        knot <- if (identical(kernel,"uniform")) -b else -b/2
        lower <- pmin(middle,knot,0)
        upper <- pmax(middle,knot,0)
      }
    } else {
      # Each donor CDF is in [0,1] on the entire declared support.
      lower <- -b
      upper <- a
    }
    allowance <- if (density) 2e-13*(abs(lower)+abs(upper)+a+b)
    score[idx,] <- score.interval(lower, upper, idx, allowance)
  }
  list(plan=list(ix=z$ix,w=z$w,jw=z$jw,main=main,wide=wide,center=center,density=density),score=score, joint.protection=joint.protection, scale.interval=scale.interval)
}
