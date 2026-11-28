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
  if (compact.density || beta.profile || response.profile || bounded.radial) {
    for (j in seq_along(x)) {
      if (bounded.radial &&
          (min(x[[j]], ex[[j]]) < bws$cxkerlb[j] || max(x[[j]], ex[[j]]) > bws$cxkerub[j]))
        stop("conditional profile data and targets must lie inside each fitted predictor support", call. = FALSE)
      limits <- quantile(x[[j]], c(.1, .9), names = FALSE)
      if (min(ex[[j]]) < limits[1L] || max(ex[[j]]) > limits[2L])
        stop(if ((response.profile || bounded.radial) && density) "conditional density profiles require both predictors within their sample deciles; use xtrim=0.1 or interior targets"
             else if (response.profile || bounded.radial) "conditional CDF profiles require both predictors within their sample deciles; use xtrim=0.1 or interior targets"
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
  response.kernel <- if (density || response.profile) bws$cykertype else "gaussian"
  if (npLogicalOption("np.largeh", TRUE)) {
    tol <- getOption("np.largeh.rel.tol", 1e-3)
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= .1)
      stop("invalid np.largeh.rel.tol", call. = FALSE)
    cutoff <- sqrt(2) * sqrt(-2 * log(1 - tol))
    x.cutoff <- if (identical(bws$cxkertype, "epanechnikov")) sqrt(2 * tol) else cutoff
    near <- vapply(continuous, function(j) diff(range(x[[j]], ex[[j]])) <= x.cutoff * hx[j], logical(1L))
    y.cutoff <- switch(response.kernel, uniform=sqrt(2), epanechnikov=sqrt(2 * tol), cutoff)
    if ((!beta.profile && any(near)) || (!identical(response.kernel, "beta") && diff(range(y[[1L]], ey[[1L]])) <= y.cutoff * hy))
      stop(if (density) "conditional density inference does not admit the near-constant kernel substitution" else
        "experimental conditional CDF inference does not admit the near-constant kernel substitution", call. = FALSE)
  }
  .np_conditional_runtime_admit(nrow(x), allocation$B)
  prepare <- function() .np_conditional_profile_weights(bws, x, ex[coordinates$first, , drop = FALSE])
  answer <- .np_conditional_pairs_score(training, y[[1L]], grid, h, allocation$B, alpha,
    original = NULL, bytes = allocation$estimated.bytes, tile.size = allocation[["tile.size"]],
    pointwise = pointwise, profile.weights = prepare, simultaneous = simultaneous, density = density,
    response.kernel = response.kernel,
    compact.cdf.profile = response.profile && !density,
    response.bounds = if (identical(response.kernel, "beta")) c(bws$cykerlb, bws$cykerub))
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
  if (bounded.radial) {
    scopes <- .np_conditional_bounded_profile_scopes(bws, !density)
    if (!("all" %in% scopes)) partial <- scopes
    response <- if (identical(response.kernel, "beta"))
      "a beta2 response on a known finite interval" else
      sprintf("an unbounded %s2 response", if (identical(response.kernel, "gaussian")) "Gaussian" else response.kernel)
    predictor <- if (identical(bws$cxkertype, "gaussian")) "Gaussian" else bws$cxkertype
    answer$scope <- sprintf("experimental fixed-bandwidth conditional %s with two bounded %s2 predictors within their sample deciles and %s",
                            if (density) "density" else "CDF", predictor, response)
    answer$conditioning <- paste(answer$conditioning, "fitted predictor supports held fixed in all pairs draws", sep = "; ")
  }
  if (length(partial)) {
    answer$bands <- answer$bands[partial]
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
  answer$physical.bandwidth <- c(hx, hy)
  answer$grid <- cbind(ex, ey)
  answer
}
