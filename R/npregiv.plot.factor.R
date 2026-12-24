# A structural value at each endogenous category exhausts the model on a
# finite support. The saturated residual correction solves A theta = b.
.np_iv_factor_process <- function(z, w, y, grid) {
  if (!is.numeric(y) || length(y) != length(z) || length(w) != length(z) || any(!is.finite(y)))
    stop("categorical IV inference requires finite responses aligned to the training categories", call. = FALSE)
  k <- nlevels(z)
  iz <- as.integer(z)
  iw <- as.integer(w)
  at <- match(as.character(grid), levels(z))
  if (anyNA(at) || anyNA(iz) || anyNA(iw))
    stop("the IV grid and training factors must use observed categories", call. = FALSE)
  if (nlevels(w) != k) {
    if (k != 2L || nlevels(w) != 3L)
      stop("overidentified IV bands require two structural and three instrument categories", call. = FALSE)
    return(.np_iv_factor_overidentified(z, w, y, iz, iw, at))
  }
  cell <- iw + k * (iz - 1L)
  counts <- matrix(tabulate(cell, nbins = k * k), k, k)
  if (any(rowSums(counts) == 0L) || any(colSums(counts) == 0L))
    stop("each structural and instrument category needs observations", call. = FALSE)
  # The moment equation is equivariant to adding a constant within each
  # structural category. Centering first avoids spurious jackknife variance
  # when its response is constant, including with large response locations.
  offsets <- unname(vapply(split(as.numeric(y), iz), mean, numeric(1L)))
  centered <- as.numeric(y) - offsets[iz]
  totals <- drop(rowsum(centered, iw))
  delta <- tryCatch(drop(solve(counts, totals)), error = function(e)
    stop("the observed instrument by structural category table does not identify all IV levels", call. = FALSE))
  theta <- offsets + delta
  residual <- centered - delta[iz]
  influence <- matrix(0, length(at), length(y))
  # All deletions in a cell use the same small matrix. The exact difference
  # theta - theta[-i] equals the column below times the structural residual.
  for (indices in split(seq_along(cell), cell)) {
    i <- indices[1L]
    deleted <- counts
    deleted[cell[i]] <- deleted[cell[i]] - 1L
    unit <- numeric(k)
    unit[iw[i]] <- 1
    column <- tryCatch(solve(deleted, unit), error = function(e)
      stop(sprintf("deleting an observation in instrument category '%s' and structural category '%s' leaves the IV levels unidentified",
                   levels(w)[iw[i]], levels(z)[iz[i]]), call. = FALSE))
    influence[, indices] <- outer(column[at], residual[indices])
  }
  n <- length(y)
  list(center = unname(theta[at]), residual = rep.int(1, n),
       rows = sqrt((n - 1)/n) * (influence - rowMeans(influence)))
}

# With three instrument categories and two structural levels the moment
# table is rectangular. Whitening each row by sqrt(n_w) gives the same
# normal equations as observation-level two-stage least squares.
.np_iv_factor_overidentified <- function(z, w, y, iz, iw, at) {
  cell <- iw + 3L * (iz - 1L)
  counts <- matrix(tabulate(cell, 6L), 3L, 2L)
  if (any(colSums(counts) == 0L) || any(rowSums(counts) == 0L))
    stop("each structural and instrument category needs observations", call. = FALSE)
  offsets <- unname(vapply(split(as.numeric(y), iz), mean, numeric(1L)))
  centered <- as.numeric(y) - offsets[iz]
  totals <- drop(rowsum(centered, iw))
  project <- function(counts) {
    nw <- rowSums(counts)
    if (any(nw == 0L)) return(NULL)
    factorization <- qr(counts / sqrt(nw))
    if (factorization$rank < 2L) return(NULL)
    qr.coef(factorization, diag(1 / sqrt(nw)))
  }
  weights <- project(counts)
  if (is.null(weights))
    stop("the observed instrument by structural category table does not identify both IV levels", call. = FALSE)
  theta <- offsets + drop(weights %*% totals)
  deleted <- matrix(0, length(at), length(y))
  for (indices in split(seq_along(cell), cell)) {
    i <- indices[1L]
    subtable <- counts
    subtable[cell[i]] <- subtable[cell[i]] - 1L
    weights <- project(subtable)
    if (is.null(weights))
      stop(sprintf("deleting an observation in instrument category '%s' and structural category '%s' leaves the IV levels unidentified",
                   levels(w)[iw[i]], levels(z)[iz[i]]), call. = FALSE)
    # All deletions in this cell share a projection. Only the removed
    # observation's contribution to the instrument outcome total changes.
    weights <- weights[at, , drop = FALSE]
    deleted[, indices] <- drop(weights %*% totals) -
      tcrossprod(weights[, iw[i]], centered[indices])
  }
  n <- length(y)
  list(center = unname(theta[at]), residual = rep.int(1, n),
       rows = -sqrt((n - 1)/n) * (deleted - rowMeans(deleted)))
}

# Refit the just-identified Fuller(1) k-class model on complete cases. The
# columns summarize category counts and the instrument and regressor totals.
.np_iv_factor_pairs_refit <- function(observations, k, indices, first, report.rank = FALSE) {
  n <- nrow(observations)
  m <- NCOL(indices)
  offset <- rep((seq_len(m) - 1L) * as.double(n), each = n)
  counts <- matrix(tabulate(as.numeric(indices) + offset, nbins = n * as.double(m)), nrow = n)
  totals <- crossprod(observations, counts)
  r <- 1 / (n - k)
  values <- matrix(0, m, k + as.integer(report.rank))
  for (j in seq_len(m)) {
    a <- matrix(totals[seq_len(k*k), j], k, k)
    nw <- rowSums(a)
    nz <- colSums(a)
    if (any(nw == 0L) || any(nz == 0L))
      stop(sprintf("categorical IV pairs draw %d omits an instrument or structural category", first + j - 1L),
           call. = FALSE)
    wy <- totals[k*k + seq_len(k), j]
    zy <- totals[k*k + k + seq_len(k), j]
    if (report.rank)
      values[j, k + 1L] <- rcond(a, norm = "1") < .Machine$double.eps
    values[j, seq_len(k)] <- solve((1-r) * crossprod(a, a/nw) + diag(r*nz, k),
                         (1-r) * crossprod(a, wy/nw) + r*zy)
  }
  values
}

.np_iv_factor_pairs_setup <- function(z, w, y, grid) {
  n <- length(y)
  k <- nlevels(z)
  iz <- as.integer(z)
  iw <- as.integer(w)
  at <- match(as.character(grid), levels(z))
  if (!is.numeric(y) || length(iz) != n || length(iw) != n ||
      any(!is.finite(y)) || anyNA(at) || anyNA(iz) || anyNA(iw))
    stop("categorical IV pairs require aligned finite outcomes and observed categories", call. = FALSE)
  cell <- iw + k * (iz - 1L)
  moment <- matrix(tabulate(cell, k*k), k, k)
  if (n <= k)
    stop("categorical IV pairs require more observations than categories", call. = FALSE)
  # Apply the same original identification check as the ordinary moment solve.
  tryCatch(solve(moment, rep.int(1, k)), error = function(e)
    stop("the original instrument by structural category table does not identify all IV levels", call. = FALSE))
  location <- unname(vapply(split(as.numeric(y), iz), mean, numeric(1L)))
  response <- y - location[iz]
  observations <- cbind(diag(k*k)[cell, , drop=FALSE], diag(k)[iw, , drop=FALSE] * response,
                        diag(k)[iz, , drop=FALSE] * response)
  local.center <- drop(.np_iv_factor_pairs_refit(observations, k, matrix(seq_len(n), n), 1L))
  list(n=n, k=k, at=at, moment=moment, iz=iz, iw=iw, response=response, observations=observations,
       local.center=local.center, location=location)
}

# For binary D, subtracting its two sample means from Y orthogonalizes the
# centered columns [D,Y]. Scaling both gives identity total cross-product.
# Hence the LIML root for between versus within is rho / (1-rho), where rho
# is the smaller eigenvalue of the standardized between cross-product.
.np_iv_binary_fuller_draws <- function(observations, indices, first) {
  n <- nrow(observations)
  m <- NCOL(indices)
  offset <- rep((seq_len(m) - 1L) * as.double(n), each = n)
  weights <- matrix(tabulate(as.double(indices) + offset, nbins = n * as.double(m)), n)
  totals <- crossprod(observations, weights)
  nw <- totals[1:3, , drop = FALSE]
  treated <- totals[4:6, , drop = FALSE]
  nt <- colSums(treated)
  missing <- which(colSums(nw == 0) > 0L | nt == 0 | nt == n)
  if (length(missing))
    stop(sprintf("categorical IV pairs draw %d omits an instrument or structural category",
                 first + missing[1L] - 1L), call. = FALSE)
  means0 <- totals[7L, ] / (n - nt)
  means1 <- totals[8L, ] / nt
  z <- rowSums(observations[, 4:6, drop = FALSE])
  y <- observations[, 7L] + observations[, 8L]
  residual <- matrix(y, n, m) - tcrossprod(1 - z, means0) - tcrossprod(z, means1)
  residual.ss <- colSums(weights * residual^2)
  d.ss <- nt * ((n - nt) / n)
  norm <- sqrt(residual.ss)
  norm[norm == 0] <- 1
  a <- sweep(sweep(treated/nw, 2L, nt/n) * sqrt(nw), 2L, sqrt(d.ss), "/")
  b <- sweep(crossprod(observations[, 1:3, drop = FALSE], weights * residual) /
             sqrt(nw), 2L, norm, "/")
  aa <- colSums(a*a)
  ab <- colSums(a*b)
  gap <- aa - colSums(b*b)
  wide <- sqrt(gap^2 + 4*ab^2)
  # excess = aa - rho. Rationalization protects its small positive value.
  excess <- (wide + gap) / 2
  neg <- gap < 0
  excess[neg] <- 2*ab[neg]^2 / (wide[neg] - gap[neg])
  within <- colSums(treated * ((nw-treated)/nw)) / d.ss
  complement <- within + excess
  adjustment <- 1 / (n - 3L)
  denominator <- excess + adjustment*complement*within
  active <- within > 0 & residual.ss > 0
  delta <- numeric(m)
  delta[active] <- (ab[active] * sqrt(residual.ss[active]/d.ss[active]) *
                    (1 - adjustment*complement[active])) / denominator[active]
  if (any(!is.finite(delta)))
    stop("categorical IV Fuller levels cannot be computed at working precision", call. = FALSE)
  cbind(means0 - (nt/n)*delta, means1 + ((n-nt)/n)*delta,
        as.numeric(colSums(treated * rep(nw[1L, ], each = 3L) !=
                           nw * rep(treated[1L, ], each = 3L)) == 0L))
}
.np_iv_binary_fuller_setup <- function(z, w, y, grid) {
  n <- length(y)
  iz <- as.integer(z)
  iw <- as.integer(w)
  at <- match(as.character(grid), levels(z))
  if (n <= 3L || !is.numeric(y) || length(iz) != n || length(iw) != n ||
      any(!is.finite(y)) || anyNA(at) || anyNA(iz) || anyNA(iw))
    stop("categorical IV pairs require aligned finite outcomes and observed categories", call. = FALSE)
  count <- matrix(tabulate(iw + 3L*(iz-1L), 6L), 3L, 2L)
  if (any(rowSums(count) == 0L) || any(colSums(count) == 0L))
    stop("each structural and instrument category needs observations", call. = FALSE)
  if (qr(count / sqrt(rowSums(count)))$rank < 2L)
    stop("the original instrument by structural category table does not identify both IV levels", call. = FALSE)
  location <- unname(vapply(split(as.numeric(y), iz), mean, numeric(1L)))
  response <- y - location[iz]
  wrows <- diag(3L)[iw, , drop = FALSE]
  treated <- iz == 2L
  obs <- cbind(wrows, wrows*treated, response*(!treated), response*treated)
  value <- .np_iv_binary_fuller_draws(obs, matrix(seq_len(n), n), 1L)
  list(n = n, k = 2L, at = at, location = location,
       local.center = as.numeric(value[1L, 1:2]), observations = obs)
}

.np_iv_factor_pairs <- function(z, w, y, grid, request, interval) {
  rectangular <- nlevels(w) != nlevels(z)
  if (rectangular) {
    data <- .np_iv_binary_fuller_setup(z, w, y, grid)
    refit <- .np_iv_binary_fuller_draws
    context <- list(observations = data$observations)
  } else {
    data <- .np_iv_factor_pairs_setup(z, w, y, grid)
    refit <- .np_iv_factor_pairs_refit
    context <- list(observations = data$observations, k = data$k, report.rank = TRUE)
  }
  n <- data$n
  k <- data$k
  at <- data$at
  center <- data$local.center + data$location
  refits <- .np_plot_structural_refit_draws(n, k + 1L, request$B, "inid", 1L, refit,
    context, "Refitting categorical IV pairs")
  draws <- sweep(refits[, at, drop=FALSE], 2L, data$location[at], "+")
  result <- .np_plot_structural_boot_bounds(draws, center[at], request$band, interval, request$alpha)
  result$rank_deficient_draws <- as.integer(sum(refits[, k + 1L]))
  result$covariance <- stats::cov(draws)
  result
}

.np_iv_factor_bands <- function(x, spec, supplied, graphics, output) {
  s <- .np_iv_tuning(x, "npregiv")
  z <- as.data.frame(s$design$z)
  w <- as.data.frame(s$design$w)
  if (spec$gradients || !is.null(spec$shape) || !is.null(s$design[["x"]]) ||
      ncol(z) != 1L || ncol(w) != 1L || !is.factor(z[[1L]]) || !is.factor(w[[1L]]) ||
      !nlevels(z[[1L]]) %in% 2:3 || !nlevels(w[[1L]]) %in% 2:3 ||
      nlevels(w[[1L]]) < nlevels(z[[1L]]))
    stop(paste0("Categorical IV bands require unrestricted structural levels for one endogenous factor ",
                "and one instrument factor, each with two or three categories and at least as many ",
                "instrument as structural categories. For an unrestricted fit with one continuous ",
                "endogenous predictor, one continuous instrument, no exogenous predictors and independent ",
                'observations, use errors="bootstrap", center="bias-corrected" and bootstrap="inid".'),
         call. = FALSE)
  if (!identical(supplied[["center"]], "bias-corrected"))
    stop('IV categorical confidence bands require center = "bias-corrected"', call. = FALSE)
  for (key in intersect(names(supplied), c("band", "errors", "interval", "bootstrap", "alpha",
                                               "B", "gaussian.draws"))) {
    if (length(supplied[[key]]) != 1L || anyNA(supplied[[key]]))
      stop(key, " must specify one value", call. = FALSE)
  }
  request <- .np_plot_data_request(supplied)
  request$argument_origin <- list(version = 1L, supplied = request$supplied)
  request$errors <- match.arg(request$errors, c("asymptotic", "bootstrap"))
  request$band <- if (is.null(supplied[["band"]])) "pointwise" else
    match.arg(supplied[["band"]], c("pointwise", "simultaneous", "bonferroni", "all"))
  if (!is.numeric(request$alpha) || !is.finite(request$alpha) ||
      request$alpha <= 0 || request$alpha >= 1)
    stop("alpha must lie strictly between zero and one", call. = FALSE)
  boot <- identical(request$errors, "bootstrap")
  seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
  # Ordinary fitted curves can contain one row per observation. The
  # coverage family consists of distinct displayed structural categories.
  labels <- as.character(spec$curve.args$x)
  categories <- levels(z[[1L]])
  keep <- which(!duplicated(labels))
  if (is.ordered(z[[1L]])) keep <- keep[order(match(labels[keep], categories))]
  # Named external IV predictions can supply character coordinates. Recover
  # their training-factor order together with the paired fitted values.
  spec$curve.args$x <- factor(labels[keep], levels = categories, ordered = is.ordered(z[[1L]]))
  spec$curve.args$y <- spec$curve.args$y[keep]
  law <- supplied[["bootstrap"]]
  if (is.null(law)) law <- "wild"
  block <- boot && law %in% c("fixed", "geom")
  cases <- boot && (identical(law, "inid") || block)
  overidentified <- nlevels(w[[1L]]) > nlevels(z[[1L]])
  if (overidentified && block)
    stop("three instrument categories and two structural levels currently require independent observations", call. = FALSE)
  if (!cases)
    process <- .np_iv_factor_process(z[[1L]], w[[1L]], s$response, spec$curve.args$x)
  if (boot) {
    if ("gaussian.draws" %in% names(supplied))
      stop("gaussian.draws requires asymptotic errors", call. = FALSE)
    if (!law %in% c("inid","wild","fixed","geom"))
      stop("categorical IV bootstrap must be wild, inid, fixed or geom", call. = FALSE)
    ctrl <- if (is.null(supplied[["boot.control"]])) np_boot_control() else supplied[["boot.control"]]
    if (!identical(.np_plot_boot_calibration(ctrl), "default"))
      stop("categorical IV inference requires the default calibration", call. = FALSE)
    if (!block && !is.null(ctrl$blocklen))
      stop("categorical IV independent inference does not use block or calibration controls", call. = FALSE)
    if (cases && !identical(ctrl$wild, "mammen"))
      stop("a wild multiplier requires bootstrap = 'wild'", call. = FALSE)
    request$gaussian_draws <- NULL
    request$bootstrap <- law
    request$wild <- if (!cases) match.arg(ctrl$wild, c("mammen", "rademacher"))
    request$B <- .np_iv_validate_integer(request$B, "B", 2L)
    request$interval <- if (is.null(supplied[["interval"]])) "sd" else
      match.arg(supplied[["interval"]], c("sd", "percentile"))
    interval <- if (request$interval == "sd") "symmetric-sd" else "percentile"
    if (block) {
      if (interval == "percentile")
        stop("categorical IV block inference is qualified for interval = 'sd' only", call. = FALSE)
      n <- length(s$response)
      request$block_length <- if (is.null(ctrl$blocklen)) ceiling(n^(1/3)) else
        .np_iv_validate_integer(ctrl$blocklen, "blocklen", 1L, n)
      if (law == "fixed" && request$block_length == n)
        stop("a fixed IV block must be shorter than the sample because a full block only rotates the observations", call. = FALSE)
    }
    if (interval == "percentile" && request$band %in% c("simultaneous", "all") &&
        round((1 - request$alpha) * request$B) < 1L)
      stop("increase B to resolve the requested simultaneous confidence level", call. = FALSE)
    result <- if (block)
      .np_with_seed(seed, .np_iv_factor_block(z[[1L]], w[[1L]], s$response, spec$curve.args$x, request))
    else if (cases)
      .np_with_seed(seed, .np_iv_factor_pairs(z[[1L]], w[[1L]], s$response, spec$curve.args$x, request, interval))
    else .np_with_seed(seed, .np_plot_structural_wild_limits(process,
      list(seq_along(process$center)), request, request$wild, interval)[[1L]])
    if (interval == "percentile") {
      # Mirror the percentile provider's reported marginal or conservative
      # joint tail floor. The simultaneous endpoints use a joint rank.
      scopes <- names(result$bands)
      m <- length(result$center)
      minimum <- ceiling(2 * ifelse(scopes == "pointwise", 1L, m) / request$alpha - 1)
      result$resolution <- data.frame(band = scopes, B = request$B, m = m,
        alpha = request$alpha, minimum_recommended = minimum,
        resolution_limited = request$B < minimum, computed = TRUE,
        calibration = ifelse(scopes == "simultaneous", "joint bootstrap ranks", "type 7 quantiles"))
    } else .np_band_resolution_warn(result$resolution)
  } else {
    if (any(c("bootstrap", "interval", "B", "boot.control") %in% names(supplied)))
      stop("bootstrap controls require bootstrap errors", call. = FALSE)
    if ("gaussian.draws" %in% names(supplied) && !request$band %in% c("simultaneous", "all"))
      stop("gaussian.draws requires simultaneous or all asymptotic bands", call. = FALSE)
    request$gaussian_draws <- .np_iv_validate_integer(request$gaussian_draws, "gaussian.draws", 2L)
    request$bootstrap <- request$interval <- request$B <- NULL
    if (length(process$center) == 1L) {
      result <- .np_plot_structural_gaussian(process, request$alpha, "pointwise", request$gaussian_draws)
      scopes <- if (request$band == "all") c("pointwise", "simultaneous", "bonferroni") else request$band
      result$bands <- setNames(rep(result$bands, length(scopes)), scopes)
    } else {
      result <- .np_with_seed(seed, .np_plot_structural_gaussian(process, request$alpha,
                                                                 request$band, request$gaussian_draws))
    }
  }
  if (!boot && is.null(result$settings$draws)) request$gaussian_draws <- NULL
  if (boot || !is.null(result$settings$draws)) {
    request["random_seed"] <- list(seed)
    if (is.null(seed)) result$settings$seed_source <- "R initialization with random.seed = NULL"
  }
  if (!cases) result$covariance <- tcrossprod(process$rows)
  dimnames(result$covariance) <- rep(list(as.character(spec$curve.args$x)), 2L)
  if (overidentified) {
    count <- table(w[[1L]], z[[1L]], dnn = c("instrument", "structural"))
    nw <- as.numeric(rowSums(count))
    p <- as.numeric(count[, 2L]) / nw
    average <- sum(count[, 2L]) / sum(nw)
    # Pearson's table statistic tests equality of the three take-up
    # probabilities. It is descriptive and never selects a band.
    statistic <- sum(nw * (p - average)^2) / (average * (1 - average))
    result$first_stage <- list(structural_level = colnames(count)[2L],
      probabilities = setNames(p, rownames(count)), counts = count,
      chi_squared = unname(statistic), df = nrow(count) - 1L)
  }
  .np_iv_factor_plot_data(spec, graphics, request, result, output, overidentified)
}

.np_iv_factor_plot_data <- function(spec, graphics, request, result, output, overidentified = FALSE) {
  saved <- .np_plot_data_from_iv(spec, spec$variable)
  target <- saved$targets
  id <- target$target_id
  target$inference_id <- "iv_levels"
  target$label <- "Structural level"
  panel <- saved$panels[[1L]]
  panel$values <- .np_plot_data_values(spec$curve.args$y, id, result$center, result$se)
  panel$intervals <- .np_plot_data_intervals(result$bands, id, request$alpha)
  # The ordinary renderer owns interval limits, packet layout and ordered
  # category shading. Leave it the caller's graphical overrides verbatim.
  defaults <- list(xlab = spec$variable, ylab = "y", main = "")
  style <- utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")])
  if (!"zlab" %in% names(graphics)) style$zlab <- style[["xlab"]]
  if (!"zlim" %in% names(graphics)) style$zlim <- style[["xlim"]]
  boot <- identical(request$errors, "bootstrap")
  construction <- if (boot && request$interval == "sd") "structural-sd"
  overlay <- NULL
  if (spec$overlay) {
    categories <- as.character(spec$curve.args$x)
    use <- as.character(spec$overlay.x) %in% categories
    x <- factor(spec$overlay.x[use], levels = categories, ordered = is.ordered(spec$curve.args$x))
    overlay <- list(grid = data.frame(z = x),
                    value = spec$overlay.y[use])
  }
  panel$display <- list(kind = "curve", columns = 1L, iv_factor_levels = TRUE, graphics = style,
    graphics_defaults = defaults, legend = if ("legend" %in% names(graphics)) graphics$legend else TRUE,
    caption = .np_plot_saved_band_caption(request$errors, request$band, construction, "sub" %in% names(graphics)),
    overlay = overlay,
    points_args = spec$overlay.args)
  pairs <- boot && identical(request$bootstrap, "inid")
  block <- boot && request$bootstrap %in% c("fixed", "geom")
  owner <- list(errors = request$errors, center = request$center,
    covariance = result$covariance,
    construction = if (overidentified && pairs) "Overidentified categorical IV Fuller(1)"
      else if (pairs || block) "Fuller(1) categorical IV"
      else if (overidentified) "Overidentified categorical IV two-stage least squares" else "Saturated categorical IV moments",
    correction_uncertainty = if (block) "Chronological blocks jointly resample both sets of category totals and their cross-table."
      else if (pairs) "Complete-case pairs jointly resample both sets of category totals and their cross-table." else "Case deletion varies the instrument-category counts and the outcome totals used in the correction.",
    conditioning = if (block) "Stationary observations in chronological order and an identified instrument by structural category table"
      else if (overidentified) "Independent observations, informative instruments and correctly specified conditional instrument moments"
      else "Independent observations and an identified instrument by structural category table",
    reference_law = if (block) switch(request$bootstrap, fixed="Circular fixed-length blocks", geom="Stationary geometric-length blocks")
      else if (pairs) "Independent complete-case pairs" else if (boot) "Independent case multipliers" else "Gaussian case influence process",
    settings = result$settings, resolution = result$resolution,
    resampling_law = if (boot) request$bootstrap, wild_multiplier = request$wild,
    law_source = if (boot) if ("bootstrap" %in% request$supplied) "explicit" else "family default",
    draws = if (boot) request$B else result$settings$draws,
    components = lapply(setNames(names(result$bands), names(result$bands)), function(scope)
      list(interval = if (boot) request$interval else "sd",
           calibration = if (!boot) {
             if (scope == "simultaneous" && length(result$settings$draws))
               "Gaussian maximum over displayed levels" else "normal quantile"
           } else if (identical(request$interval, "percentile")) {
             if (scope == "simultaneous") "simultaneous bootstrap ranks" else "bootstrap quantiles"
           } else "empirical absolute standardized deviations",
           resolution = if (boot) result$resolution[result$resolution$band == scope, , drop = FALSE],
           endpoint_construction = if (boot && identical(request$interval, "percentile")) "bootstrap quantiles"
             else "center plus or minus critical value times standard deviation",
           studentization = if (block) result$settings$studentization else if (pairs) {
             if (request$interval == "sd") "Deviations from the original Fuller(1) level, scaled by SD across complete-case refits" else "unstudentized"
           } else "delete-one case influence")))
  if (overidentified) {
    owner$first_stage <- result$first_stage
    owner$conditioning <- sprintf(
      "%s. First-stage probabilities for '%s' range from %.3f to %.3f (equality test chi-squared %.2f on %d df).",
      owner$conditioning, result$first_stage$structural_level,
      min(result$first_stage$probabilities), max(result$first_stage$probabilities),
      result$first_stage$chi_squared, result$first_stage$df)
  }
  if (pairs || block) owner$rank_deficient_draws <- result$rank_deficient_draws
  if (block) owner$block_length <- request$block_length
  out <- .np_plot_data("npregiv", request, list(panel_1 = panel), target, list(iv_levels = owner))
  if (output != "data") plot(out)
  if (output == "plot") invisible(NULL) else out
}

# The two categorical markers and the requested scopes describe different
# quantities, even when the regularized fit falls outside its correction.
.np_iv_factor_legend <- function(legend, style, intervals, request, construction, ribbon) {
  scopes <- intersect(c("pointwise", "simultaneous", "bonferroni"), unique(intervals$band))
  labels <- .np_plot_all_band_legend_labels(request$errors, construction)[scopes]
  n <- length(scopes)
  colors <- if (n > 1L) unname(.np_plot_all_band_colors()[scopes]) else "black"
  col <- if (is.null(style[["col"]])) graphics::par("col") else style[["col"]][1L]
  pch <- if (is.null(style[["pch"]])) .np_plot_pch("factor_estimate") else style[["pch"]][1L]
  if (identical(request[["center"]], "estimate")) {
    args <- list(x = "topleft", legend = c(if (is.null(request[["contrast"]])) "Regularized IV level" else "Regularized IV difference", unname(labels)),
      pch = c(pch, rep(NA_integer_, n)), lty = c(0L, rep(.np_plot_lty("interval"), n)),
      col = c(col, colors), lwd = .np_plot_lwd("band_all_1d"), cex = .np_plot_cex("legend"), bty = "n")
    return(.np_plot_keyed_legend(.np_plot_legend_args(args, legend, "legend"), NULL, NULL))
  }
  corrected.label <- if (identical(request$bootstrap, "inid")) "Fuller(1) structural level" else "Corrected structural level"
  args <- list(x = "topleft", legend = c("Regularized IV estimate", corrected.label, unname(labels)),
    pch = c(pch, .np_plot_pch("bias_center"), rep(NA_integer_, n)),
    lty = c(0L, 0L, rep(.np_plot_lty("interval"), n)), col = c(col, graphics::par("col"), colors),
    lwd = .np_plot_lwd("band_all_1d"), cex = .np_plot_cex("legend"), bty = "n")
  args <- .np_plot_legend_args(args, legend, "legend")
  key <- if (!is.null(args) && !is.null(ribbon) && "simultaneous" %in% scopes && length(args$legend) == n + 2L)
    2L + match("simultaneous", scopes)
  .np_plot_keyed_legend(args, key, ribbon)
}
