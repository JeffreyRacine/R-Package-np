# On a normalized link grid the abscissae stay fixed across refits. For a
# predictor derivative the resampled *direction* multiplies the link slope.
.np_plot_index_structural_request <- function(bws, dots) {
  if (!inherits(bws, "sibandwidth")) return(FALSE)
  errors <- .np_plot_data_field(dots, "errors", dots[["plot.errors.method"]])
  center <- .np_plot_data_field(dots, "center", dots[["plot.errors.center"]])
  if (!identical(center, "bias-corrected")) return(FALSE)
  law <- .np_plot_data_field(dots, "bootstrap", dots[["plot.errors.boot.method"]])
  interval <- .np_plot_data_field(dots, "interval", dots[["plot.errors.boot.calibration"]])
  standardized <- isTRUE(interval %in% c("symmetric-sd", "asymmetric-sd"))
  kernel <- .np_index_kernel(bws)
  type <- bws[["type"]]
  bound <- bws[["ckerbound"]]
  # Retain established bootstrap constructions outside the screened
  # Gaussian default. NN pairs have no incumbent corrected construction.
  ordinary <- identical(kernel, "gaussian") && isTRUE(bws[["ckerorder"]] == 2L) &&
    identical(bound, "none")
  pairs <- isTRUE(law %in% c("inid", "fixed", "geom"))
  bootstrap <- identical(errors, "bootstrap") &&
    (standardized || ordinary || (pairs && !identical(type, "fixed")))
  (identical(errors, "asymptotic") || bootstrap) &&
    isTRUE(type %in% c("fixed", "generalized_nn", "adaptive_nn")) &&
    isTRUE(kernel %in% c("gaussian", "epanechnikov", "uniform")) &&
    isTRUE(bound %in% c("none", "range")) &&
    !(isTRUE(dots[["gradients"]]) && kernel == "uniform" &&
        isTRUE(bws[["degree.engine"]] == 0L))
}

# Select the same public structural calculation as an explicit refit. A
# unit direction is known. Otherwise require evidence of a fitted search
# here and verify its objective on the actual plotting sample below.
.np_plot_index_default <- function(bws, dots) {
  if (isTRUE(attr(bws, "np.plot.shape.affine", exact = TRUE)) ||
      !.np_plot_index_structural_request(bws, dots) ||
      !identical(.np_index_kernel(bws), "gaussian") ||
      !isTRUE(bws[["ckerorder"]] == 2L) ||
      !identical(bws[["ckerbound"]], "none") ||
      !identical(bws[["type"]], "fixed") ||
      !is.null(dots[["bias.control"]])) return(FALSE)
  law <- .np_plot_data_field(dots, "bootstrap", dots[["plot.errors.boot.method"]])
  interval <- .np_plot_data_field(dots, "interval", dots[["plot.errors.boot.calibration"]])
  if (identical(bws[["pmethod"]], "Manual")) return(FALSE)
  # In one dimension the normalized direction is known for every resample.
  if (length(bws[["beta"]]) == 1L && isTRUE(interval %in% c("sd", "percentile")) &&
      (is.null(law) || isTRUE(law %in% c("wild", "inid", "fixed", "geom")))) return(TRUE)
  if ((!is.null(law) && !identical(law, "wild")) ||
      (!is.null(interval) && !isTRUE(interval %in% c("sd","normal-sd","percentile")))) return(FALSE)
  if (length(bws[["beta"]]) == 1L) return(TRUE)
  score <- bws[["fval"]]
  evaluations <- bws[["num.feval"]]
  length(score) == 1L && is.finite(score) &&
    length(evaluations) == 1L && is.finite(evaluations) && evaluations > 0
}

.np_plot_index_pilot_degree <- function(bws) {
  max(2L, bws[["degree.engine"]] + 1L)
}

.np_plot_index_pilot_bandwidth <- function(bws, index, y, hp) {
  source <- list(type = "fixed", ckertype = "gaussian", ckerorder = 2L, ckerbound = "none",
                 regtype = "lp", basis = "glp", degree = .np_plot_index_pilot_degree(bws), bernstein.basis = TRUE)
  .np_semihat_make_regbw_state(source, index, y, hp)
}

.np_index_moving_pilot <- function(bws) {
  identical(bws[["type"]],"fixed") && identical(.np_index_kernel(bws),"gaussian") &&
    isTRUE(bws[["ckerorder"]]==2L) && identical(bws[["ckerbound"]],"none")
}

# Gaussian fixed pilot only. With u=(X-x)/hp, the derivative in scaled
# units is the coefficient row plus the residual part of u times the
# intercept row. A weighted orthogonal polynomial recurrence obtains
# both evaluation functionals and the one extra component. Reuse each
# normalized column across every donor in a tile.
.np_index_moving_rows <- function(x, grid, hp, degree, response = NULL) {
  part <- function(g) {
    u <- outer(g,x,function(a,b)(b-a)/hp)
    logw <- -0.5*u^2
    w <- exp(logw-apply(logw,1L,max))
    w <- w/rowSums(w)
    prev <- u*0
    q <- prev+1
    v0 <- dv0 <- dv <- b <- numeric(length(g))
    v <- rep.int(1,length(g))
    row <- prev
    for (k in seq_len(degree+1L)) {
      a <- rowSums(w*q*q*u)
      z <- (u-a)*q-b*prev
      if (k > degree) {
        drift <- v*z
        break
      }
      norm <- sqrt(rowSums(w*z*z))
      if (any(!is.finite(norm) | norm<=0))
        stop("Cannot identify the Gaussian pilot derivative.",call.=FALSE)
      vn <- (-a*v-b*v0)/norm
      dn <- (v-a*dv-b*dv0)/norm
      prev <- q
      q <- z/norm
      row <- row+dn*q
      b <- norm
      v0 <- v
      dv0 <- dv
      v <- vn
      dv <- dn
    }
    if (is.null(response)) return(w*(row+drift)/hp)
    cbind(local=drop((w*row)%*%response)/hp,
          drift=drop((w*drift)%*%response)/hp)
  }
  if(length(grid)<=32L) return(part(grid))
  do.call(rbind,lapply(split(grid,ceiling(seq_along(grid)/32L)),part))
}

# Both companions use the fixed-direction corrected response rows. Only the
# pooled reference needs training residuals and the residual operator's row norms.
.np_plot_index_reference <- function(bws, index, y, grid, hp, gradient, pool, moving = FALSE) {
  train <- data.frame(index = index)
  evaluation <- data.frame(index = grid)
  scalar <- .np_indexhat_rbw(bws, train)
  pilot <- .np_plot_index_pilot_bandwidth(bws, train, y, hp)
  if (gradient) {
    derivative <- function(bw)
      .npreghat_complete(bw, txdat = train, exdat = evaluation, deriv = 1L, output = "matrix")
    main <- derivative(scalar)
    initial <- if (moving)
      .np_index_moving_rows(index,grid,hp,.np_plot_index_pilot_degree(bws))
    else derivative(pilot)
    training <- .np_plot_plreg_operator(pilot, train, y, train)
  } else {
    at <- seq_along(grid)
    main <- .np_plot_plreg_corrected_operator(scalar, train, y, evaluation)(at)
    training <- .np_plot_plreg_operator(pilot, train, y, rbind(train, evaluation))
    initial <- training(length(y) + at)
  }
  if (pool) {
    map <- .np_plot_structural_pilot_map(main, initial, training, y, TRUE)
    scale <- .np_plot_structural_pooled_sd(y - map$fitted, map$energy)
    if (!is.finite(scale)) stop("undefined pooled index residual scale", call. = FALSE)
    return(list(rows = map$rows, scale = scale))
  }
  # Independent Bernoulli responses have conditional variance at most 1/4.
  list(rows = main + initial - .np_plot_structural_compose(main, training), scale = 0.5)
}

# One calibration suffices for all fixed-direction effects. Negative
# coefficients reverse the two limits, including for asymmetric bands.
.np_plot_index_scale_limits <- function(bands, coefficient) {
  lapply(bands, function(x) {
    if (coefficient < 0) x[] <- x[, 2:1, drop = FALSE]
    x * coefficient
  })
}

.np_plot_index_pilot_value <- function(x, y, bws, grid, hp, gradients, moving = FALSE) {
  index <- data.frame(index = drop(toMatrix(x) %*% bws[["beta"]]))
  evaluation <- data.frame(index = grid)
  n <- nrow(index)
  scalar <- .np_indexhat_rbw(bws, index)
  pilot <- .np_plot_index_pilot_bandwidth(bws, index, y, hp)
  if (moving) y <- y-mean(y)
  # Only the displayed locations need derivatives; the training curve feeds
  # the bias correction. The combined native call reuses its fitted design.
  P <- .np_regression_direct(pilot, index, y, rbind(index, evaluation), gradients = gradients)
  at <- n + seq_along(grid)
  S <- .np_regression_direct(scalar, index, y - P$mean[seq_len(n)], evaluation, gradients = gradients)
  if (gradients) {
    slope <- as.double(P$grad[at])
    if (moving) {
      # Keep the native fitted slope and certify agreement before adding
      # the derivative of the Gaussian weights at the displayed sites.
      extra <- .np_index_moving_rows(index$index,grid,hp,.np_plot_index_pilot_degree(bws),y)
      if (any(!is.finite(extra)) ||
          any(abs(extra[,1L]-slope)>sqrt(.Machine$double.eps)*pmax(1,abs(slope))))
        stop("The moving pilot derivative could not be reconciled with the fitted local slope.",call.=FALSE)
      slope <- slope+extra[,2L]
    }
    return(outer(slope + as.double(S$grad), as.double(bws[["beta"]])))
  }
  matrix(P$mean[at] + S$mean, ncol = 1L)
}

# Refits estimate the direction on the displayed sample. A matching score
# is a provenance check only. It cannot establish uniqueness or strong
# identification, and a supplied direction may have no stored score.
.np_plot_index_direction_status <- function(bws, design, y, automatic = FALSE) {
  beta <- bws[["beta"]]
  if (length(beta) != ncol(design) || any(!is.finite(beta)) || beta[1L] != 1)
    stop("structural index bands require a normalized fitted direction", call. = FALSE)
  if (ncol(design) == 1L) return("unit direction")
  .np_plot_structural_check_rank(sweep(design, 2L, colMeans(design)), design)
  saved <- bws[["fval"]]
  if (length(saved) == 1L && is.finite(saved)) {
    spec <- .npindex_resolve_spec(bws, where = "corrected index plot")
    current <- .npindexbw_certify_selected_candidate(
      c(beta[-1L], bws[["bw"]]), design, y, bws, spec)$objective
    if (isTRUE(all.equal(as.double(current), as.double(saved))))
      return("saved direction score reproduced")
    status <- "saved direction score differs on these data"
  } else status <- "no saved direction score"
  if (automatic)
    return(structure(list(reason=status), class="np_index_unverified"))
  warning("Structural index bands assume the direction was estimated on these data. ",
          "Check this assumption before interpreting coverage (", status, ").", call. = FALSE)
  status
}

# The resolved optimizer survives selection, including a custom auto threshold.
# A supplied bandwidth can have no search history. In that case the plot
# uses the usual dimension rule and reports the method used for refitting.
.np_plot_index_optimizer <- function(bws) {
  method <- bws[["pomethod"]]
  if (is.null(method) || identical(method, "NA") || identical(method, NA_character_))
    return(if (length(bws[["beta"]]) >= 8L) "BFGS" else "Nelder-Mead")
  if (!isTRUE(length(method) == 1L && method %in% c("Nelder-Mead", "BFGS", "CG")))
    stop("Unsupported saved optimizer for structural index refits.", call. = FALSE)
  method
}

# One deterministic direction search at the supplied scalar tuning. Use
# the package objective and scaled coordinates, including its raw validity
# check at the selected direction. A failed search invalidates this draw.
.np_plot_index_direction <- function(x, y, bws, spec) {
  if (identical(bws[["method"]], "kleinspady"))
    .npindex_check_binary_response(y, "corrected index refit", require.both = TRUE)
  if (ncol(x) == 1L) return(bws)
  x <- toMatrix(x)
  .np_plot_structural_check_rank(sweep(x, 2L, colMeans(x)), x)
  coordinates <- .npindex_beta_coordinate_setup(x)
  beta <- bws[["beta"]]
  h <- bws[["bw"]]
  policy <- .npindex_objective_policy(bws, spec)
  leaf <- .npindexbw_prepare_lp_regression_leaf_owner(x, y, bws, policy$objective.spec)
  ichimura <- identical(bws[["method"]], "ichimura")
  penalty <- if (ichimura) .npindexbw_ichimura_outer_penalty(y) else
    .npindexbw_kleinspady_outer_penalty(y)
  objective <- function(par) {
    param <- c(coordinates$to_public(par), h)
    .npindexbw_eval_objective(param, x, y, bws, spec, leaf,
                              localize = FALSE, invalid.penalty = penalty)$objective
  }
  control <- list(reltol = sqrt(.Machine$double.eps), maxit = 500L)
  if (ichimura) control$abstol <- .Machine$double.eps
  method <- .np_plot_index_optimizer(bws)
  # The package uses the same simplex even for one free coordinate.
  if (length(beta) == 2L) control$warn.1d.NelderMead <- FALSE
  result <- stats::optim(coordinates$to_search(beta[-1L]), objective,
                         method = method, control = control)
  if (result$convergence != 0L)
    stop("fixed-bandwidth direction search did not converge", call. = FALSE)
  beta[-1L] <- coordinates$to_public(result$par)
  param <- c(beta[-1L], h)
  raw <- .npindexbw_eval_objective_raw(param, x, y, bws, spec, leaf, localize = FALSE)
  if (!isTRUE(raw$raw.valid))
    stop("invalid selected fixed-bandwidth direction", call. = FALSE)
  bws[["beta"]] <- beta
  bws
}

.np_plot_index_paired_chunk <- function(x, y, bws, grid, hp, gradients, indices, first,
                                        report.direction = FALSE, moving = FALSE) {
  targets <- if (gradients) length(bws[["beta"]]) else 1L
  free <- if (report.direction) length(bws[["beta"]]) - 1L else 0L
  out <- matrix(0, ncol(indices), length(grid) * targets + free)
  spec <- .npindex_resolve_spec(bws, where = "corrected index bootstrap")
  for (j in seq_len(ncol(indices))) {
    ii <- indices[, j]
    X <- x[ii, , drop = FALSE]
    Y <- y[ii]
    out[j, ] <- tryCatch({
      fitted <- .np_plot_index_direction(X, Y, bws, spec)
      if (!identical(as.double(fitted[["bw"]]), as.double(bws[["bw"]])) ||
          fitted[["beta"]][1L] != 1)
        stop("the refit changed the scalar bandwidth or index normalization", call. = FALSE)
      value <- .np_plot_index_pilot_value(X, Y, fitted, grid, hp, gradients, moving)
      if (free) c(value, fitted[["beta"]][-1L]) else value
    }, error = function(e) stop(sprintf("conditional index refit failed at draw %d: %s",
                                         first + j - 1L, conditionMessage(e)), call. = FALSE))
  }
  out
}

.np_plot_index_refit_summary <- function(directions, start, kernel) {
  spread <- apply(directions, 2L, stats::sd)
  if (any(!is.finite(spread)) || all(spread == 0))
    stop("Index refits did not resolve direction variation. Check identification and kernel support.",
         call. = FALSE)
  if (any(spread == 0))
    warning("At least one free index coefficient is constant across refits. Check identification.",
            call. = FALSE)
  if (identical(kernel, "uniform"))
    warning("Uniform kernel weights change discontinuously with the index direction. ",
            "Refit variation may be unreliable even when the optimizer converges.", call. = FALSE)
  unchanged <- rowSums(sweep(directions, 2L, start, "-") != 0) == 0L
  list(refits = nrow(directions), unchanged = sum(unchanged), refit.sd = spread)
}

.np_plot_index_structural_run <- function(bws, dots, seed, automatic = FALSE) {
  engine <- .np_plot_sibandwidth_engine
  request <- .np_plot_data_request(dots, engine)
  capture <- new.env(parent = emptyenv())
  raw <- .np_plot_structural_raw(bws, dots, engine, capture)
  x <- toFrame(capture$x)
  y <- as.double(.np_hat_response(capture$y, bws[["ydati"]]))
  obj <- raw[[1L]]
  grid <- as.double(obj$index)
  gradient <- request$gradients
  design <- toMatrix(x)
  direction.status <- .np_plot_index_direction_status(bws, design, y, automatic)
  if (inherits(direction.status, "np_index_unverified")) return(direction.status)
  idx <- drop(design %*% bws[["beta"]])
  degree <- .np_plot_index_pilot_degree(bws)
  hp <- stats::sd(idx) * length(idx)^(-.np_plot_structural_pilot_rate(degree, 1L))
  if (!is.finite(hp) || hp <= 0) stop("single-index pilot has no index variation", call. = FALSE)
  indicator <- all(y == 0 | y == 1) && any(y == 0) && any(y == 1)
  moving <- gradient && !indicator && .np_index_moving_pilot(bws)
  center <- .np_plot_index_pilot_value(x, y, bws, grid, hp, gradient, moving)
  bootstrap <- identical(request$errors, "bootstrap")
  scope <- if (request$band == "pmzsd") "pointwise" else request$band
  if (!is.null(dots[["gaussian.draws"]]) && (bootstrap || !scope %in% c("simultaneous", "all")))
    stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
  law <- if (bootstrap) request$bootstrap
  block <- if (isTRUE(law %in% c("fixed", "geom"))) {
    length.requested <- dots[["plot.errors.boot.blocklen"]]
    # An explicit length needs only the sample size for validation.
    series <- y
    if (is.null(length.requested)) {
      index <- data.frame(index = idx)
      scalar <- .np_indexhat_rbw(bws, index)
      fitted <- if (.np_plot_structural_adaptive_lc(scalar))
        .np_plot_structural_adaptive_mean(scalar, index, y)
      else .np_regression_direct(scalar, index, y)$mean
      series <- y - fitted
    }
    .np_bias_block_selection(series, law, length.requested)$length
  }
  n <- nrow(x)
  jackknife <- !bootstrap || identical(law, "wild")
  start <- bws[["beta"]][-1L]
  values <- .np_plot_structural_refit_draws(n, length(center) + length(start),
    if (jackknife) n else request$B, if (jackknife) "delete-one" else law, block,
    .np_plot_index_paired_chunk,
    list(x = x, y = y, bws = bws, grid = grid, hp = hp, gradients = gradient,
         report.direction = TRUE, moving = moving),
    if (jackknife) "Deleting observations and refitting the index" else "Refitting the single-index direction")
  refits <- NULL
  if (length(start)) {
    columns <- length(center) + seq_along(start)
    refits <- .np_plot_index_refit_summary(values[, columns, drop = FALSE], start, .np_index_kernel(bws))
    values <- values[, -columns, drop = FALSE]
  }
  if (jackknife) {
    # Centered delete-one pseudo-values divided by sqrt(n * (n - 1)).
    # The sign matters for asymmetric wild multipliers.
    factor <- -sqrt((n - 1) / n) * t(sweep(values, 2L, colMeans(values)))
  }
  interval <- if (bootstrap) .np_plot_structural_calibration(dots, request$band)
  wild <- if (bootstrap && jackknife) .np_plot_data_field(dots, "plot.errors.boot.wild", "mammen")
  selection <- attr(dots, "np.family.interval", exact = TRUE)
  unit.pairs <- ncol(design) == 1L && bootstrap && !jackknife && identical(interval, "percentile") &&
    .np_index_moving_pilot(bws)
  pool <- !indicator && bootstrap && identical(bws[["method"]], "ichimura")
  protect <- (indicator || pool) && jackknife && is.null(selection$interval) && request$band != "pmzsd" &&
    identical(.np_index_kernel(bws), "gaussian") &&
    isTRUE(bws[["ckerorder"]] == 2L) && identical(bws[["ckerbound"]], "none") &&
    isTRUE(bws[["degree.engine"]] <= 2L)
  if (protect) {
    response <- if (moving) y-mean(y) else y
    reference <- .np_plot_index_reference(bws, idx, response, grid, hp, gradient, pool, moving)
    link <- center[, 1L]
    if (any(abs(drop(reference$rows %*% response) - link) >
            sqrt(.Machine$double.eps) * pmax(1, abs(link))))
      stop("reference rows disagree with the corrected index fit", call. = FALSE)
    # Calibrate the pooled companion at unit scale, including when the
    # observed residual scale is zero. Preserve Bernoulli draw arithmetic.
    aux <- if (pool)
      list(rows = reference$rows, center = numeric(length(link)), residual = rep.int(1, n))
    else
      list(rows = reference$rows * reference$scale, center = link, residual = rep.int(1, n))
    extra <- .np_plot_structural_same_draws({
      if (bootstrap)
        .np_plot_structural_wild_limits(aux, list(seq_along(grid)), request, wild, interval)[[1L]]
      else .np_plot_structural_gaussian(aux, request$alpha, scope, request$gaussian_draws)
    })
    if (pool) {
      extra$bands <- lapply(extra$bands, function(bounds) link + reference$scale * bounds)
      extra$se <- reference$scale * extra$se
    }
  }
  if (bootstrap && jackknife) {
    increments <- .np_wild_boot_t(factor, numeric(n), rep.int(1, n), request$B, wild)
    values <- sweep(increments, 2L, as.vector(center), "+")
  }
  across <- lapply(seq_len(ncol(center)), function(j) {
    at <- seq_along(grid) + (j - 1L) * length(grid)
    if (bootstrap)
      return(.np_plot_structural_boot_bounds(values[, at, drop = FALSE], center[, j], scope,
                                              interval, request$alpha))
    process <- list(center = center[, j], rows = factor[at, , drop = FALSE], residual = rep.int(1, n))
    .np_plot_structural_gaussian(process, request$alpha, scope, request$gaussian_draws)
  })
  if (protect) {
    direction <- if (gradient) bws[["beta"]] else 1
    for (j in seq_along(across)) {
      limits <- .np_plot_index_scale_limits(extra$bands, direction[j])
      across[[j]]$bands <- .np_plot_structural_hull(across[[j]]$bands, limits,
                                                   if (bootstrap) center[, j])
    }
  }
  bands <- lapply(names(across[[1L]]$bands), function(scope) {
    array(unlist(lapply(across, function(f) f$bands[[scope]]), use.names = FALSE),
          dim = c(length(grid), 2L, ncol(center)))
  })
  names(bands) <- if (request$band == "pmzsd") "pmzsd" else names(across[[1L]]$bands)
  obj[[if (gradient) "gradient.bias.corrected" else "bias.corrected"]] <- center
  if (!is.null(obj[[".plot_rows"]])) obj[[".plot_rows"]]$corrected <- center
  settings <- if (bootstrap) list(calibration.method = interval, law = law, draws = request$B) else
    across[[1L]]$settings
  if (isTRUE(selection[["structural.sd"]])) {
    settings$calibration.method <- "sd"
    settings$endpoint.construction <- if (length(start))
      "Critical value times corrected sampling SD including normalized direction refits" else
      "Critical value times corrected unit-direction sampling SD"
  } else if (unit.pairs) {
    settings$endpoint.construction <- "empirical ranks of corrected unit-direction refits"
  }
  settings$construction <- if (ncol(x) == 1L) "debiased kernel link with unit direction" else
    "debiased kernel link with a reestimated normalized index"
  settings$conditioning <- if (ncol(x) == 1L) "fixed scalar tuning and normalized link grid" else
    paste("fixed scalar tuning and normalized link grid; assumes an estimated direction;",
          "one", .np_plot_index_optimizer(bws), "search from the fitted start per refit;", direction.status)
  if (moving) settings$construction <- paste(settings$construction,
    "using the derivative of the moving Gaussian pilot level")
  if (automatic)
    settings$conditioning <- paste(settings$conditioning,
      "(selected automatically with direction.refit omitted)")
  if (!is.null(refits)) {
    settings$conditioning <- paste(settings$conditioning,
      sprintf("(%d of %d refits returned the starting direction exactly)", refits$unchanged, refits$refits))
    if (identical(.np_index_kernel(bws), "uniform"))
      settings$conditioning <- paste(settings$conditioning, "with discontinuous uniform kernel weights")
  }
  settings$studentization <- if (jackknife) "delete-one covariance of the corrected link and direction" else
    "resampled direction and corrected link"
  if (!length(start) && (unit.pairs || isTRUE(selection[["structural.sd"]]))) {
    settings$studentization <- if (!jackknife) "complete corrected link refits at a known unit direction" else
      if (bootstrap) "wild multipliers on corrected unit-direction delete-one influences" else
        "delete-one covariance of the corrected link at a known unit direction"
  }
  if (indicator && !protect)
    settings$studentization <- paste(settings$studentization, "without a Bernoulli companion")
  settings$coverage.status <- if (bootstrap && interval == "normal-sd") "normal-SD variability" else "experimental"
  obj$inference <- list(center = center, se = do.call(cbind, lapply(across, "[[", "se")),
                        bands = bands, settings = settings, resolution = across[[1L]]$resolution,
                        structural.band = TRUE, structural.pilot = list(model = sprintf("fixed Gaussian GLP degree %d", degree),
                                                bandwidth = hp))
  if (protect && pool) {
    obj$inference$settings$construction <- paste(settings$construction,
      "with a pooled fixed-direction residual variance reference")
    obj$inference$settings$endpoint.construction <- paste(
      "outer endpoints of complete deletion and symmetric pooled limits;",
      "reported standard errors refer to deletion")
    obj$inference$variance.reference <- list(scale = reference$scale, se = extra$se,
                                            critical = extra$settings$critical)
    if (gradient)
      obj$inference$variance.reference$direction <- direction
  } else if (protect) {
    obj$inference$settings$construction <- paste(settings$construction,
      "with a fixed-direction Bernoulli variance reference of 1/4")
    obj$inference$settings$endpoint.construction <- paste(
      "outer endpoints of complete deletion and symmetric fixed-direction Bernoulli limits;",
      "reported standard errors refer to deletion")
    obj$inference$bernoulli <- list(variance = 0.25, direction = direction,
                                    link.se = extra$se, critical = extra$settings$critical)
  }
  obj$inference$direction.refits <- refits
  .np_band_resolution_warn(obj$inference$resolution)
  if (!bootstrap && length(across) > 1L && !is.null(settings$critical)) {
    obj$inference$settings$critical <- NULL
    obj$inference$critical.by.target <- vapply(across, function(f) f$settings$critical, numeric(1L))
  }
  raw[[1L]] <- obj
  display <- attr(raw, "np_plot_display", exact = TRUE)
  if (bootstrap) display$resampling <- list(law = law, block_length = block, wild_multiplier = wild)
  if (!is.null(display$common_ylim)) display$common_ylim <- range(
    display$common_ylim, center, unlist(bands), finite = TRUE)
  if (isTRUE(selection[["structural.sd"]]) || unit.pairs) {
    display$caption <- list(band = scope, suppressed = "sub" %in% names(dots),
      construction = if (unit.pairs) "unit-refitted-percentile" else "structural-sd")
  } else if (!"sub" %in% names(dots)) display$caption <- list(band = scope,
    construction = if (bootstrap && interval=="asymmetric-sd") "joint index signed limits")
  attr(raw, "np_plot_display") <- display
  .np_plot_structural_finish(raw, bws, dots, engine, seed)
}
