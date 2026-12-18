# Finite-grid response rows for a noniterated smooth-coefficient model.
# A zero-based coefficient component follows the fitted projection convention
# (intercept zero). A NULL component targets the full conditional mean.
.np_plot_scoef_response_rows <- function(bws, x, z, y, ex, ez, component = NULL) {
  if (is.null(component))
    return(npscoefhat(bws, txdat = x, tzdat = z, exdat = ex, ezdat = ez,
                      output = "matrix", iterate = FALSE))
  state <- .np_scoef_fit_internal(bws = bws, txdat = x, tzdat = z, tydat = y,
    exdat = ex, ezdat = ez, se = FALSE, iterate = FALSE,
    .np_coefficient_projection = component)
  .npscoef_coefficient_projection_block(state, 1L, nrow(ez))
}

# Retain one fitted moment/ridge state when composing training blocks.
# LC generalized NN uses the original donor identity at training coordinates.
# Positive-degree moments use explicit evaluation geometry, including at training.
.np_plot_scoef_row_owner <- function(bws, x, z, y, ex = NULL, ez = NULL, component = NULL,
                                     validate = NULL) {
  training <- is.null(ex)
  args <- list(bws = bws, txdat = x, tzdat = z, tydat = y, se = FALSE,
               iterate = FALSE, .np_coefficient_projection = if (is.null(component)) 0L else component)
  if (!training) {
    args$exdat <- ex
    args$ezdat <- ez
  }
  state <- do.call(.np_scoef_fit_internal, args)
  if (!is.null(validate) && !validate(state)) return(NULL)
  W <- cbind(1, toMatrix(adjustLevels(if (training) x else ex, bws$xdati)))
  if (!is.null(component)) {
    W[,] <- 0
    W[, component + 1L] <- 1
  }
  mapped <- training && identical(bws[["type"]], "generalized_nn") &&
    ncol(state$basis.eval) == 1L && !state$global
  function(at) {
    eval <- if (state$global) 1L else at
    args <- list(bws = state$bws, txdat = state$z.train, exdat = state$z.eval[eval, , drop = FALSE],
      bandwidth.divide = TRUE, return.kernel.weights = TRUE,
      .np.internal.bandwidth.divide.weights = TRUE)
    if (mapped) args$.np.internal.eval.train.index <- as.integer(at)
    weights <- if (mapped) .np_plot_with_local_compiled_eval(do.call(.npscoef_npksum, args))$kw else
      do.call(.npscoef_npksum, args)$kw
    out <- matrix(NA_real_, length(at), nrow(x))
    for (k in seq_along(at)) {
      i <- at[k]
      if (i %in% state$invalid) next
      moment <- state$tww[, , if (state$global) 1L else i]
      ridge <- state$ridge[i]
      contrast <- kronecker(W[i, ], state$basis.eval[i, ])
      v <- drop(solve(t(moment + diag(ridge, nrow(moment))), contrast))
      if (ridge > 0)
        v[1L] <- v[1L] + npRidgeInterceptCorrection(ridge, v[1L], moment[1L, 1L])
      out[k, ] <- weights[, if (state$global) 1L else k] * drop(state$design %*% v)
    }
    out
  }
}

# One ordinary fixed-bandwidth pilot per observed categorical stratum. The
# fitted structural mean stays affine in the linear design in every stratum.
# Construct a bandwidth once per observed categorical stratum. Both structural
# families use the same pilot geometry and keep the coefficient restrictions
# specific to the fitted model.
.np_plot_structural_pilot_strata <- function(z) {
  numeric.cols <- vapply(z, is.numeric, TRUE)
  if (!any(numeric.cols) || !all(vapply(z[!numeric.cols], is.factor, TRUE)))
    stop("the structural pilot requires continuous modifiers and categorical strata", call. = FALSE)
  continuous <- names(z)[numeric.cols]
  cats <- names(z)[!numeric.cols]
  support <- lapply(z[cats], unique)
  key <- function(fr) {
    if (!length(cats)) return(rep.int("1", nrow(fr)))
    .np_pljoint_stratum_keys(fr[cats], support)
  }
  donors <- split(seq_len(nrow(z)), key(z))
  scale <- vapply(z[continuous], stats::sd, 0.0)
  if (any(!is.finite(scale) | scale <= 0)) stop("undefined continuous modifier scale", call. = FALSE)
  targets <- function(ez) {
    groups <- split(seq_len(nrow(ez)), key(ez))
    if (!all(names(groups) %in% names(donors))) stop("unobserved pilot stratum", call. = FALSE)
    groups
  }
  list(column = continuous, donors = donors, targets = targets, scale = scale)
}

# A smoothed residual can be nonzero even when a linear combination of X
# is exactly an affine function of the modifiers. Check that necessary
# identification condition separately, including in resampled designs.
.np_plot_structural_check_rank <- function(residual, x) {
  norms <- .np_pljoint_col_norms(x)
  tryCatch(.np_pljoint_identified_qr(residual, norms, .Machine$double.eps * norms),
    np_pljoint_invalid = function(e)
      stop("structural bands require identified coefficients: ", e$reason, call. = FALSE))
  invisible(NULL)
}

.np_plot_structural_check_slopes <- function(x, z, groups, common, degree = NULL) {
  X <- toMatrix(x)
  if (any(lengths(groups) == 0L))
    stop("sample omitted an entire pilot stratum. Check support for every modifier combination.",
         call. = FALSE)
  if (common) {
    Z <- cbind(1, as.matrix(z))
    residual <- matrix(0, nrow(X), ncol(X))
    for (ii in groups)
      residual[ii, ] <- qr.resid(qr(Z[ii, , drop = FALSE], tol = .Machine$double.eps),
                                 X[ii, , drop = FALSE])
    return(.np_plot_structural_check_rank(residual, X))
  }

  # The varying-coefficient pilot fits every linear column times every
  # polynomial term. Checking X against affine Z misses product aliases.
  terms <- npLpCompleteTermStatus("glp", degree)
  if (!terms$capacity.ok)
    stop("the varying-coefficient pilot exceeds polynomial term capacity", call. = FALSE)
  columns <- as.double(terms$nterms) * (1L + ncol(X))
  if (any(lengths(groups) <= columns))
    stop("the varying-coefficient pilot needs more observations than terms in each stratum",
         call. = FALSE)
  for (ii in groups) {
    basis <- W.lp(xdat = z[ii, , drop = FALSE], degree = degree, basis = "glp",
                  bernstein.basis = TRUE)
    tensor <- .npscoef_row_tensor_design(cbind(1, X[ii, , drop = FALSE]), basis)
    norms <- .np_pljoint_col_norms(tensor)
    tryCatch(.np_pljoint_identified_qr(tensor, norms, .Machine$double.eps * norms),
      np_pljoint_invalid = function(e)
        stop("the varying-coefficient pilot is rank deficient within a modifier stratum. ",
             "Check distinct continuous values and linear covariate variation.", call. = FALSE))
  }
  invisible(NULL)
}

.np_plot_structural_pilot_rate <- function(degree, dimensions) {
  1 / (4L * (degree %/% 2L + 1L) + dimensions)
}

.np_plot_scoef_polynomial_pilot <- function(x, z, y, degree, pool = FALSE) {
  setup <- .np_plot_structural_pilot_setup(x, z, y, degree, TRUE, pool)
  .np_plot_structural_check_slopes(x, z[setup$strata$column], setup$strata$donors,
                                   common = FALSE, degree = setup$pilots[[1L]][["degree"]])
  strata <- setup$strata
  ct <- strata$column
  pilots <- setup$pilots
  evaluate <- function(ex, ez, component = NULL) {
    groups <- strata$targets(ez)
    rows <- matrix(0, nrow(ez), nrow(z))
    for (name in names(groups)) {
      donors <- strata$donors[[name]]
      at <- groups[[name]]
      rows[at, donors] <- .np_plot_scoef_response_rows(pilots[[name]],
        x[donors, , drop = FALSE], z[donors, ct, drop = FALSE], y[donors],
        ex[at, , drop = FALSE], ez[at, ct, drop = FALSE], component)
    }
    rows
  }
  # Construct the training owner once per stratum. A block can cross strata;
  # use the original donor positions for both the projection and its diagonal.
  owners <- lapply(names(strata$donors), function(name) {
    ii <- strata$donors[[name]]
    .np_plot_scoef_row_owner(pilots[[name]], x[ii, , drop = FALSE],
      z[ii, ct, drop = FALSE], y[ii])
  })
  group <- local <- integer(nrow(z))
  for (j in seq_along(owners)) {
    ii <- strata$donors[[j]]
    group[ii] <- j
    local[ii] <- seq_along(ii)
  }
  training <- function(ii) {
    rows <- matrix(0, length(ii), nrow(z))
    for (j in unique(group[ii])) {
      at <- which(group[ii] == j)
      rows[at, strata$donors[[j]]] <- owners[[j]](local[ii[at]])
    }
    rows
  }
  list(evaluation = evaluate, training = training, setup = setup)
}

# The regression helper accepts at most 500 output rows per call. Chunk user
# grids on that axis while its inner operator streams blocks of training rows.
.np_plot_structural_compose <- function(H, owner) {
  if (nrow(H) <= 500L) return(.np_bias_right_compose(H, owner))
  out <- matrix(0, nrow(H), ncol(H))
  for (first in seq.int(1L, nrow(H), by = 500L)) {
    at <- seq.int(first, min(nrow(H), first + 499L))
    out[at, ] <- .np_bias_right_compose(H[at, , drop = FALSE], owner)
  }
  out
}

# Eval rows are small; training rows are consumed in blocks. Both the pilot
# correction and its sampling fluctuation must use this same corrected row.
.np_plot_scoef_corrected_process <- function(bws, x, z, y, ex, ez, component = NULL, pool = FALSE) {
  # Small projections otherwise launch a collective for each short block
  # within each stratum. Keep only this setup local. The draws have their
  # own distributed owner and large fitted projections retain kernel fanout.
  work <- as.double(nrow(z)) * (nrow(z) + nrow(ez)) * (ncol(x) + 1L)
  threshold <- getOption("npRmpi.hat.operator.fanout.min.work", 2e7)
  if (is.numeric(threshold) && length(threshold) == 1L && is.finite(threshold) &&
      work < threshold)
    return(.np_plot_with_local_compiled_eval(
      .np_plot_scoef_project(bws, x, z, y, ex, ez, component, pool)))
  .np_plot_scoef_project(bws, x, z, y, ex, ez, component, pool)
}

.np_plot_scoef_project <- function(bws, x, z, y, ex, ez, component, pool) {
  main.degree <- if (identical(bws[["regtype"]], "ll")) 1L else max(0L, bws[["degree"]])
  degree <- max(2L, main.degree + 1L)
  if (is.null(bws[["zdati"]])) {
    # The pilot estimates E[Y|X] directly. Separate coefficient curves
    # cannot be recovered when their conditioning variables are X itself.
    setup <- .np_plot_structural_pilot_setup(x, x, y, degree, FALSE)
    main <- npscoefhat(bws, txdat = x, exdat = ex, output = "matrix")
    owner <- .np_plot_plreg_operator(setup$pilots[[1L]], x, y, rbind(x, ex))
    initial <- owner(nrow(x) + seq_len(nrow(ex)))
    process <- .np_plot_structural_pilot_process(main, initial, owner, y)
    process$setup <- setup
    return(process)
  }
  pilot <- .np_plot_scoef_polynomial_pilot(x, z, y, degree, pool)
  eval.rows <- .np_plot_scoef_row_owner(bws, x, z, y, ex, ez, component)
  main <- eval.rows(seq_len(nrow(ez)))
  initial <- pilot$evaluation(ex, ez, component)
  process <- .np_plot_structural_pilot_process(main, initial, pilot$training, y,
    strata = if (pool) pilot$setup$strata$donors)
  process$setup <- pilot$setup
  process
}

# Use the same pilot rows for the correction, leverage and response residual.
# Streaming by donors keeps training storage linear for a fixed plot grid.
.np_plot_structural_pilot_map <- function(main, initial, training, y, need.energy) {
  n <- length(y)
  composed <- matrix(0, nrow(main), n)
  leverage <- fitted <- numeric(n)
  energy <- if (need.energy) numeric(n)
  for (first in seq.int(1L, n, by = 16L)) {
    ii <- seq.int(first, min(n, first + 15L))
    P <- training(ii)
    if (!identical(dim(P), c(length(ii), n)) || any(!is.finite(P)))
      stop("invalid structural pilot row", call. = FALSE)
    composed <- composed + main[, ii, drop = FALSE] %*% P
    leverage[ii] <- P[cbind(seq_along(ii), ii)]
    fitted[ii] <- drop(P %*% y)
    if (need.energy) {
      P[cbind(seq_along(ii), ii)] <- leverage[ii] - 1
      energy[ii] <- rowSums(P^2)
    }
  }
  corrected <- main + initial - composed
  if (any(!is.finite(corrected))) stop("nonfinite structural projection", call. = FALSE)
  list(rows = corrected, fitted = fitted, leverage = leverage, energy = energy)
}

# Under common noise and a reproduced mean, the ratio estimates the variance.
.np_plot_structural_pooled_sd <- function(residual, energy) {
  sqrt(sum(residual^2) / sum(energy))
}

.np_plot_structural_pilot_process <- function(main, initial, training, y, variance = NULL, strata = NULL) {
  map <- .np_plot_structural_pilot_map(main, initial, training, y, !is.null(strata))
  leverage <- map$leverage
  fitted <- map$fitted
  if (is.null(variance)) {
    if (any(abs(1 - leverage) <= sqrt(.Machine$double.eps)))
      stop("pilot HC3 requires training leverage distinct from one", call. = FALSE)
    residual <- (y - fitted) / (1 - leverage)
  } else {
    residual <- sqrt(rep_len(variance, length(y)))
  }
  pooled <- NULL
  if (!is.null(strata)) {
    pooled <- numeric(length(y))
    for (ii in strata)
      pooled[ii] <- .np_plot_structural_pooled_sd(y[ii] - fitted[ii], map$energy[ii])
    if (any(!is.finite(pooled)) || any(pooled <= 0))
      stop("undefined within-stratum residual scale", call. = FALSE)
  }
  list(estimate = drop(main %*% y), center = drop(map$rows %*% y),
       rows = map$rows, residual = residual, fitted = fitted, pooled = pooled)
}

# MPI's adaptive LC mean is explicitly replaced by the normalized raw
# kernel calculation in .np_regression_direct. Reuse that exact mean in
# bounded evaluation blocks. Adaptive radii depend only on training donors.
.np_plot_structural_adaptive_lc <- function(bws) {
  identical(bws[["type"]], "adaptive_nn") &&
    identical(npValidatedConditionalRegSpec(bws, where = "structural correction",
      ncon.field = "ncon")$regtype.engine, "lc")
}

.np_plot_structural_adaptive_mean <- function(bws, z, y, ez = NULL) {
  if (is.null(ez)) ez <- z
  y <- .np_hat_response(y, bws[["ydati"]])
  out <- numeric(nrow(ez))
  for (first in seq.int(1L, nrow(ez), by = 32L)) {
    ii <- seq.int(first, min(nrow(ez), first + 31L))
    out[ii] <- .np_regression_lc_mean_from_kernel_weights(bws, z, y, ez[ii, , drop = FALSE])
  }
  out
}

# The adaptive LP tree consumes literal donor kernels. Other fits can
# pool categorical levels or flatten a continuous kernel over the full grid.
# In both cases use the adjoint accepted by the original fitted solve.
.np_plot_plreg_corrected_operator <- function(bws, xdat, ydat, exdat = NULL) {
  if (.np_plot_structural_adaptive_lc(bws)) {
    evaluation <- if (is.null(exdat)) xdat else exdat
    return(function(ii) .npreghat_exact_lc_matrix_from_kernel_weights(
      bws, xdat, evaluation[ii, , drop = FALSE]))
  }
  if (identical(bws[["type"]], "adaptive_nn") &&
      identical(.npreg_fit_tree_code(bws, bws$ncon, bws$nuno + bws$nord), DO_TREE_YES)) {
    spec <- npValidatedConditionalRegSpec(bws, where = "structural correction",
                                          ncon.field = "ncon")
    if (!npIsCanonicalLp0Spec(spec, bws$ncon))
      return(.np_plot_plreg_operator(bws, xdat, ydat, exdat))
  }
  .np_plot_lsq_gate_level_operator(bws, xdat, ydat, exdat)
}

.np_plot_plreg_polynomial_pilot <- function(x, z, y, ex, ez, degree = 2L, pool = FALSE) {
  setup <- .np_plot_structural_pilot_setup(x, z, y, degree, FALSE, pool)
  .np_plot_structural_check_slopes(x, z[setup$strata$column], setup$strata$donors, common = TRUE)
  strata <- setup$strata
  ct <- strata$column
  n <- nrow(z)
  g <- nrow(ez)
  frames <- rbind(z, ez)
  groups <- strata$targets(frames)
  owners <- lapply(names(groups), function(name) {
    ii <- strata$donors[[name]]
    train <- z[ii, ct, drop = FALSE]
    bw <- setup$pilots[[name]]
    .np_plot_plreg_operator(bw, train, y[ii], frames[groups[[name]], ct, drop = FALSE])
  })
  names(owners) <- names(groups)
  # Convert global row positions to their positions in the compact fitted
  # projection. This preserves repeated or permuted evaluation coordinates.
  group.id <- local.id <- integer(n + g)
  for (j in seq_along(groups)) {
    at <- groups[[j]]
    group.id[at] <- j
    local.id[at] <- seq_along(at)
  }
  kernel <- function(ii) {
    out <- matrix(0, length(ii), n)
    for (j in unique(group.id[ii])) {
      k <- which(group.id[ii] == j)
      donors <- strata$donors[[names(groups)[j]]]
      out[k, donors] <- owners[[j]](local.id[ii[k]])
    }
    out
  }

  X <- as.matrix(x)
  sx <- matrix(0, n, ncol(X))
  for (first in seq.int(1L, n, by = 16L)) {
    ii <- seq.int(first, min(n, first + 15L))
    sx[ii, ] <- kernel(ii) %*% X
  }
  rx <- X - sx
  q <- .np_plot_structural_profile_qr(X, sx)
  K <- matrix(0, ncol(X), n)
  K[q$pivot, ] <- backsolve(qr.R(q), t(qr.Q(q)))
  A <- K - .np_plot_structural_compose(K, kernel)
  E <- kernel(n + seq_len(g))
  list(evaluation = E + (as.matrix(ex) - E %*% X) %*% A,
       training = function(ii) kernel(ii) + rx[ii, , drop = FALSE] %*% A,
       coefficient = A, setup = setup)
}

.np_plot_plreg_corrected_process <- function(bws, x, z, y, ex, ez, slope = FALSE,
                                              cache = NULL, pool = FALSE) {
  state <- .np_plot_plreg_influence(bws, x, y, z, ex, ez, cache = cache,
    response.rows = TRUE, block.bytes = 64 * as.double(nrow(x)) * 16)
  H <- if (slope) state$coefficient else state$evaluation(seq_len(nrow(ex)))
  degree <- max(2L, unlist(lapply(bws[["bw"]], function(k) k[["degree.engine"]])) + 1L)
  pilot <- .np_plot_plreg_polynomial_pilot(toMatrix(x), z, y,
    toMatrix(adjustLevels(ex, untangle(x))), ez, degree, pool)
  P <- if (slope) pilot$coefficient else pilot$evaluation
  process <- .np_plot_structural_pilot_process(H, P, pilot$training, y,
    strata = if (pool) pilot$setup$strata$donors)
  process$setup <- pilot$setup
  process
}


# Joint CV identifies slopes with the occurrence-deleted design. Its fitted
# mean restores the response origin after the local solve. Reuse both owners.
.np_plot_joint_corrected_process <- function(fit, ex, ez, slope = FALSE, pool = FALSE) {
  b <- fit$bws
  .np_pljoint_tuning_provenance(b)
  if (isTRUE(fit$diagnostics$saturated) ||
      fit$diagnostics$rank.without.ridge < length(fit$coef) ||
      fit$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
    stop("joint inference requires identified slopes and residual information", call. = FALSE)
  d <- b$training
  A <- fit$inference$map
  if (is.null(A)) A <- .np_pljoint_coef_map(fit, 16L)
  H <- if (slope) A else .np_pljoint_mean_rows(fit, A, ex, ez, seq_len(nrow(ez)), FALSE)
  degree <- max(2L, b$smoother$degree.engine + 1L)
  pilot <- .np_plot_plreg_polynomial_pilot(toMatrix(d$x), d$z, d$y,
    toMatrix(adjustLevels(ex, untangle(d$x))), ez, degree, pool)
  P <- if (slope) pilot$coefficient else pilot$evaluation
  variance <- if (identical(fit$inference$variance.method, "supplied variances")) fit$inference$variance
  process <- .np_plot_structural_pilot_process(H, P, pilot$training, d$y, variance,
    strata = if (pool) pilot$setup$strata$donors)
  process$setup <- pilot$setup
  process
}

.np_plot_structural_profile_qr <- function(X, sx) {
  q <- qr(X - sx, tol = .Machine$double.eps)
  formation <- vapply(seq_len(ncol(X)), function(j)
    .np_plreg_residual_formation_error(X[,j], sx[,j]), 0.0)
  .np_plreg_check_residualized_rank(q, ncol(X), "partially linear pilot", formation)
  q
}

.np_plot_structural_pilot_setup <- function(x, z, y, degree, smooth, pool = FALSE) {
  strata <- .np_plot_structural_pilot_strata(z)
  ct <- strata$column
  if (pool && length(ct) < ncol(z))
    .np_plot_require_profile_variance(z[setdiff(names(z), ct)], strata$donors)
  exponent <- .np_plot_structural_pilot_rate(degree, length(ct))
  pilots <- lapply(strata$donors, function(ii) {
    train <- z[ii, ct, drop = FALSE]
    width <- unname(strata$scale * length(ii)^(-exponent))
    spec <- list(ckertype = "gaussian", ckerorder = 2L, regtype = "lp",
                 degree = rep.int(degree, length(ct)), basis = "glp", bernstein.basis = TRUE)
    if (smooth)
      .npscoefbw_build_scbandwidth(x[ii, , drop = FALSE], y[ii], train, width, FALSE,
                                   c(spec, list(bandwidth = width)))
    else
      .np_semihat_make_regbw_state(spec, train, y[ii], width)
  })
  list(strata = strata, pilots = pilots)
}

.np_plot_structural_pairs_spec <- function(bws, x, z, y, ex, ez, component, slopes, pilot) {
  strata <- pilot$strata
  group <- integer(nrow(z))
  target <- integer(nrow(ez))
  groups <- strata$targets(ez)
  for (j in seq_along(strata$donors)) {
    group[strata$donors[[j]]] <- j
    target[groups[[names(strata$donors)[j]]]] <- j
  }
  list(bws = bws, x = x, z = z, y = y, ex = ex, ez = ez, component = component, slopes = slopes,
       pilot = pilot$pilots, continuous = strata$column, group = group, target = target)
}
