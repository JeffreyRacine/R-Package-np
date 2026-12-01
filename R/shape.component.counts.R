# At fixed resampling counts the Y smoother is linear in the response.
# Residualizing the X columns gives the slope influence matrix. Its product
# with the eval design then recovers an entire family of corrected means.
.np_shape_pl_pilot <- function(bws, s, z, x, component.rows) {
  train <- s$z
  n <- nrow(train)
  slope <- s$derivatives[["1"]]
  at <- unique(rbind(train, z))
  if (length(slope)) at <- unique(rbind(at, .np_shape_frame(slope$x, names(train))))
  bounds <- match(slope$x, at[[1L]])
  nb <- length(bounds)
  st <- match(train[[1]], at[[1]])
  unique.z <- unique(z[[1L]])
  ev <- match(unique.z, at[[1L]])
  plot.rows <- match(z[[1L]], unique.z)
  design <- .np_plreg_numeric_x_matrix(s$x, x, bws)
  X <- design$train
  p <- ncol(X)
  setup <- function(b) {
    lc <- npIsCanonicalLp0Spec(npValidatedConditionalRegSpec(b, where = "shape pilot", ncon.field = "ncon"), ncon = 1L)
    if (lc) {
      H <- npreghat(b, txdat = train, exdat = at, output = "matrix")
      dH <- if (nb) .np_shape_curve_rows(b, train[[1L]], slope$x, 1L)
      return(function(ct) {
        weighted <- sweep(H, 2L, ct, "*")
        denom <- .np_normalization_denominator(rowSums(weighted), "partially linear pilot")
        level <- weighted / denom
        if (!nb) return(level)
        change <- sweep(dH, 2L, ct, "*")
        tangent <- (change - level[bounds, , drop = FALSE] * rowSums(change)) / denom[bounds]
        rbind(level, tangent)
      })
    }
    apply <- .np_shape_univariate_lp_pilot(b, train, at[[1L]], FALSE,
      regression = TRUE, slope.nodes = bounds)
    function(ct) apply(matrix(ct, ncol = 1L))
  }
  bws <- .np_plot_oversmooth_plbandwidth_bws(bws)
  hats <- lapply(bws$bw, setup)
  ridge.seq <- npRidgeSequenceFromBase(n.train = n, ridge.base = 0, cap = 1)
  draw <- function(ct) {
    Y <- hats[[1L]](ct)
    smoothed <- vapply(seq_len(p), function(j) drop(hats[[j + 1L]](ct) %*% X[, j]), numeric(nrow(at) + nb))
    residual <- X - smoothed[st, , drop = FALSE]
    load <- sweep(residual, 1L, ct, "*")
    moment <- crossprod(load, residual)
    response <- t(load) - crossprod(load, Y[st, , drop = FALSE])
    for (r in ridge.seq) {
      system <- moment
      if (r > 0) diag(system) <- diag(system) + r
      beta <- tryCatch(solve(system, response), error = function(e) NULL)
      if (!is.null(beta) && all(is.finite(beta))) break
    }
    if (is.null(beta) || any(!is.finite(beta))) stop("partially linear pilot slope solve failed", call. = FALSE)
    # At fixed counts beta depends only on training rows. Its contribution
    # to the moving smooth component is -m_X'(z) beta.
    part <- function(i) Y[i, , drop = FALSE] - smoothed[i, , drop = FALSE] %*% beta
    rbind(part(ev), beta, if (nb) part(nrow(at) + seq_len(nb)))
  }
  load <- design$eval
  load[component.rows, ] <- 0
  m <- length(unique.z)
  list(rows = m + p + nb, slope.rows = m + p + seq_len(nb), add = function(counts) {
    total <- matrix(0, m + p + nb, n)
    for (j in seq_len(ncol(counts))) total <- total + draw(counts[, j])
    total
  }, evaluate = function(total) total[plot.rows, , drop = FALSE] + load %*% total[m + seq_len(p), , drop = FALSE])
}

# The structural design is affine in the X columns at every z.
# A coefficient is obtained by replacing its evaluation design row by e_j.
.np_shape_scoef_pilot <- function(bws, s, z, x, component.rows, gradient.index) {
  pilot <- .np_plot_oversmooth_scbandwidth_bws(bws)
  z.train <- if (is.null(s$z)) s$x else s$z
  slope <- s$derivatives[["1"]]
  unique.z <- if (length(slope)) unique(rbind(z, .np_shape_frame(slope$x, names(z)))) else unique(z)
  state <- .npscoef_lp_state(pilot, z.train, unique.z, where = "corrected coefficient rows")
  lc <- npIsCanonicalLp0Spec(state$spec, ncon = pilot$ncon)
  W <- cbind(1, toMatrix(adjustLevels(s$x, pilot$xdati)))
  load <- cbind(1, toMatrix(adjustLevels(x, pilot$xdati, allowNewCells = TRUE)))
  if (!is.null(gradient.index)) {
    load[, ] <- 0
    load[, gradient.index + 1L] <- 1
  }
  load[component.rows, ] <- 0
  load[component.rows, s$index] <- 1
  keep <- which(colSums(abs(load)) > 0)
  q <- ncol(W)
  m <- nrow(unique.z)
  at <- rep(seq_len(m), times = length(keep))
  E <- diag(q)[rep(keep, each = m), , drop = FALSE]
  if (lc) {
    rbw <- .npscoef_make_regbw(pilot, z.train)
  } else {
    rbw <- state$rbw
    W <- .npscoef_row_tensor_design(W, state$W.train)
    E <- .npscoef_row_tensor_design(E, state$W.eval[at, , drop = FALSE])
  }
  kw <- .np_kernel_weights_direct(
    txdat = state$z.train, exdat = state$z.eval, bws = rbw,
    bandwidth.divide = TRUE, kernel.pow = 1
  )
  kw <- matrix(kw, nrow = nrow(W))[, at, drop = FALSE]
  tangent <- NULL
  if (length(slope)) {
    if (!lc || q != 2L || is.null(gradient.index))
      stop("count-bootstrap coefficient slope bounds require a local-constant coefficient panel with one linear regressor", call. = FALSE)
    nodes <- match(slope$x, unique.z[[1L]]) + (match(s$index, keep) - 1L) * m
    # At fixed counts the coefficient target is the constant basis vector e_j.
    tangent <- list(nodes = nodes, rhs = matrix(0, length(nodes), q),
      dk = .np_shape_gaussian_pilot_dk(rbw, z.train[[1L]], unique.z[[1L]][at], kw, nodes))
  }
  add <- .np_shape_ranked_pilot(W, E, kw, tangent)
  lookup <- match(z[[1L]], unique.z[[1L]])
  evaluate <- function(total) {
    ans <- matrix(0, nrow(z), ncol(total))
    for (j in seq_along(keep)) ans <- ans + load[, keep[j]] * total[(j - 1L) * m + lookup, , drop = FALSE]
    ans
  }
  list(rows = length(at) + length(tangent$nodes), slope.rows = length(at) + seq_along(tangent$nodes),
       add = add, evaluate = evaluate)
}

.np_shape_component_pilot_rows <- function(object, s, x, z, gradient.index, request, blocklen) {
  nodes <- seq_len(nrow(s$nodes))
  z <- rbind(.np_shape_frame(s$nodes$x, names(z)), z)
  x <- rbind(s$x[rep.int(1L, length(nodes)), , drop = FALSE], x)
  law <- request$bootstrap
  if (law %in% c("fixed", "geom") && is.null(blocklen)) {
    blocklen <- b.star(s$x, round = TRUE)[1L, 1L]
  }
  n <- nrow(s$x)
  B <- request$B
  size <- max(1L, min(B, floor(8 * 1024^2 / (32 * (n + nrow(z))))))
  if (identical(s$family, "npplreg")) size <- min(size, max(1L, floor(2e5 / (n * (n + length(unique(z[[1L]])))))))
  pl <- s$family == "npplreg"
  pilot <- if (pl) {
    .np_shape_pl_pilot(object$bws, s, z, x, nodes)
  } else {
    .np_shape_scoef_pilot(object$bws, s, z, x, nodes, gradient.index)
  }
  total <- .np_shape_sum_pilot_counts(n, B, law, blocklen, size, pilot$add, pilot$rows)
  mean.pilot <- total / B
  rows <- pilot$evaluate(mean.pilot)
  derivatives <- list()
  if (length(pilot$slope.rows)) {
    bounds <- s$derivatives[["1"]]
    main <- .np_shape_derivative_matrix(object, s, bounds$x, 1L)
    slope <- 2 * main - mean.pilot[pilot$slope.rows, , drop = FALSE]
    derivatives <- list(list(s = 1L, env = bounds, A = sweep(slope, 2L, s$y, "*")))
  }
  list(nodes = rows[nodes, , drop = FALSE], evaluation = rows[-nodes, , drop = FALSE],
       derivatives = derivatives)
}
