.np_regression_global_groups <- function(bws, train, evaluation, h = NULL) {
  if (!identical(bws[["type"]], "fixed") || bws[["ncon"]] != 1L ||
      bws[["nord"]] != 0L || bws[["nuno"]] != 0L ||
      !identical(bws[["ckerbound"]], "none") ||
      !(bws[["regtype"]] %in% c("lc", "ll") ||
        identical(bws[["regtype"]], "lp") && bws[["degree"]] %in% 0:1) ||
      identical(getOption("np.largeh"), FALSE)) return(NULL)
  code <- switch(bws[["ckertype"]], gaussian = 0L, epanechnikov = 4L, uniform = 8L)
  if (is.null(code) || (code != 8L && bws[["ckerorder"]] != 2L)) return(NULL)
  if (is.null(h)) h <- .np_physical_bandwidth(bws)
  .Call("C_np_regression_global_groups", as.double(train), as.double(evaluation),
        as.double(h), code, PACKAGE = "npRmpi")
}

# Reuse the native fit and its MPI ownership for each compatible sub-batch.
# A left and a right exterior point can both be global when evaluated alone
# even though their joint span would select the local calculation.
.np_regression_fit_groups <- function(groups, fit, econ, ey, opt, m) {
  if (!isTRUE(attr(groups, "split", exact = TRUE))) return(fit(econ, ey, opt, m))
  out <- NULL
  for (rows in split(seq_len(m), groups)) {
    size <- length(rows)
    opt$num_obs_eval <- size
    observed <- if (isTRUE(as.logical(opt$ey_is_ty))) ey else ey[rows]
    part <- fit(econ[rows, , drop = FALSE], observed, opt, size)
    if (is.null(out)) {
      out <- lapply(part[c("mean", "merr", "g", "gerr")],
                    function(v) if (is.null(v)) NULL else numeric(m))
      out$xtra <- part$xtra
    }
    for (name in c("mean", "merr", "g", "gerr"))
      if (!is.null(part[[name]])) out[[name]][rows] <- part[[name]]
    if (isTRUE(attr(part, ".np.variance.unavailable", exact = TRUE)))
      attr(out, ".np.variance.unavailable") <- TRUE
    for (name in c(".np.empty.rows", ".np.gradient.structural.zero")) {
      values <- attr(part, name, exact = TRUE)
      if (!is.null(values)) {
        combined <- attr(out, name, exact = TRUE)
        if (is.null(combined)) combined <- vector(typeof(values), m)
        combined[rows] <- values
        attr(out, name) <- combined
      }
    }
  }
  if (!as.logical(opt$ey_is_ty))
    out$xtra <- .Call("C_np_regression_batch_statistics", as.double(ey), out$mean,
                      PACKAGE = "npRmpi")
  out
}

.np_regression_hat_groups <- function(bws, txdat, exdat, groups, s, constant,
                                      y = NULL, allow.empty.rows = FALSE) {
  training <- is.null(exdat)
  evaluation <- if (training) txdat else exdat
  m <- nrow(evaluation)
  n <- nrow(txdat)
  apply <- !is.null(y)
  out <- matrix(0, m, if (apply) ncol(y) else n)
  ridge <- numeric(m)
  empty <- integer(m)
  partitions <- if (isTRUE(attr(groups, "split", exact = TRUE)))
    split(seq_len(m), groups) else list(seq_len(m))
  for (rows in partitions) {
    points <- evaluation[rows, , drop = FALSE]
    if (groups[rows[1L]] == 0L) {
      block <- .npreghat_complete(bws = bws, txdat = txdat, exdat = points, s = s,
        output = if (apply) "apply" else "matrix", y = y,
        .np.defer.empty.rows = TRUE, .np.require.finite = !allow.empty.rows)
    } else if (constant) {
      if (!any(s)) {
        out[rows, ] <- if (apply) rep(colMeans(y), each = length(rows)) else 1/n
      } else if (!identical(bws[["ckertype"]], "uniform")) {
        # The ordinary LC gradient keeps the distance-dependent derivative
        # kernel even when the level uses K(0) at every observation.
        peak <- switch(bws[["ckertype"]], gaussian = stats::dnorm(0),
                       epanechnikov = 0.75 / sqrt(5))
        h <- .np_physical_bandwidth(bws)
        kbw <- kbandwidth(bws)
        # Bound the temporary weight matrix when applying several responses.
        width <- max(1, floor(4 * 1024^2 / (8 * as.double(n))))
        for (first in seq(1, length(rows), by = width)) {
          tile <- seq.int(first, min(first + width - 1, length(rows)))
          kw <- .np_kernel_weights_direct(kbw, txdat, points[tile, , drop = FALSE],
                                          operator = "derivative", bandwidth.divide = FALSE)
          kw <- sweep(kw, 2L, colMeans(kw), "-") / peak / n / h
          out[rows[tile], ] <- if (apply) crossprod(kw, y) else t(kw)
        }
      }
      next
    } else {
      block <- .npRmpi_with_local_regression(.npreghat_fitted_capture(bws, txdat, if (training) NULL else points, s,
        y = y, apply = apply, allow.empty.rows = allow.empty.rows))
    }
    out[rows, ] <- block
    row.ridge <- attr(block, "ridge.used", exact = TRUE)
    if (!is.null(row.ridge)) ridge[rows] <- row.ridge
    flags <- attr(block, ".np.empty.rows", exact = TRUE)
    if (!is.null(flags)) empty[rows] <- flags
  }
  attr(out, "ridge.used") <- ridge
  if (any(empty != 0L)) attr(out, ".np.empty.rows") <- empty
  out
}
