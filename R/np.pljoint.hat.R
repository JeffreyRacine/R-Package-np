.np_pljoint_hat_apply_rows <- function(sm, z, ez, rows, training, partial) {
  at <- ez[rows, , drop = FALSE]
  if (sm$ncon == 0L)
    return(.np_pljoint_cat_cache(z, partial, need.deleted = FALSE)(sm, ez = at))
  .npreghat_exact_lp_apply_from_regression_core(bws = sm, txdat = z, exdat = at,
    y = partial, basis = sm$basis.engine, degree = sm$degree.engine,
    bernstein.basis = sm$bernstein.basis.engine, joint.prediction = TRUE,
    query.rows = if (training) rows, allow.empty.rows = TRUE)
}

# A joint hat conditions on the supplied tuning. Deleted rows identify the
# slope; the full smoother evaluates the partial response on the query grid.
.np_pljoint_hat <- function(bws, txdat, tzdat, exdat, ezdat, y, output,
                            training, ...) {
  .np_reject_unused_dots(list(...), "npplreghat")
  .np_pljoint_saved_smoother(bws)
  d <- bws$training
  tx <- toFrame(txdat)
  tz <- toFrame(tzdat)
  ex <- toFrame(exdat)
  ez <- toFrame(ezdat)
  if (!(tx %~% d$x) || !(tz %~% d$z) || !(ex %~% tx) || !(ez %~% tz))
    stop("joint hat predictors must match the bandwidth variables in type and order")
  .np_require_paired_rows(tx, tz, "txdat", "tzdat")
  .np_require_paired_rows(ex, ez, "exdat", "ezdat")
  if (anyNA(tx) || anyNA(tz))
    stop("joint hat training data require complete rows")
  if (!identical(tx, d$x) || !identical(tz, d$z)) {
    d <- .np_pljoint_data(adjustLevels(tx, untangle(d$x)), numeric(nrow(tx)),
                          adjustLevels(tz, bws$smoother$xdati))
    bws <- .np_pljoint_refit_bandwidth(bws, d)
    bws$training <- d
  }
  sm <- bws$smoother
  ex <- adjustLevels(ex, untangle(d$x), allowNewCells = TRUE)
  ez <- adjustLevels(ez, sm$xdati, allowNewCells = TRUE)
  if (any(vapply(c(ex, ez), function(v) is.numeric(v) && any(is.infinite(v)), TRUE)))
    stop("joint CV requires finite evaluation values")
  n <- nrow(d$x)
  if (output != "matrix") {
    if (is.null(y)) stop("argument 'y' is required for joint hat ", output)
    y <- as.matrix(.np_hat_response(y, sm$ydati))
    if (nrow(y) != n || !ncol(y) || any(!is.finite(y)))
      stop("joint hat requires one finite response per training row and response column")
    if (output == "constraint" && ncol(y) != 1L)
      stop("output='constraint' currently requires vector or one-column 'y' in npplreghat")
  }
  apply <- output == "apply"
  original <- toMatrix(d$x)
  x <- scale(original, center = TRUE, scale = FALSE)
  if (apply) yc <- scale(y, center = TRUE, scale = FALSE)
  rhs <- if (apply) cbind(x, yc) else x
  attr(sm, "np.pljoint.certify") <- TRUE
  deleted <- .np_pljoint_run(d$z, rhs, function(rows) rows(sm), nn = !identical(sm$type, "fixed"))
  ix <- seq_len(ncol(x))
  sx <- deleted[, ix, drop = FALSE]
  a <- x - sx
  input.error <- .Machine$double.eps * .np_pljoint_col_norms(original)
  if (is.na(.np_pljoint_reproduced_rank(d$z, x, sm, input.error)))
    .np_pljoint_invalid("residualized X is rank deficient")
  decomp <- .np_pljoint_identified_qr(a, pmax(.np_pljoint_col_norms(x),
                                                .np_pljoint_col_norms(sx)), input.error)
  rows <- which(complete.cases(ex, ez))
  width <- max(1L, min(128L, floor(2^20 / n)))
  if (apply) {
    beta <- qr.coef(decomp$qr, yc - deleted[, -ix, drop = FALSE])
    partial <- yc - x %*% beta
    result <- matrix(NA_real_, nrow(ex), ncol(y))
    if (length(rows)) {
      op <- list(kind = "hat.apply", count = length(rows), columns = ncol(y),
                 index = rows, ez = if (!training) ez, training = training)
      value <- .np_pljoint_run(d$z, partial, function(parts) parts(sm),
        nn = !identical(sm$type, "fixed"), operation = op)
      empty <- rows[is.na(value[, 1L])]
      if (length(empty)) .np_undefined_fit_rows(empty, "joint CV", !training,
        "kernel weights have zero effective mass")
      xe <- sweep(toMatrix(ex[rows, , drop = FALSE]), 2L, attr(x, "scaled:center"), "-")
      result[rows, ] <- sweep(value + xe %*% beta, 2L, attr(yc, "scaled:center"), "+")
    }
    if (ncol(result) == 1L) return(as.vector(result))
    return(result)
  }
  object <- list(bws = bws)
  map <- .np_pljoint_coef_map(object, width, q = decomp$qr)
  result <- if (output == "matrix") matrix(NA_real_, nrow(ex), n) else matrix(NA_real_, n, nrow(ex))
  for (block in .np_pljoint_blocks(length(rows), width)) {
    at <- rows[block]
    op <- list(kind = "hat.matrix", count = length(at), columns = n, index = at,
               x = d$x, ex = ex, ez = if (!training) ez, training = training)
    h <- .np_pljoint_run(d$z, t(map), function(parts) parts(sm),
      nn = !identical(sm$type, "fixed"), operation = op)
    if (output == "matrix") result[at, ] <- h else
      result[, at] <- .np_hat_constraint_from_matrix(h, y, "npplreghat")
  }
  missing.support <- if (output == "matrix") is.na(result[rows, 1L]) else is.na(result[1L, rows])
  if (any(missing.support)) .np_undefined_fit_rows(rows[missing.support], "joint CV", !training,
    "kernel weights have zero effective mass")
  result
}
