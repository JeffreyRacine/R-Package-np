.np_udenshat_order <- function(s, bws, tdat) {
  if (!is.numeric(s) || !is.null(dim(s)) || length(s) != 1L ||
      is.na(s) || !s %in% 0:2)
    stop("s must be 0, 1 or 2 for npudenshat", call. = FALSE)
  if (s > 0 && !(ncol(tdat) == 1L && is.numeric(tdat[[1L]]) &&
                 bws$ncon == 1L && identical(bws$type, "fixed") &&
                 identical(bws$ckertype, "gaussian") && bws$ckerorder == 2L &&
                 identical(bws$ckerbound, "none")))
    stop("density derivatives require one continuous variable and a fixed, unbounded, second-order Gaussian kernel",
         call. = FALSE)
  as.integer(s)
}

# An unbounded Gaussian component has derivative factors -z and z^2 - 1,
# with z = (evaluation - observation)/h. Use log magnitudes so a tiny
# bandwidth or underflowed ordinate does not destroy a representable derivative.
.np_udenshat_derivative_rows <- function(bws, tdat, edat, y, output, s) {
  h <- as.double(.np_physical_bandwidth(bws))
  if (length(h) != 1L || !is.finite(h) || h <= 0)
    stop("density derivatives require a positive finite physical bandwidth", call. = FALSE)
  train <- as.double(tdat[[1L]])
  eval <- as.double(edat[[1L]])
  if (any(!is.finite(train)) || any(!is.finite(eval)))
    stop("density derivatives require finite coordinates", call. = FALSE)
  n <- length(train)
  apply <- identical(output, "apply")
  if (apply && is.null(y))
    stop("argument 'y' is required when output='apply'", call. = FALSE)
  ans <- matrix(0, length(eval), if (apply) ncol(y) else n)
  block <- max(1L, floor(65536 / n))
  log.scale <- (s + 1) * log(h) + log(n)
  for (first in seq.int(1L, length(eval), by = block)) {
    rows <- seq.int(first, min(first + block - 1, length(eval)))
    delta <- outer(eval[rows], train, "-")
    z <- delta / h
    # Subtract after scaling only where subtraction of finite inputs overflowed.
    if (any(is.infinite(delta))) {
      ij <- which(is.infinite(delta), arr.ind = TRUE)
      z[ij] <- eval[rows[ij[, 1L]]] / h - train[ij[, 2L]] / h
    }
    log.kernel <- dnorm(z, log = TRUE)
    root <- if (s == 1L) 0 else 1
    keep <- is.finite(log.kernel) & abs(z) != root
    u <- z[keep]
    if (s == 1L) {
      direction <- -sign(u)
      log.factor <- log(abs(u))
    } else {
      direction <- sign(abs(u) - 1)
      log.factor <- log(abs(abs(u) - 1)) + log1p(abs(u))
    }
    weights <- matrix(0, length(rows), n)
    weights[keep] <- direction * exp(log.kernel[keep] + log.factor - log.scale)
    if (any(!is.finite(weights)))
      stop("density derivative exceeds the finite numeric range", call. = FALSE)
    ans[rows, ] <- if (apply) weights %*% y else weights
  }
  if (apply && ncol(ans) == 1L) as.vector(ans) else ans
}

.np_udenshat_local_chunk <- function(bws,
                                     tdat,
                                     edat,
                                     y = NULL,
                                     output = c("matrix", "apply"),
                                     n.train = nrow(tdat),
                                     train.is.eval = FALSE, s = 0L) {
  output <- match.arg(output)
  if (s > 0L) return(.np_udenshat_derivative_rows(bws, tdat, edat, y, output, s))

  if (identical(output, "apply")) {
    if (is.null(y))
      stop("argument 'y' is required when output='apply'")

    if (ncol(y) > 1L && identical(bws$type, "fixed")) {
      return(.np_direct_operator_apply(
        kbw = bws, txdat = tdat, exdat = edat,
        operator = "normal", rhs = y, where = "npudenshat direct operator apply",
        train.is.eval = train.is.eval, separate.columns = TRUE) / n.train)
    }

    rhs <- if (ncol(y) == 1L) {
      y
    } else {
      lapply(seq_len(ncol(y)), function(j) y[, j, drop = FALSE])
    }

    apply_one <- function(rhs.col) {
      if (identical(bws$type, "fixed")) {
        .np_direct_operator_apply(
          kbw = bws,
          txdat = tdat,
          exdat = edat,
          operator = "normal",
          rhs = rhs.col,
          where = "npudenshat direct operator apply",
          train.is.eval = train.is.eval
        ) / n.train
      } else {
        .np_exact_operator_apply(
          kbw = bws,
          txdat = tdat,
          exdat = edat,
          operator = "normal",
          rhs = rhs.col,
          where = "npudenshat exact operator apply",
          train.is.eval = train.is.eval
        ) / n.train
      }
    }

    out <- if (is.list(rhs)) {
      do.call(cbind, lapply(rhs, apply_one))
    } else {
      apply_one(rhs)
    }

    if (ncol(out) == 1L)
      return(as.vector(out))
    return(out)
  }

  if (identical(bws$type, "fixed")) {
    .np_direct_operator_matrix(
      kbw = bws,
      txdat = tdat,
      exdat = edat,
      operator = "normal",
      where = "npudenshat direct operator",
      train.is.eval = train.is.eval
    ) / n.train
  } else {
    .np_exact_operator_matrix(
      kbw = bws,
      txdat = tdat,
      exdat = edat,
      operator = "normal",
      where = "npudenshat exact operator",
      train.is.eval = train.is.eval
    ) / n.train
  }
}

npudenshat <- function(bws,
                       tdat = stop("training data 'tdat' missing"),
                       edat,
                       y = NULL,
                       output = c("matrix", "apply"), s = 0L) {
  if (!missing(bws)) .np_shape_guard(bws)
  output <- match.arg(output)

  if (!inherits(bws, "bandwidth")) {
    stop("argument 'bws' must inherit from class 'bandwidth' in npudenshat()")
  }

  tdat <- toFrame(tdat)
  if (!missing(s)) s <- .np_udenshat_order(s, bws, tdat)
  no.e <- missing(edat)

  if (!no.e) {
    edat <- toFrame(edat)
    if (!(tdat %~% edat))
      stop("'tdat' and 'edat' are not similar data frames!")
  }

  if (!is.null(y)) {
    y <- .np_hat_response(y, NULL)
    if (is.factor(y) || is.vector(y)) {
      y <- matrix(as.double(y), ncol = 1L)
    } else {
      y <- as.matrix(y)
      storage.mode(y) <- "double"
    }

    if (nrow(y) != nrow(tdat))
      stop("number of rows in 'y' must match the number of training rows in 'tdat'")
  }

  keep.rows <- rep_len(TRUE, nrow(tdat))
  rows.omit.train <- .np_current_rows_omit(tdat)
  if (!is.null(y))
    rows.omit.train <- union(rows.omit.train, attr(stats::na.omit(as.data.frame(y)), "na.action"))

  if (length(rows.omit.train) > 0L)
    keep.rows[as.integer(rows.omit.train)] <- FALSE

  if (!any(keep.rows))
    stop("Training data has no rows without NAs")

  tdat <- .np_data_rows(tdat, keep.rows)
  if (!is.null(y))
    y <- y[keep.rows, , drop = FALSE]

  if (!no.e) {
    keep.eval <- rep_len(TRUE, nrow(edat))
    rows.omit.eval <- .np_current_rows_omit(edat)
    if (length(rows.omit.eval) > 0L)
      keep.eval[as.integer(rows.omit.eval)] <- FALSE
    if (!any(keep.eval))
      stop("Evaluation data has no rows without NAs")
    edat <- .np_data_rows(edat, keep.eval)
  }

  n.train <- nrow(tdat)
  edat.full <- if (no.e) tdat else edat

  fanout <- if (no.e && s == 0L) NULL else .npRmpi_hat_operator_row_fanout(
    fun.name = "npudenshat",
    bws = bws,
    tdat = tdat,
    edat = edat.full,
    y = y,
    output = output,
    what = "npudenshat", s = s
  )
  if (!is.null(fanout) && identical(output, "apply")) {
    if (ncol(fanout) == 1L)
      return(as.vector(fanout))
    return(fanout)
  }

  H <- if (!is.null(fanout)) fanout else .np_udenshat_local_chunk(
    bws = bws,
    tdat = tdat,
    edat = edat.full,
    y = y,
    output = output,
    n.train = n.train,
    train.is.eval = no.e, s = s
  )
  if (identical(output, "apply"))
    return(H)

  class(H) <- c("npudenshat", "matrix")
  if (s > 0L) attr(H, "s") <- s
  attr(H, "bws") <- bws
  attr(H, "tdat") <- tdat
  attr(H, "edat") <- edat.full
  attr(H, "trainiseval") <- no.e
  attr(H, "rows.omit.train") <- rows.omit.train
  attr(H, "call") <- match.call(expand.dots = FALSE)

  if (!is.null(y)) {
    Hy <- H %*% y
    if (ncol(Hy) == 1L)
      Hy <- as.vector(Hy)
    attr(H, "Hy") <- Hy
  }

  H
}
