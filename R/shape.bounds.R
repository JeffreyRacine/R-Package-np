# Keep each envelope's source so refinement can replay scalar bounds and
# validate resupplied functions, including multiple bands on the same order.
.np_shape_bound_records <- function(bounds, object, state) {
  if (is.null(bounds)) return(list())
  if (!is.list(bounds) || !length(bounds))
    stop("bounds must be a nonempty list of records with s and lower or upper", call. = FALSE)
  lapply(bounds, function(record) {
    fields <- names(record)
    if (!is.list(record) || anyDuplicated(fields) || !"s" %in% fields ||
        !all(fields %in% c("s", "lower", "upper")) ||
        (is.null(record[["lower"]]) && is.null(record[["upper"]])))
      stop("each bounds record needs s and at least one of lower and upper", call. = FALSE)
    order <- record[["s"]]
    if (!is.numeric(order) || length(order) != 1L || !is.null(dim(order)) ||
        !is.finite(order) || order < 0 || order > .Machine$integer.max || order != floor(order))
      stop("bound order s must be a single nonnegative integer", call. = FALSE)
    max.order <- switch(state$family,
      npreg = max(1L, object$bws[["degree", exact = TRUE]]),
      npregiv = if (object$p >= 2L) 2L else 1L, npregivderiv = 1L,
      npindex = 1L, npplreg = 1L, npscoef = 1L, npudens = 2L, npcdens = 2L, 0L)
    if (!is.null(state$ordinal)) max.order <- length(state$ordinal) - 1L
    if (order > max.order)
      stop(sprintf("s = %d is unavailable for this %s fit (highest supported order %d)",
                   as.integer(order), state$family, max.order), call. = FALSE)
    if (order == 1L && is.null(state$ordinal) && state$family == "npscoef") .np_shape_check_scoef_slope(object$bws)
    list(s = as.integer(order), lower = .np_shape_label_bound(record[["lower"]], state$ordinal),
         upper = .np_shape_label_bound(record[["upper"]], state$ordinal))
  })
}

.np_shape_realize <- function(record, parts) {
  list(s = record$s, lower = .np_shape_bounds(record$lower, parts, "lower"),
       upper = .np_shape_bounds(record$upper, parts, "upper"))
}

.np_shape_collect <- function(records, order, initial = list(lower = list(), upper = list())) {
  for (r in records) if (r$s == order) {
    initial$lower <- c(initial$lower, r$lower)
    initial$upper <- c(initial$upper, r$upper)
  }
  initial
}

.np_shape_extend_records <- function(old, supplied, new) {
  orders <- vapply(old, "[[", integer(1L), "s")
  incoming <- vapply(supplied, "[[", integer(1L), "s")
  out <- list()
  for (order in unique(c(orders, incoming))) {
    before <- old[orders == order]
    after <- supplied[incoming == order]
    for (i in seq_len(max(length(before), length(after)))) {
      spec <- if (i <= length(after)) after[[i]]
      if (i <= length(before)) {
        extended <- .np_shape_extend_bounds(list(bounds = before[[i]]), new, spec$lower, spec$upper)
        record <- list(s = order, lower = extended$lower, upper = extended$upper)
      } else record <- .np_shape_realize(spec, new)
      out[[length(out) + 1L]] <- record
    }
  }
  out
}

.np_shape_monotone_bounds <- function(env, shapes, scale) {
  for (shape in intersect(shapes, c("nondecreasing", "nonincreasing"))) {
    increasing <- shape == "nondecreasing"
    lo <- if (increasing) env$lower else -env$upper
    hi <- if (increasing) env$upper else -env$lower
    fixed <- env$lower == env$upper
    for (side in c("lo","hi")) {
      v <- if (side == "lo") lo else hi
      i <- is.finite(v) & !fixed
      slack <- scale$relative * .np_shape_units(scale, bound=v[i])
      if (side == "lo") lo[i] <- lo[i] - slack else hi[i] <- hi[i] + slack
    }
    allowance <- (seq_along(lo)-1L) * scale$relative * scale$level
    lo <- lo + allowance
    hi <- hi + allowance
    bad <- which(cummax(lo) > hi)
    if (length(bad)) {
      j <- bad[1L]
      i <- which.max(lo[seq_len(j)])
      stop(sprintf("infeasible %s level bounds at %.16g and %.16g",
                   shape, env$x[i], env$x[j]), call. = FALSE)
    }
  }
}

# Both operators use the scalar coordinate of the restricted function.
.np_shape_derivative_matrix <- function(object, state, x, order) {
  if (!is.null(state$ordinal)) {
    at <- .np_shape_stencil(x, order)
    return(.np_shape_difference_rows(.np_shape_matrix(object, state, at), at, x, order))
  }
  if (state$family == "npcdens") return(.np_shape_slice_rows(state, x, order))
  if (state$family == "npscoef") return(.np_shape_scoef_slope(object, state, x))
  if (state$family == "npplreg")
    return(.np_shape_matrix(object, state, x, pl.order = order))
  if (state$family == "npudens")
    return(npudenshat(object$bws, tdat = state$x, edat = .np_shape_frame(x, names(state$x)),
                      s = order, output = "matrix"))
  bw <- if (state$family == "npindex") .np_indexhat_rbw(object$bws, data.frame(index = state$sample)) else object$bws
  .np_shape_curve_rows(bw, state$sample, x, order)
}

.np_shape_derivative <- function(object, state, x, w, order, plotting = FALSE,
                                 training = FALSE, beta = NULL) {
  if (!is.null(state$ordinal))
    return(.np_shape_effect(x, function(at) .np_shape_component(object, state, at, w), state$ordinal, order))
  if (state$family == "npcdens") return(.np_shape_slice_values(state, x, w, order))
  if (isTRUE(state$version < 2L) && state$family %in% c("npreg", "npindex", "npplreg"))
    stop("this fit stores Taylor derivative bounds; reapply npshape() to the original fit", call. = FALSE)
  if (state$family == "npscoef")
    return(.np_shape_scoef_slope(object, state, x, y = state$y * unname(w)))
  if (!is.null(state$joint.map)) {
    y <- state$y * unname(w)
    xc <- scale(toMatrix(state$x), center = TRUE, scale = FALSE)
    partial <- y - mean(y) - drop(xc %*% (state$joint.map %*% y))
    e <- .np_shape_frame(x, names(state$z))
    return(drop(.np_pljoint_shape_derivative(object$bws$smoother, state, e, order, partial)))
  }
  if (state$family == "npplreg") {
    # Each conditional mean uses its own fitted bandwidth and response coding.
    # beta comes from the ordinary partially linear fit to this weighted Y.
    children <- object$bws$bw
    slope <- function(bw, y) {
      if (is.factor(y)) {
        codes <- .np_regression_response_levels(toFrame(y), bw$ydati)
        y <- bw$ydati$all.dlev[[1L]][as.integer(codes[, 1L])]
      }
      drop(.np_shape_curve_rows(bw, state$sample, x, order, response = as.double(y)))
    }
    value <- slope(children$yzbw, state$y * unname(w))
    for (j in seq_along(state$x))
      value <- value - beta[j] * slope(children[[j + 1L]], state$x[[j]])
    return(value)
  }
  if (state$family == "npudens")
    return(npudenshat(object$bws, tdat = state$x, edat = .np_shape_frame(x, names(state$x)),
                      y = unname(w), s = order, output = "apply"))
  bw <- if (state$family == "npindex") .np_indexhat_rbw(object$bws, data.frame(index = state$sample)) else object$bws
  drop(.np_shape_curve_rows(bw, state$sample, x, order, response = state$y * unname(w)))
}

.np_shape_agree <- function(a, b, x, order, what) {
  if (length(a) != length(x) || length(b) != length(x))
    stop("derivative evaluator returned the wrong number of values", call. = FALSE)
  bad <- which(!is.finite(a) | !is.finite(b) |
               abs(a - b) > 1e-8 * pmax(1, abs(a), abs(b)))
  if (length(bad))
    stop(sprintf("s = %d %s at %.16g (%.8g versus %.8g)",
                 order, what, x[bad[1L]], a[bad[1L]], b[bad[1L]]), call. = FALSE)
}

.np_shape_derivative_slacks <- function(value, env, order, scale) {
  d <- .np_shape_slacks(value, env, character(), scale=scale, order=order)
  if (nrow(d)) d$type <- paste0(d$type, "(s=", order, ")")
  d
}

# On an optimizer failure, look for a numerical Farkas certificate for the
# original rows: M' a = 0, b' a = 1, with nonnegative inequality multipliers.
# A failure to find and verify a witness is not evidence of inconsistency.
.np_shape_conflict <- function(M, b, neq, labels, simplex = FALSE) {
  # A pair of opposing bounds can determine a contradiction on the
  # normalization plane even when redundant rows obscure a full witness.
  ge <- seq_len(nrow(M)) > neq
  if (all(M[1L,] == 1) && b[1L] == ncol(M) && any(ge) && !simplex) {
    centered <- M[ge,,drop=FALSE] - rowMeans(M[ge,,drop=FALSE])
    norms <- sqrt(rowSums(centered^2))
    valid <- which(norms > 0)
    rows <- centered[valid,,drop=FALSE]/norms[valid]
    ends <- (b[ge] - rowSums(M[ge,,drop=FALSE]))[valid]/norms[valid]
    for (i in seq_along(valid)) {
      js <- which(ends + ends[i] > 256*.Machine$double.eps*pmax(1,abs(ends),abs(ends[i])))
      if (length(js)) {
        residual <- rows[js,,drop=FALSE] + rep(rows[i,],each=length(js))
        match <- which(rowSums(abs(residual)) <= 128*.Machine$double.eps*ncol(M))
        if (length(match)) return(paste(labels[ge][valid[c(i,js[match[1L]])]],collapse=", "))
      }
    }
  }
  nr <- nrow(M)
  budget <- getOption("np.shape.max.bytes", 1024^3)
  if (8 * (6 * as.double(nr)^2 + 4 * length(M)) > budget) return(NULL)
  scale <- pmax(1, abs(b), apply(abs(M), 1L, max))
  C <- cbind(M / scale, b / scale)
  target <- c(numeric(ncol(M)), 1)
  dec <- qr(C, tol = 1e-13)
  basis <- dec$pivot[seq_len(dec$rank)]
  nonnegative <- seq_len(nr) > neq
  ans <- tryCatch(quadprog::solve.QP(diag(nr), numeric(nr),
    cbind(C[, basis, drop = FALSE], diag(nr)[, nonnegative, drop = FALSE]),
    c(target[basis], numeric(sum(nonnegative))), meq = length(basis),
    factorized = TRUE), error = function(e) NULL)
  if (is.null(ans)) return(NULL)
  a <- ans$solution
  tol <- 64 * .Machine$double.eps
  if (any(a[nonnegative] < -tol * max(1, abs(a)))) return(NULL)
  a[nonnegative] <- pmax(0, a[nonnegative])
  residual <- drop(crossprod(C, a)) - target
  denom <- pmax(1, drop(crossprod(abs(C), abs(a))))
  if (any(!is.finite(residual)) || any(abs(residual) > tol * denom) ||
      abs(tail(residual, 1L)) > 1e-8) return(NULL)
  if (simplex) {
    # For a density, bound the residual over every weight vector in the simplex.
    n <- ncol(M)
    prod <- drop(crossprod(C, a))
    margin <- prod[n + 1L] - n * max(prod[seq_len(n)])
    scale <- denom[n + 1L] + n * max(denom[seq_len(n)])
    if (margin <= 16 * .Machine$double.eps * nr * scale) return(NULL)
  }
  used <- which(abs(a) > tol * max(abs(a)))
  if (!length(used)) return(NULL)
  paste(head(unique(labels[used]), 8L), collapse = ", ")
}

.np_shape_check_scoef_slope <- function(b) {
  if (!(identical(b$type, "fixed") && identical(b$ckertype, "gaussian") &&
        b$ckerorder == 2L && identical(b$ckerbound, "none")))
    stop("coefficient slopes require a fixed, unbounded, second-order Gaussian kernel",
         call. = FALSE)
}
