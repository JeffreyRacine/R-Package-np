# Values and first derivatives of a differentiable convex function obey
# d[i] <= secant[i] <= d[i+1]. Treating these necessary inequalities as
# closed constraints also covers limiting subgradients at a corner.
.np_shape_support_rows <- function(x, level, slope, bounds, shapes) {
  j <- match(bounds$x, x)
  lo <- which(is.finite(bounds$lower))
  hi <- which(is.finite(bounds$upper))
  A <- rbind(slope[j[lo], , drop = FALSE], -slope[j[hi], , drop = FALSE])
  rhs <- c(bounds$lower[lo], -as.double(bounds$upper[hi]))
  n <- length(x)
  for (shape in shapes) {
    monotone <- shape %in% c("nondecreasing", "nonincreasing")
    if (n == 1L && !monotone) next
    rows <- if (monotone) slope
    if (n > 1L) {
      secant <- diff(level) / diff(x)
      rows <- if (monotone) rbind(rows, secant) else
        rbind(secant - slope[-n, , drop = FALSE], slope[-1L, , drop = FALSE] - secant)
    }
    if (shape %in% c("concave", "nonincreasing")) rows <- -rows
    A <- rbind(A, rows)
  }
  list(A = A, rhs = c(rhs, numeric(nrow(A) - length(rhs))))
}

.np_shape_cross_request <- function(s, gradient, multiplier = 1) {
  level <- s$nodes
  level <- level[is.finite(level$lower) | is.finite(level$upper), , drop = FALSE]
  slope <- s$derivatives[["1"]]
  if (length(s$constraint) && (length(slope) || (gradient && nrow(level))))
    list(level = level, slope = slope, shapes = s$constraint, gradient = gradient, multiplier = multiplier)
}

.np_shape_cross_limits <- function(tab, at, cross) {
  joint <- !identical(unique(tab$band), "pointwise")
  finite <- tab$status == "available" & is.finite(tab$lower) & is.finite(tab$upper)
  if (identical(unique(tab$band), "simultaneous") && !all(finite)) {
    tab$status[] <- "unavailable"
    tab$lower[] <- tab$upper[] <- NA_real_
    return(tab)
  }
  if (!any(finite)) return(tab)
  level <- cross$level
  x <- sort(unique(c(at[tab$row_id[finite]], level$x, cross$slope$x)))
  m <- length(x)
  if (8 * as.double(m) * (48 * m + 12 * nrow(tab)) > .np_shape_byte_limit())
    stop("level and derivative confidence geometry exceeds np.shape.max.bytes", call. = FALSE)
  I <- diag(m)
  zero <- matrix(0, m, m)
  L <- cbind(I, zero)
  D <- cbind(zero, I)
  g <- .np_shape_support_rows(x, L, D, cross$slope, cross$shapes)
  j <- match(level$x, x)
  lo <- which(is.finite(level$lower))
  hi <- which(is.finite(level$upper))
  A <- rbind(g$A, L[j[lo], , drop = FALSE], -L[j[hi], , drop = FALSE])
  rhs <- c(g$rhs, level$lower[lo], -level$upper[hi])
  target <- if (cross$gradient) cross$multiplier * D else L
  groups <- if (joint) list(which(finite)) else as.list(which(finite))
  for (rows in groups) {
    H <- target[match(at[tab$row_id[rows]], x), , drop = FALSE]
    result <- .np_shape_component_extrema(rbind(A, H, -H), c(rhs, tab$lower[rows], -tab$upper[rows]), H)
    if (result$status == "empty") {
      tab$status[rows] <- "empty"
      tab$lower[rows] <- tab$upper[rows] <- NA_real_
    } else {
      tab$lower[rows] <- pmax(tab$lower[rows], result$lower)
      tab$upper[rows] <- pmin(tab$upper[rows], result$upper)
      if (any(tab$lower[rows] > tab$upper[rows]))
        stop("level and derivative confidence limits cross after certification", call. = FALSE)
    }
  }
  tab
}
