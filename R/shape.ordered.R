# The solver uses ranks for ordering. Kernel evaluations always receive the
# original ordered factor, including the levels retained by the fitted model.
.np_shape_ordinal <- function(x) {
  if (!is.ordered(x)) return(NULL)
  levels(x)
}

.np_shape_ranks <- function(x, ordinal) {
  if (is.null(ordinal)) return(.np_shape_coordinates(x))
  if (!(is.factor(x) || is.character(x)) || !is.null(dim(x)) || !length(x))
    stop("supply fitted ordered level labels for the shape grid", call. = FALSE)
  ranks <- match(as.character(x), ordinal)
  if (anyNA(ranks)) stop("unknown fitted ordered level in shape coordinates", call. = FALSE)
  as.double(ranks)
}

.np_shape_labels <- function(x, ordinal) {
  if (is.null(ordinal)) return(x)
  if (is.factor(x) || is.character(x)) x <- .np_shape_ranks(x, ordinal)
  .np_factor_with_levels(ordinal[x], levels = ordinal, ordered = TRUE)
}

# Public bound functions receive the same labels as grid and prediction.
.np_shape_label_bound <- function(bound, ordinal) {
  if (is.null(ordinal)) return(bound)
  if (is.list(bound)) return(lapply(bound, .np_shape_label_bound, ordinal = ordinal))
  if (is.function(bound)) {
    force(bound)
    force(ordinal)
    return(function(x) bound(.np_shape_labels(x, ordinal)))
  }
  bound
}

# Merge overlapping predecessor runs before evaluating a kernel or a hat.
# Every requested difference has its complete stencil in these sorted rows.
.np_shape_stencil <- function(x, order) {
  x <- sort(unique(x[x > order]))
  if (!length(x)) return(numeric())
  first <- pmax(x - order, c(1, head(x, -1L) + 1))
  sequence(x - first + 1L, from = first)
}

.np_shape_difference_rows <- function(level, at, x, order) {
  i <- match(x, at) - order
  d <- diff(as.matrix(level), differences = order)[i, , drop = FALSE]
  if (any(!is.finite(d))) stop("nonfinite ordered difference", call. = FALSE)
  d
}

.np_shape_effect <- function(x, values, ordinal, order = 1L) {
  if (is.factor(x) || is.character(x)) x <- .np_shape_ranks(x, ordinal)
  result <- rep(NA_real_, length(x))
  take <- which(x > order)
  if (length(take)) {
    at <- .np_shape_stencil(x, order)
    result[take] <- .np_shape_difference_rows(values(at), at, x[take], order)
  }
  result
}

# Nonnegative masses are log-concave when their positive support is contiguous
# and each interior mass dominates the geometric mean of its neighbours.
.np_shape_mass_diagnostics <- function(p) {
  i <- seq_len(length(p) - 2L) + 1L
  middle <- p[i]
  required <- sqrt(p[i - 1L]) * sqrt(p[i + 1L])
  gap <- middle == 0 & cummax(p)[i] > 0 & rev(cummax(rev(p)))[i] > 0
  units <- pmax(middle, required)
  data.frame(type = "log-concave", x = i,
             slack = ifelse(gap, -1, middle - required),
             tolerance = .np_shape_relative * units,
             roundoff = 128 * .Machine$double.eps * units)
}

# Let t = left/(left + right). On [a,b] the chord of sqrt(t(1-t))
# gives a necessary linear inequality after multiplying by left + right.
# This includes zero neighbours without division or artificial positive mass.
.np_shape_mass_rows <- function(A, region) {
  i <- which(region[, 1L] > 0 | region[, 2L] < 1)
  a <- region[i, 1L]
  b <- region[i, 2L]
  left <- A[i, , drop = FALSE]
  right <- A[i + 2L, , drop = FALSE]
  total <- left + right
  fa <- sqrt(a * (1 - a))
  fb <- sqrt(b * (1 - b))
  lo <- left - a * total
  hi <- b * total - left
  rbind(lo, hi, A[i + 1L, , drop = FALSE] - (fb * lo + fa * hi) / (b - a))
}

.np_shape_mass_split <- function(p, region) {
  d <- .np_shape_mass_diagnostics(p)
  bad <- which(d$slack < -d$roundoff)
  if (!length(bad)) return(NULL)
  i <- bad[which.min(d$slack[bad])]
  if (p[i + 1L] == 0 && (p[i] == 0 || p[i + 2L] == 0))
    stop("could not certify a contiguous positive mass support", call. = FALSE)
  list(i = i, cut = rep(mean(region[i, ]), 2L))
}

# A structurally empty level separates mutually exclusive support intervals.
# The fitted mass rows of different intervals have disjoint donor columns.
# Fix excluded multipliers at zero, including their constant distance cost.
.np_shape_mass_blocks <- function(A, occupied, M, target, neq, labels, B, mass, limit) {
  n <- ncol(A)
  if (is.null(mass)) mass <- rep(1/n, n)
  blocks <- split(occupied, cumsum(c(TRUE, diff(occupied) > 1L)))
  best <- NULL
  lower <- Inf
  visited <- 0L
  for (block in blocks) {
    keep <- colSums(A[block, , drop = FALSE]) > 0
    if (any(A[-block, keep, drop = FALSE] != 0))
      stop("ordered mass support cannot be separated by donor", call. = FALSE)
    rows <- c(seq_len(nrow(M) - n), nrow(M) - n + which(keep))
    metric <- if (!is.null(B)) B[, keep, drop = FALSE]
    if (visited >= limit) stop("log-concavity search limit reached", call. = FALSE)
    g <- list(probability = A[, keep, drop = FALSE])
    fit <- tryCatch(.np_shape_log_solve(g, M[rows, keep, drop = FALSE], target[rows],
      neq, labels[rows], metric, mass[keep], limit - visited),
      np_shape_empty_region = identity)
    if (inherits(fit, "np_shape_empty_region")) {
      visited <- visited + attr(fit, "regions")
      next
    }
    visited <- visited + fit$certificate$regions
    offset <- .np_shape_loss(as.numeric(keep), B)
    lower <- min(lower, fit$certificate$lower + offset)
    if (is.null(best) || fit$certificate$upper + offset < best$certificate$upper) {
      best <- fit
      best$weights <- numeric(n)
      best$weights[keep] <- fit$weights
      best$certificate$upper <- fit$certificate$upper + offset
    }
  }
  if (is.null(best)) stop("no feasible contiguous ordered mass support", call. = FALSE)
  best$certificate$regions <- visited
  best$certificate$lower <- lower
  best$certificate$tolerance <- 1e-12 + 1e-8 * best$certificate$upper
  if (best$certificate$upper - lower > best$certificate$tolerance)
    stop("could not certify the best ordered support interval", call. = FALSE)
  best
}
