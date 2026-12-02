# On a conditional slice the affine rows act on alpha * p. A pinned donor
# contributes exactly zero. Factor the remaining affine problem in response
# kernel coordinates before restoring alpha and the original distance.
.np_shape_slice_face <- function(M, target, B, mass, design, face, order.mass) {
  n <- length(mass)
  k <- nrow(design)
  affine <- face[face <= k]
  pinned <- face[face > k] - k
  free <- order.mass[!order.mass %in% pinned]
  r <- length(affine)
  if (length(free) < r) return(NULL)
  U <- design[affine, free, drop = FALSE]
  rank <- qr(U, tol = 1e-12)
  if (rank$rank < r) return(NULL)
  basis <- rank$pivot[seq_len(r)]
  # Powers of two scale the basis columns exactly in binary arithmetic.
  # Refine the preconditioned rows against the original constraint matrix.
  # A tiny coefficient can matter when a permitted multiplier is large.
  units <- 2^floor(log2(mass[free[basis]]))
  original <- M[affine, free, drop = FALSE]
  cardinal <- sweep(original[, basis, drop = FALSE], 2L, units, "/")
  inputs <- cbind(target[affine], original)
  transform <- solve(cardinal, inputs, tol = 0)
  residual <- inputs
  columns <- t(transform)
  for (j in seq_len(r))
    residual[j, ] <- .np_shape_compensated(columns, cardinal[j, ], -inputs[j, ])
  transform <- transform - solve(cardinal, residual, tol = 0)
  A <- transform[, -1L, drop = FALSE]
  A[, basis] <- diag(units, nrow = r)
  rhs <- transform[, 1L]
  center <- rep(1, length(free))
  G <- A
  if (!is.null(B)) {
    bf <- B[, free, drop = FALSE]
    metric <- qr(rbind(bf, diag(.Machine$double.eps^0.25, length(free))), LAPACK = TRUE)
    R <- qr.R(metric)
    if (length(pinned))
      center <- center + drop(qr.coef(metric, c(rowSums(B[, pinned, drop = FALSE]), numeric(length(free)))))
    G <- t(forwardsolve(t(R), t(A[, metric$pivot, drop = FALSE])))
  }
  size <- sqrt(rowSums(G^2))
  if (any(!is.finite(size)) || any(size == 0)) return(NULL)
  decomp <- qr(t(G / size), LAPACK = TRUE)
  triangle <- qr.R(decomp)
  pivot <- decomp$pivot
  Q <- qr.Q(decomp)
  w <- numeric(n)
  if (is.null(B)) {
    part <- forwardsolve(t(triangle), (rhs / size)[pivot])
    normal <- drop(crossprod(Q, center))
    z <- part - normal
    w[free] <- drop(Q %*% part) + (center - drop(Q %*% normal))
  } else {
    z <- forwardsolve(t(triangle), ((rhs - drop(A %*% center)) / size)[pivot])
    w[free] <- center
    index <- free[metric$pivot]
    w[index] <- w[index] + backsolve(R, drop(Q %*% z))
  }
  # Correct the primal affine equations in original units. This also avoids
  # losing the level of a weak donor when converting back to its multiplier.
  residual <- .np_shape_compensated(M[affine, free, drop = FALSE], w[free], -target[affine])
  index <- free[basis]
  w[index] <- w[index] - drop(solve(cardinal, residual, tol = 0)) / units
  y <- numeric(r)
  y[pivot] <- backsolve(triangle, z) / size[pivot]
  dual <- numeric(nrow(M))
  dual[affine] <- drop(solve(t(cardinal), y, tol = 0))
  if (length(pinned)) {
    grad <- w[pinned] - 1
    if (!is.null(B)) grad <- sqrt(.Machine$double.eps) * grad +
      drop(crossprod(B[, pinned, drop = FALSE], B %*% (w - 1)))
    dual[k + pinned] <- .np_shape_compensated(-t(M[affine, pinned, drop = FALSE]), dual[affine], grad)
  }
  list(weights = w, dual = dual)
}

# When the entering row is already spanned, its dual multiplier can grow
# until another inequality leaves. Check the relation in the original rows.
.np_shape_slice_dependency <- function(M, design, mass, face) {
  k <- nrow(design)
  old <- head(face, -1L)
  enter <- tail(face, 1L)
  if (!length(old)) return(NULL)
  rows <- M[face, , drop = FALSE]
  affine <- face <= k
  rows[affine, ] <- design[face[affine], , drop = FALSE]
  norm <- sqrt(rowSums(rows^2))
  if (any(norm == 0)) return(NULL)
  rows <- rows / norm
  scale <- 1 / norm
  scale[!affine] <- scale[!affine] * mass[face[!affine] - k]
  last <- length(face)
  decomp <- qr(t(rows[-last, , drop = FALSE]), tol = 1e-12)
  if (decomp$rank != length(old)) return(NULL)
  direction <- drop(qr.coef(decomp, rows[last, ])) * scale[-last] / scale[last]
  if (any(!is.finite(direction))) return(NULL)
  A <- t(M[old, , drop = FALSE])
  residual <- .np_shape_compensated(A, direction, -M[enter, ])
  arithmetic <- 64 * .Machine$double.eps * (abs(M[enter, ]) + drop(abs(A) %*% abs(direction)))
  if (any(abs(residual) > arithmetic)) return(NULL)
  direction
}

.np_shape_slice_linear <- function(M, target, neq, B, margin, mass, face, dual, pending, budget) {
  n <- length(mass)
  k <- nrow(M) - n
  design <- sweep(M[seq_len(k), , drop = FALSE], 2L, mass, "/")
  order.mass <- order(mass, decreasing = TRUE)
  equal <- seq_len(neq)
  rhs <- target + margin
  constraints <- M[seq_len(k), , drop = FALSE]
  absolute <- abs(constraints)
  for (step in seq_len(budget)) {
    result <- .np_shape_slice_face(M, rhs, B, mass, design, face, order.mass)
    if (is.null(result)) {
      direction <- .np_shape_slice_dependency(M, design, mass, face)
      old <- head(face, -1L)
      enter <- tail(face, 1L)
      removable <- which(old > neq & direction > 0)
      if (enter <= neq || !length(removable)) return(NULL)
      ratio <- dual[old[removable]] / direction[removable]
      j <- removable[which.min(ratio)]
      step.size <- dual[old[j]] / direction[j]
      dual[old] <- dual[old] - step.size * direction
      dual[enter] <- dual[enter] + step.size
      dual[old[j]] <- 0
      face <- face[face != old[j]]
      next
    }
    trial <- result$dual
    limited <- face[face > neq & trial[face] < 0]
    if (length(limited)) {
      ratio <- dual[limited] / (dual[limited] - trial[limited])
      j <- which.min(ratio)
      dual[face] <- dual[face] + ratio[j] * (trial[face] - dual[face])
      dual[limited[j]] <- 0
      face <- face[face != limited[j]]
      next
    }
    dual <- trial
    w <- result$weights
    residual <- c(drop(constraints %*% w), w) - rhs
    residual[c(equal, face)] <- Inf
    arithmetic <- 16 * .Machine$double.eps * (abs(rhs) + c(drop(absolute %*% abs(w)), abs(w)))
    enter <- which.min(residual + arithmetic)
    if (!length(enter) || residual[enter] + arithmetic[enter] >= -8 * .Machine$double.eps) {
      if (any(w < -1e-8)) return(NULL)
      w <- pmax(w, 0)
      w <- w / sum(w * mass)
      used <- which(dual != 0)
      if (!is.null(B)) {
        metric <- qr(rbind(B, diag(.Machine$double.eps^0.25, n)), LAPACK = TRUE)
        R <- qr.R(metric)
      }
      solution <- .np_shape_linear_certificate(w, M, target, neq, B, used, dual[used], metric, R)
      return(solution)
    }
    face <- c(face, enter)
    .np_progress_activity_step(pending, detail = sprintf("resolving %d active restrictions", length(face)))
  }
  NULL
}
