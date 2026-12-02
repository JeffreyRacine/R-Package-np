# Project delta=w-1 in whitened displacement coordinates. The active-set QP
# may use an interior margin for public replay. Always compute the dual bound
# with the original relaxed right-hand sides, including omitted coordinates.
.np_shape_linear_projection <- function(M, target, neq, B, density, margin = numeric(nrow(M)), coordinates = NULL, mass = NULL) {
  n <- ncol(M)
  rhs <- target - rowSums(M)
  G <- M
  if (!is.null(B)) {
    metric <- qr(rbind(B, diag(.Machine$double.eps^0.25,n)), LAPACK=TRUE)
    R <- qr.R(metric)
    G <- t(forwardsolve(t(R), t(M[,metric$pivot,drop=FALSE])))
  }
  norm <- sqrt(rowSums(G^2))
  equal <- seq_len(neq)
  equal <- equal[norm[equal] > 0]
  ineq <- which(seq_len(nrow(M)) > neq & norm > 0)
  if (length(equal)) {
    decomp <- qr(t(G[equal,,drop=FALSE]/norm[equal]), tol=1e-12)
    equal <- equal[decomp$pivot[seq_len(decomp$rank)]]
  }
  keep <- c(equal,ineq)
  rows <- G[keep,,drop=FALSE] / norm[keep]
  b <- (rhs[keep] + margin[keep]) / norm[keep]
  face <- seq_along(equal)
  lambda <- numeric(length(keep))
  pending <- .np_progress_activity_begin(NULL,"Shape constraints","projecting observation weights")
  completed <- FALSE
  on.exit(.np_progress_activity_end(pending, completed), add = TRUE)
  # Dual active-set projection. Solve the rectangular active face by QR so
  # near-parallel normals do not lose another factor of condition number.
  for (step in seq_len(30L*length(keep))) {
    normal.qr <- qr(t(rows[face,,drop=FALSE]),LAPACK=TRUE)
    triangle <- qr.R(normal.qr)
    diagonal <- abs(diag(triangle))
    # The dual face uses two triangular solves. At a sqrt(eps) pivot
    # its squared scale reaches machine precision. Carry the same face,
    # multipliers and remaining iteration budget into donor coordinates.
    if (!is.null(mass) && any(diagonal <= sqrt(.Machine$double.eps))) {
      dual <- numeric(nrow(M))
      dual[keep] <- lambda / norm[keep]
      solution <- .np_shape_slice_linear(M, target, neq, B, margin, mass,
        keep[face], dual, pending, 30L*length(keep) - step + 1L)
      completed <- !is.null(solution)
      return(solution)
    }
    if (length(face) > n || any(diagonal <= .Machine$double.eps)) {
      # The entering normal is already spanned. Transfer its multiplier
      # until an old inequality leaves, preserving the dual stationarity.
      entering <- tail(face,1L)
      old <- head(face,-1L)
      if (!length(old) || entering <= length(equal)) return(NULL)
      dec <- qr(t(rows[old,,drop=FALSE]),LAPACK=TRUE)
      direction <- drop(qr.coef(dec,rows[entering,]))
      removable <- which(old > length(equal) & direction > 0)
      if (!length(removable)) return(NULL)
      ratios <- lambda[old[removable]]/direction[removable]
      j <- removable[which.min(ratios)]
      step.size <- min(ratios)
      lambda[old] <- lambda[old]-step.size*direction
      lambda[entering] <- lambda[entering]+step.size
      lambda[old[j]] <- 0
      face <- setdiff(face,old[j])
      next
    }
    ordered <- face[normal.qr$pivot]
    coef <- forwardsolve(t(triangle),b[ordered])
    proposed <- backsolve(triangle,coef)
    limited <- which(ordered > length(equal) & proposed <= 0)
    if (length(limited)) {
      old <- lambda[ordered]
      ratios <- old[limited] / (old[limited]-proposed[limited])
      ratios[is.nan(ratios)] <- 0
      leaving <- limited[which.min(ratios)]
      lambda[ordered] <- pmax(0,old + min(ratios)*(proposed-old))
      lambda[ordered[leaving]] <- 0
      face <- setdiff(face,ordered[leaving])
      next
    }
    lambda[ordered] <- proposed
    z <- drop(qr.Q(normal.qr) %*% coef)
    gap <- drop(rows %*% z) - b
    gap[face] <- Inf
    # Use the physical residual to select an entering row. This avoids
    # prioritizing near-zero curvature rows solely because of their scale.
    residual <- gap*norm[keep]
    arithmetic <- 16*.Machine$double.eps*(abs(b*norm[keep])+drop(abs(G[keep,,drop=FALSE]) %*% abs(z)))
    enter <- which.min(residual+arithmetic)
    if (!length(enter) || residual[enter]+arithmetic[enter] >= -8*.Machine$double.eps) break
    face <- c(face,enter)
    if (step == 30L*length(keep)) return(NULL)
    .np_progress_activity_step(pending,detail=sprintf("resolving %d active restrictions",length(face)))
  }
  if (step == 30L*length(keep)) return(NULL)
  delta <- z
  if (!is.null(B)) delta[metric$pivot] <- backsolve(R,z)
  if (!is.null(coordinates)) {
    # In the selected face solve for the weighted, standardized response
    # itself. Its shape rows do not depend on the response units.
    ix <- coordinates$order
    initial <- coordinates$origin[ix]
    # First factor the restriction rows alone, in the same coordinate
    # order for every row permutation and unit conversion. Impose weight
    # normalization inside their null space.
    fixed <- sort(setdiff(keep[face],1L))
    r <- length(fixed)
    if (r) {
      raw <- coordinates$M[fixed,ix,drop=FALSE]
      size <- sqrt(rowSums(raw^2))
      factor <- qr(t(raw/size),LAPACK=TRUE)
      q <- qr.Q(factor,complete=TRUE)
      target.face <- (target[fixed]+margin[fixed])*coordinates$factor[fixed]/size
      u <- forwardsolve(t(qr.R(factor)),target.face[factor$pivot])
      v <- drop(q[,seq_len(r),drop=FALSE] %*% u)
      null <- q[,seq.int(r+1L,n),drop=FALSE]
    } else {
      v <- numeric(n)
      null <- diag(n)
    }
    normalization <- drop(crossprod(null,1/initial))
    offset <- n - sum(v/initial)
    nf <- qr(matrix(normalization,ncol=1L),LAPACK=TRUE)
    normal.basis <- qr.Q(nf,complete=TRUE)
    v <- v + drop(null %*% (normal.basis[,1L]*(offset/qr.R(nf)[1L,1L])))
    if (r+1L < n) {
      null <- null %*% normal.basis[,-1L,drop=FALSE]
      penalty <- .Machine$double.eps^0.25/initial
      C <- coordinates$C[,ix,drop=FALSE]
      tangent <- qr(rbind(C %*% null, penalty*null),LAPACK=TRUE)
      v <- v - drop(null %*% qr.coef(tangent,c(C %*% (v-initial),penalty*(v-initial))))
    }
    delta[ix] <- v/initial-1
  }
  w <- 1 + delta
  if (density && !is.null(B)) {
    # Eliminate exactly binding mixture weights and recover the remaining
    # coefficients from the active shape/equality rows in their native units.
    fixed <- keep[face]
    zidx <- nrow(M)-n+seq_len(n)
    zero <- which(zidx %in% fixed)
    free <- setdiff(seq_len(n),zero)
    fixed <- setdiff(fixed,zidx)
    E <- M[fixed,free,drop=FALSE]
    size <- sqrt(rowSums(E^2))
    nonzero <- which(size>0)
    decomp <- qr(t(E[nonzero,,drop=FALSE]/size[nonzero]),tol=1e-13)
    chosen <- nonzero[decomp$pivot[seq_len(decomp$rank)]]
    eq <- qr(t(E[chosen,,drop=FALSE]/size[chosen]),LAPACK=TRUE)
    basis <- qr.Q(eq,complete=TRUE)
    r <- length(chosen)
    f <- fixed[chosen]
    rhs.face <- ((target[f]+margin[f])/size[chosen])[eq$pivot]
    v <- drop(basis[,seq_len(r),drop=FALSE] %*% forwardsolve(t(qr.R(eq)),rhs.face))
    if (r < length(free)) {
      tangent <- basis[,seq.int(r+1L,length(free)),drop=FALSE]
      root <- .Machine$double.eps^0.25
      op <- B[,free,drop=FALSE]
      dec <- qr(rbind(op %*% tangent,root*tangent),LAPACK=TRUE)
      v <- v - drop(tangent %*% qr.coef(dec,c(op %*% v-rowSums(B),root*(v-1))))
    }
    w[zero] <- 0
    w[free] <- v
  }
  if (density) {
    if (any(w < -1e-8)) return(NULL)
    w <- pmax(w,0)
    w <- if (is.null(mass)) n*w/sum(w) else w/sum(w*mass)
  }
  used <- which(lambda != 0)
  ix <- keep[used]
  solution <- .np_shape_linear_certificate(w, M, target, neq, B, ix, lambda[used]/norm[ix], metric, R)
  completed <- !is.null(solution)
  solution
}

# Evaluate the dual lower bound in the original matrix and metric.
# Compensated products protect the certificate for nearly parallel rows.
.np_shape_linear_certificate <- function(w, M, target, neq, B, ix, alpha, metric, R) {
  n <- length(w)
  A <- M[ix,,drop=FALSE]
  d <- w-1
  mu <- if (is.null(B)) 1 else sqrt(.Machine$double.eps)
  gradient <- mu*d
  if (!is.null(B)) gradient <- gradient + drop(crossprod(B,B %*% d))
  station <- .np_shape_compensated(-t(A),alpha,gradient)
  residual <- .np_shape_compensated(A,w,-target[ix])
  # For the compensated inner products track their rounded result and the
  # second-order accumulation term in the original matrix units.
  eps <- .Machine$double.eps
  arithmetic <- 8*eps*abs(residual) +
    (4*n*eps)^2*(abs(target[ix])+drop(abs(A) %*% abs(w)))
  loss <- .np_shape_loss(w,B)
  complement <- sum(alpha*residual)
  cap <- abs(alpha)*arithmetic
  penalty <- sum(station^2)/(2*mu)
  if (!is.null(B)) {
    # A trial solution to H u = station tightens the bound. Only the
    # remaining residual needs the conservative global curvature floor.
    t <- numeric(n)
    t[metric$pivot] <- backsolve(R,forwardsolve(t(R),station[metric$pivot]))
    Bt <- drop(B %*% t)
    remainder <- station-mu*t-drop(crossprod(B,Bt))
    improved <- sum(station*t) - (sum(Bt^2)+mu*sum(t^2))/2 + sum(remainder^2)/(2*mu)
    penalty <- min(penalty,max(0,improved))
  }
  rounding <- sum(cap) + 16*eps*(1+loss+sum(abs(alpha*residual))+penalty)
  upper <- loss
  lower <- max(0,upper-complement-penalty-rounding)
  tol <- 1e-7*max(1,upper)
  gap <- drop(M %*% w)-target
  arithmetic <- 64*eps*pmax(1,abs(target),drop(abs(M) %*% abs(w)))
  if (any(gap < -arithmetic) || any(abs(gap[seq_len(neq)]) > arithmetic[seq_len(neq)])) return(NULL)
  if (any(!is.finite(c(w,upper,lower))) || abs(upper-lower)>tol) return(NULL)
  list(weights=w,upper=upper,lower=min(lower,upper),tolerance=tol)
}

.np_shape_compensated <- function(A, x, offset, low=numeric(length(x))) {
  total <- offset
  error <- numeric(length(total))
  splitter <- 134217729
  for (j in seq_along(x)) {
    col <- A[,j]
    y <- x[j]
    split <- splitter*col
    ah <- split-(split-col)
    split <- splitter*y
    bh <- split-(split-y)
    al <- col-ah
    bl <- y-bh
    product <- col*y
    product.error <- ((ah*bh-product)+ah*bl+al*bh)+al*bl
    updated <- total+product
    shift <- updated-total
    error <- error + ((total-(updated-shift))+(product-shift)) + product.error + col*low[j]
    total <- updated
  }
  total+error
}
