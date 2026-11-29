# On sum(w)=n, M_i w >= b_i is the homogeneous constraint
# (M_i-b_i/n) w >= 0. Centering the rows of B also preserves its fit loss.
# In the resulting whitened coordinates, the minimum-distance solution is
# the projection of the unit-weight direction onto this cone, rescaled to
# sum to n. The same construction handles equalities and both metrics.
.np_shape_linear_projection <- function(M, target, neq, B, density, precision) {
  n <- ncol(M)
  ge <- M[-1L,,drop=FALSE] - target[-1L]/n
  direction <- rep(1,n)
  if (!is.null(B)) {
    metric <- qr(rbind(B-rowMeans(B),diag(.Machine$double.eps^0.25,n)), LAPACK=TRUE)
    R <- qr.R(metric)
    ge <- t(forwardsolve(t(R), t(ge[,metric$pivot,drop=FALSE])))
    direction <- drop(R %*% direction[metric$pivot])
  }
  if (neq > 1L) {
    eq <- seq_len(neq-1L)
    equal <- qr(t(ge[eq,,drop=FALSE]), tol=1e-13)
    rank <- equal$rank
    if (rank >= n) return(NULL)
    if (rank) {
      ge <- t(qr.qty(equal,t(ge[-eq,,drop=FALSE]))[-seq_len(rank),,drop=FALSE])
      desired <- qr.qty(equal,direction)[-seq_len(rank)]
    } else {
      ge <- ge[-eq,,drop=FALSE]
      desired <- direction
    }
  } else {
    rank <- 0L
    desired <- direction
  }
  norms <- sqrt(rowSums(ge^2))
  keep <- norms>0
  ge <- ge[keep,,drop=FALSE]/norms[keep]
  norms <- norms[keep]
  size <- sum(direction^2)
  residual <- desired
  multiplier <- numeric(nrow(ge))
  active <- integer()
  excluded <- logical(nrow(ge))
  pending <- .np_progress_activity_begin(NULL,"Shape constraints","projecting observation weights")
  on.exit(.np_progress_activity_end(pending),add=TRUE)
  limit <- 4L*(n+nrow(ge))
  for (iteration in seq_len(limit+1L)) {
    if (iteration==limit) {
      # A degenerate NNLS face can cycle. Factor the same homogeneous
      # Euclidean projection directly, then apply the usual primal/dual test.
      qp <- tryCatch(quadprog::solve.QP(diag(length(desired)),desired,t(ge),
        numeric(nrow(ge)),factorized=TRUE),error=function(e) NULL)
      if (is.null(qp)) return(NULL)
      multiplier <- qp$Lagrangian
      active <- which(multiplier>0)
      residual <- qp$solution
      excluded[] <- FALSE
    }
    # Moreau's decomposition gives <direction,p> = ||p||^2 for the
    # projection p. Test slack after conversion to original physical units.
    fraction <- sum(residual^2)/size
    if (!is.finite(fraction) || fraction <= 0) return(NULL)
    gap <- drop(ge %*% residual)*norms
    if (all(gap >= -precision*fraction)) {
      # Any nonnegative polar multipliers give an objective lower bound by
      # Cauchy-Schwarz. Verify with a separate reconstruction of the dual
      # vector, including both numerical cleanup and the original fit loss.
      dual <- desired
      if (length(active))
        dual <- dual + drop(crossprod(ge[active,,drop=FALSE],multiplier[active]))
      refined <- FALSE
      add.cut <- FALSE
      repeat {
        z <- if (rank) drop(qr.qy(equal,c(numeric(rank),residual))) else residual
        if (!is.null(B)) z[metric$pivot] <- backsolve(R,z)
        # Recover the normalization from the reconstructed coordinates.
        # This avoids magnifying a whitening/backsolve error when the
        # fit-distance metric has a nearly flat direction.
        weight.sum <- sum(z)
        if (!is.finite(weight.sum) || weight.sum <= 0) return(NULL)
        w <- n*z/weight.sum
        if (density) {
          if (any(w < -1e-8)) return(NULL)
          w <- pmax(w,0)
          w <- n*w/sum(w)
        }
        lower <- max(0,(size/sum(dual^2)-1)*size/2)
        value <- .np_shape_loss(w,B)
        tolerance <- 1e-7*max(1,value)
        if (is.finite(lower) && is.finite(value) && abs(value-lower)<=tolerance)
          break
        if (refined || !length(active)) return(NULL)
        correction <- .np_shape_refine_face(ge[active,,drop=FALSE],multiplier[active],desired,residual)
        if (is.null(correction)) return(NULL)
        refined <- TRUE
        dual <- correction$dual
        residual <- correction$primal
        fraction <- sum(residual^2)/size
        if (any(drop(ge%*%residual)*norms < -precision*fraction)) {
          multiplier[active] <- correction$multiplier
          excluded[] <- FALSE
          add.cut <- TRUE
          break
        }
      }
      if (add.cut) next
      return(list(weights=w, lower=lower, upper=value, tolerance=tolerance))
    }
    eligible <- !excluded & !seq_along(multiplier) %in% active & gap < -precision*fraction
    if (!any(eligible)) return(NULL)
    enter <- which.min(replace(gap,!eligible,Inf))
    active <- c(active,enter)
    repeat {
      # Solve the NNLS subproblem by QR on the normals, keeping the
      # orthogonal residual directly when opposite normals nearly cancel.
      dec <- qr(t(ge[active,,drop=FALSE]),LAPACK=TRUE)
      face <- qr.R(dec)
      if (nrow(face)<length(active) || min(abs(diag(face))) <= 2*.Machine$double.eps) {
        active <- setdiff(active,enter)
        excluded[enter] <- TRUE
        break
      }
      coordinates <- qr.qty(dec,-desired)
      trial <- numeric(length(active))
      trial[dec$pivot] <- backsolve(face,coordinates[seq_along(active)])
      bad <- which(trial<=0)
      if (!length(bad)) {
        multiplier[active] <- trial
        coordinates[seq_along(active)] <- 0
        residual <- -drop(qr.qy(dec,coordinates))
        break
      }
      old <- multiplier[active[bad]]
      ratio <- ifelse(old==0,0,old/(old-trial[bad]))
      leave <- bad[which.min(ratio)]
      multiplier[active] <- multiplier[active]+min(ratio)*(trial-multiplier[active])
      multiplier[active[leave]] <- 0
      if (active[leave]==enter) excluded[enter] <- TRUE else excluded[] <- FALSE
      active <- active[-leave]
      if (!length(active)) {
        residual <- desired
        break
      }
    }
    if (iteration %% 20L == 0L)
      .np_progress_activity_step(pending,detail=sprintf("resolving %d active inequalities",length(active)))
  }
  NULL
}

# Regression hats reproduce a constant response. Difference the unweighted
# rows first and recover the most cancellation-prone donor by this identity.
# Multiplication by the individual responses comes after differencing.
.np_shape_differences <- function(hat, response, x, curvature, train, affine) {
  preserve <- function(rows, influence, linear, moment) {
    pivot <- max.col(influence,ties.method="first")
    at <- cbind(seq_len(nrow(rows)),pivot)
    rows[at] <- 0
    rows[at] <- -rowSums(rows)
    # Where each local polynomial also reproduces the linear coordinate,
    # its differentiated/secant rows have a known first moment. Restore it
    # using two well-separated influential donors in the stencil.
    for(i in which(linear)) {
      d <- train-train[pivot[i]]
      j <- which.max(influence[i,]*abs(d))
      if(d[j]==0) next
      rows[i,c(pivot[i],j)] <- 0
      rows[i,j] <- (moment[i]-sum(rows[i,]*d))/d[j]
      rows[i,pivot[i]] <- -sum(rows[i,])
    }
    rows
  }
  near <- abs(hat[-1L,,drop=FALSE])+abs(hat[-nrow(hat),,drop=FALSE])
  linear <- affine[-1L] & affine[-length(affine)]
  rows <- preserve(diff(hat),near,linear,diff(x))
  if (curvature) {
    near <- near[-1L,,drop=FALSE]+near[-nrow(near),,drop=FALSE]
    linear <- linear[-1L] & linear[-length(linear)]
    rows <- preserve(diff(rows/diff(x)),near,linear,numeric(nrow(near)))
  }
  sweep(rows,2L,response,"*")
}

# Compensated matrix-vector arithmetic for a face with cancelling normals.
# The product split and error-free sum recover the terms rounded out of the
# ordinary multiply-add. Only a failed double-precision gap check uses this.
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

.np_shape_refine_face <- function(G,u,a,p) {
  A <- t(G)
  dec <- qr(A,LAPACK=TRUE)
  R <- qr.R(dec)
  pivot <- dec$pivot
  low <- numeric(length(u))
  last <- Inf
  for (iteration in seq_len(5L)) {
    # Refine the augmented equations p-Au=a and A'p=0 using the original
    # rectangular QR. Squaring the nearly singular face would lose accuracy.
    r1 <- .np_shape_compensated(A,u,a-p,low)
    r2 <- -.np_shape_compensated(G,p,numeric(nrow(G)))
    if (any(!is.finite(c(r1,r2)))) return(NULL)
    coord <- forwardsolve(t(R),r2[pivot])
    change <- qr.qty(dec,r1)
    du <- numeric(length(u))
    du[pivot] <- backsolve(R,coord-change[seq_along(u)])
    change[seq_along(u)] <- coord
    update <- qr.qy(dec,change)
    if (max(abs(update))>=last) break
    last <- max(abs(update))
    p <- drop(p+update)
    delta <- du+low
    plus <- u+delta
    shift <- plus-u
    low <- (u-(plus-shift))+(delta-shift)
    u <- plus
    if (last<2*.Machine$double.eps*max(1,abs(p))) break
  }
  if (any(u < 0)) return(NULL)
  dual <- .np_shape_compensated(A,u,a,low)
  list(primal=p,dual=dual,multiplier=u+low)
}
