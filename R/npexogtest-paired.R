# Paired Gaussian HLR. Within each exact categorical block, Q spans the
# cubic trend in orthonormal D-profile coordinates. U maps those coordinates
# to observations. L acts as the identity on the complement of U.
.np_hlr_standardize <- function(x) {
  x <- x-mean(x)
  s <- sqrt(mean(x^2))
  if (!is.finite(s) || s<=0) stop("degenerate Paired HLR scale")
  x/s
}

.np_hlr_trend <- function(d, r) {
  p <- ncol(d)
  A <- matrix(1,nrow(d),r)
  col <- 1L
  for (i in seq_len(p)) {
    col <- col+1L
    A[,col] <- d[,i]
    for (j in seq_len(i)) {
      col <- col+1L
      v <- d[,i]*d[,j]
      A[,col] <- v
      for (k in seq_len(j)) {
        col <- col+1L
        A[,col] <- v*d[,k]
      }
    }
  }
  A
}

.np_hlr_j <- function(b,i,j=seq_along(b$root)) {
  d <- b$d
  D <- outer(d[i,1L],d[j,1L],"-")^2
  if (ncol(d)>1L)
    for (k in 2:ncol(d)) D <- D+outer(d[i,k],d[j,k],"-")^2
  G <- exp(-.5*D)
  for (v in b$axes)
    G <- G+exp(-.5*outer(v[i],v[j],"-")^2)
  if (b$reg$grouped) G*tcrossprod(b$root[i],b$root[j]) else G
}

.np_hlr_project <- function(b,x) x-b$Q %*% crossprod(b$Q,x)

# A bounded pivoted Cholesky factor is only a preconditioner. Neither the
# statistical operator nor its diagonal is replaced by a low-rank estimate.
.np_hlr_precondition <- function(b) {
  n <- length(b$root)
  width <- min(96L,floor(n/2),floor(.np_exog_chunk()/n))
  F <- matrix(0,n,width)
  rem <- (1+length(b$axes))*b$root^2
  for (j in seq_len(width)) {
    i <- which.max(rem)
    if (rem[i]<=1e-12) break
    u <- as.numeric(.np_hlr_j(b,i))
    if (j>1L) {
      prev <- seq_len(j-1L)
      u <- u-drop(F[,prev,drop=FALSE] %*% F[i,prev])
    }
    F[,j] <- u/sqrt(rem[i])
    rem <- rem-F[,j]^2
    rem[i] <- 0
  }
  F <- .np_hlr_project(b,F)
  S <- crossprod(F)
  diag(S) <- diag(S)+1
  t(forwardsolve(t(chol(S)),t(F)))
}

.np_hlr_apply <- function(b,x) {
  # Retain only fixed-width diagonal tiles. One off-diagonal panel
  # contributes to both triangles before being released.
  out <- x
  for (k in seq_along(b$tiles)) {
    i <- b$tiles[[k]]
    rhs <- x[i,,drop=FALSE]
    value <- out[i,,drop=FALSE]+b$diagonal[[k]] %*% rhs
    if (k>1L) {
      j <- seq_len(i[1L]-1L)
      G <- .np_hlr_j(b,i,j)
      value <- value+G %*% x[j,,drop=FALSE]
      out[j,] <- out[j,,drop=FALSE]+crossprod(G,rhs)
    }
    out[i,] <- value
  }
  .np_hlr_project(b,out)
}

# Independently converged right-hand sides, shared kernel panels. On the
# projected space I + J has smallest eigenvalue at least one.
.np_hlr_solve <- function(b,Y) {
  if (ncol(b$Q)==nrow(Y)) return(matrix(0,nrow(Y),ncol(Y)))
  target <- .np_hlr_project(b,Y)
  # The projected action is linear. A unit floor here can truncate
  # individual bootstrap columns when the response is in small units.
  threshold <- 3e-13*sqrt(colSums(Y^2))
  if (any(!is.finite(threshold))) stop("unresolved Paired HLR input norm")
  out <- matrix(0,nrow(Y),ncol(Y))
  active <- which(sqrt(colSums(target^2))>threshold)
  if (!length(active)) return(out)
  r <- target[,active,drop=FALSE]
  z <- .np_hlr_project(b,r-b$F %*% crossprod(b$F,r))
  direction <- z
  rho <- colSums(r*z)
  for (step in seq_len(2*nrow(Y)+2L)) {
    action <- .np_hlr_apply(b,direction)
    curvature <- colSums(direction*action)
    if (any(!is.finite(curvature) | curvature<=0 | rho<=0))
      stop("unresolved Paired HLR solve curvature")
    alpha <- rho/curvature
    out[,active] <- out[,active,drop=FALSE]+sweep(direction,2L,alpha,"*")
    r <- r-sweep(action,2L,alpha,"*")
    keep <- which(sqrt(colSums(r^2))>threshold[active])
    if (!length(keep)) break
    active <- active[keep]
    r <- r[,keep,drop=FALSE]
    z <- .np_hlr_project(b,r-b$F %*% crossprod(b$F,r))
    next.rho <- colSums(r*z)
    direction <- z+sweep(direction[,keep,drop=FALSE],2L,next.rho/rho[keep],"*")
    rho <- next.rho
  }
  out <- .np_hlr_project(b,out)
  err <- target-.np_hlr_apply(b,out)
  if (any(!is.finite(err)) || any(sqrt(colSums(err^2))>20*threshold))
    stop("Paired HLR projected solve failed its residual check")
  out
}

.np_hlr_L <- function(b,x) {
  rhs <- .np_exog_sum(x,b$reg)/b$root
  ans <- .np_hlr_solve(b,rhs)
  if (!b$reg$grouped) return(ans)
  x+.np_exog_expand((ans-rhs)/b$root,b$reg)
}

# Act with both marker kernels on a common panel. Fine and broad scores
# share all multiplier columns, including their original observation IDs.
.np_hlr_mark <- function(b,x) {
  rhs <- .np_exog_sum(x,b$mark)
  broad <- fine <- matrix(0,nrow(rhs),ncol(rhs))
  for (i in b$mark.tiles) {
    H <- outer(b$w[i],b$w,"-")^2
    G <- exp(-12.5*.np_exog_dist2(b$v,i))
    if (is.null(b$q)) {
      G <- G+.5*exp(-2*H)
    } else {
      contrast <- tcrossprod(b$q[i,,drop=FALSE],b$q)/ncol(b$q)
      G <- G+exp(-.5*H)*(.25+.5*contrast)
    }
    broad[i,] <- G %*% rhs
    fine[i,] <- exp(-12.5*H) %*% rhs
  }
  list(.np_exog_expand(broad,b$mark),.np_exog_expand(fine,b$mark))
}

.np_exog_hlr_diag <- function(b,ids) {
  k <- length(b$root)
  take <- which(b$reg$id %in% ids)
  values <- matrix(0,length(take),3L)
  for (p in .np_exog_tile(length(ids),.np_exog_panel(k))) {
    j <- ids[p]
    index <- cbind(j,seq_along(j))
    rhs <- matrix(0,k,length(j))
    rhs[index] <- 1
    R <- .np_hlr_solve(b,rhs)
    mass <- b$reg$count[j]
    ii <- which(b$reg$id[take] %in% j)
    at <- take[ii]
    col <- match(b$reg$id[at],j)
    values[ii,1L] <- (1-1/mass+colSums(R^2)/mass)[col]
    # For repeated profiles v_i = L'e_i = e_i + u_g. For singletons
    # form v_i directly to avoid cancellation of the two unit terms.
    repeated <- as.double(mass>1)
    R[index] <- R[index]-repeated
    U <- .np_exog_expand(sweep(R/b$root,2L,sqrt(mass),"/"),b$reg)
    actions <- .np_hlr_mark(b,U)
    for (h in 1:2) {
      ku <- actions[[h]]
      self <- if (h==1L) b$self[at] else 1
      values[ii,h+1L] <- colSums(U*ku)[col]+
        repeated[col]*(self+2*ku[cbind(at,col)])
    }
  }
  list(rows=take,diag=values)
}

.np_hlr_block <- function(z,w,x,compress) {
  n <- length(z)
  d <- cbind(z,x)
  p <- ncol(d)
  r <- choose(p+3,3)
  if (!is.finite(r) || n<=r || n*r>16*.np_exog_chunk())
    stop("insufficient support or excessive cubic trend dimension")
  reg <- .np_exog_partition(d,compress)
  v <- cbind(w,x)
  mark <- .np_exog_partition(v,compress)
  if (length(reg$at)<r || any(vapply(seq_len(p),function(j)
      length(unique(d[,j]))<4L,TRUE))) stop("insufficient distinct values for cubic trend")
  scaled <- d
  for (j in seq_len(p)) scaled[,j] <- .np_hlr_standardize(d[,j])
  root <- sqrt(reg$count)
  A <- .np_hlr_trend(scaled[reg$at,,drop=FALSE],r)*root
  S <- svd(A,nv=0L)
  cutoff <- n*.Machine$double.eps*S$d[1L]
  if (min(S$d)<=cutoff) stop("rank deficient cubic trend")
  if (p>1L) {
    qr.x <- qr(cbind(1,scaled[,-1L,drop=FALSE]),tol=n*.Machine$double.eps)
    if (qr.x$rank!=p) stop("rank deficient control projection")
    zw <- qr.resid(qr.x,cbind(scaled[,1L],w-mean(w)))
    q <- tanh(scaled[,-1L,drop=FALSE])
    for (j in seq_len(ncol(q))) q[,j] <- .np_hlr_standardize(q[,j])
    q <- q[mark$at,,drop=FALSE]
  } else {
    zw <- cbind(z,w)
    q <- NULL
  }
  sw <- sqrt(mean((zw[,2L]-mean(zw[,2L]))^2))
  if (!is.finite(sw) || sw<=1e-11*diff(range(w))) stop("no residual instrument variation")
  axes <- list(.np_hlr_standardize(zw[,1L])[reg$at]*n^.2)
  if (p>1L) axes[[2L]] <- scaled[reg$at,1L]*n^.2
  b <- list(Q=S$u,root=root,reg=reg,mark=mark,axes=axes,
            d=sweep(d[reg$at,,drop=FALSE],2L,d[1L,],"-")*(2*n^(1/(4+p))),
            w=.np_hlr_standardize(zw[,2L])[mark$at],v=v[mark$at,,drop=FALSE],q=q,
            tiles=.np_exog_tile(length(root)),mark.tiles=.np_exog_tile(length(mark$at)),
            support=c(n=n,trend=r,smallest=min(S$d),cutoff=cutoff,
                      residual.w=sw,regression=length(root),marks=length(mark$at)))
  b$self <- if (p>1L) 1.25+.5*rowMeans(q^2)[mark$id] else rep(1.5,n)
  b$diagonal <- lapply(b$tiles,function(i) .np_hlr_j(b,i,i))
  b$F <- .np_hlr_precondition(b)
  b
}

.np_hlr_scale <- function(d,w,a,norm2,compress) {
  h <- 2*length(a)^(1/(5+ncol(d)))
  u <- cbind(d,w)
  part <- .np_exog_partition(u,compress)
  v <- u[part$at,,drop=FALSE]*h
  adjusted <- .np_exog_sum(matrix(a^2/norm2,ncol=1L),part)
  ans <- numeric(nrow(v))
  for (i in .np_exog_tile(nrow(v))) {
    H <- exp(-.5*.np_exog_dist2(v,i))
    ans[i] <- (H %*% adjusted)/(H %*% part$count)
  }
  if (any(!is.finite(ans) | ans<0)) stop("unresolved conditional variance")
  ifelse(a<0,-1,1)*sqrt(ans[part$id])
}

.np_exog_hlr <- function(y,z,w,x,scale,compress,size,session) {
  numeric.x <- vapply(x,is.numeric,TRUE)
  g <- if (all(numeric.x)) rep.int(1L,length(y)) else .np_exog_codes(x[!numeric.x])
  blocks <- split(seq_along(y),g)
  coordinates <- c(list(z,w),as.list(x[numeric.x]))
  limits <- lapply(coordinates,range)
  if (scale=="range") coordinates <- lapply(coordinates,function(v) {
    u <- (as.double(v)-min(v))/diff(range(as.double(v)))
    if (any(!is.finite(u)) || length(unique(u))!=length(unique(v)))
      stop("Paired HLR range scaling lost support")
    u
  })
  z <- coordinates[[1L]]
  w <- coordinates[[2L]]
  x <- if (any(numeric.x)) do.call(cbind,unname(coordinates[-(1:2)])) else NULL
  work <- integer(size)
  for (j in seq_along(blocks)) {
    ids <- blocks[[j]]
    m <- length(ids)
    X <- if (is.null(x)) NULL else x[ids,,drop=FALSE]
    b <- tryCatch(.np_hlr_block(z[ids],w[ids],X,compress),
                  error=function(e) stop("Paired HLR block ",j," (n=",m,"): ",
                                         conditionMessage(e),call.=FALSE))
    .np_exog_stage(b,size,session)
    parts <- .np_exog_assign(seq_along(b$root),size)
    diag <- matrix(NA_real_,m,3L)
    ans <- session$exchange(lapply(seq_len(size),function(k)
      list(type="wild.diag",owner=k-1L,ids=parts[[k]])))
    for (a in ans) if (length(a$ids)) {
      rows <- a$values$rows
      if (any(!is.na(diag[rows,1L])) || !all(b$reg$id[rows] %in% a$ids))
        stop("inconsistent projected diagonal ownership")
      diag[rows,] <- a$values$diag
      work[a$rank+1L] <- work[a$rank+1L]+length(rows)
    }
    if (any(!is.finite(diag)) || min(diag[,1L])<=1e-18 || min(diag[,-1L])< -1e-11)
      stop("insufficient projected support in Paired HLR block ",j)
    b$ids <- ids
    b$diag <- diag[,-1L,drop=FALSE]
    b$support <- c(b$support,min.row.norm=sqrt(min(diag[,1L])))
    # The unpenalized trend removes constants. Subtract a block origin
    # before projection so a large intercept cannot set either tolerance.
    response <- y[ids]-y[ids[1L]]
    b$a <- .np_hlr_L(b,matrix(response,ncol=1L))
    if (sqrt(sum(b$a^2))<=1e-12*sqrt(sum(response^2)))
      stop("unresolved response residual in Paired HLR block ",j)
    b$scale <- .np_hlr_scale(cbind(z[ids],X),w[ids],drop(b$a),diag[,1L],compress)
    blocks[[j]] <- b
  }
  if (sum(work)!=length(y)) stop("incomplete projected diagonals")
  list(blocks=blocks,normalize=!any(numeric.x),work=work,
       support=list(blocks=lapply(blocks,"[[","support"),compression=compress),
       calibration=list(scale=scale,limits=limits,degree=3L,penalty=1))
}

.np_exog_hlr_score <- function(model,xi) {
  width <- if (is.null(xi)) 1L else ncol(xi)
  T <- D <- matrix(0,2L,width)
  for (b in model$blocks) {
    u <- if (is.null(xi)) b$a else .np_hlr_L(b,b$scale*xi[b$ids,,drop=FALSE])
    # L is symmetric but not idempotent. Both projections are essential.
    v <- .np_hlr_L(b,u)
    actions <- .np_hlr_mark(b,v)
    energy <- crossprod(b$diag,u^2)
    D <- D+energy
    for (j in 1:2) T[j,] <- T[j,]+colSums(v*actions[[j]])-energy[j,]
  }
  if (any(!is.finite(T)) || any(!is.finite(D) | D<=0))
    stop("unresolved Paired HLR score energy")
  if (model$normalize) T[1L,] <- T[1L,]/sqrt(D[1L,])
  T[2L,] <- T[2L,]/sqrt(D[2L,])
  T
}
