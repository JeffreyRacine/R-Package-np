# Only the evaluation axis of a fixed local map is redundant. Pass the
# original training indices to the projection owner, and keep all case
# columns of the response and score. Generalized NN depends on occurrence.
.np_iv_x_rows <- function(x,at,bw,g,index=NULL) {
  map <- if (identical(bw[["type"]],"fixed")) .np_iv_site_map(at,nrow(x))
  if (is.null(map) || (!is.null(index) &&
      (!identical(at,x) || !identical(index,seq_len(nrow(x))))))
    return(.np_iv_local_rows(x,at,bw,g,index))
  i <- map$first
  raw <- .np_iv_local_rows(x,at[i,,drop=FALSE],bw,g,if (!is.null(index)) index[i])
  H <- .np_iv_site_rows(nrow(x),map,function(j) raw$rows(map$index[j]))
  H$panel <- function(cases) {
    block <- raw$panel(cases)
    function(v) block(v)[map$index,,drop=FALSE]
  }
  H
}

# Conditional direct IV. Approximate the slope, then integrate its Z factor
# at the query X. A row-wise trapezoid across different X is not this map.
.np_iv_x_basis <- function(x,k) {
  b <- matrix(1,length(x),k+1L)
  if (k) b[,2L] <- x
  if (k>1L) for (i in 2:k)
    b[,i+1L] <- ((2*i-1)*x*b[,i]-(i-1)*b[,i-1L])/i
  b
}

.np_iv_x_space <- function(z,x) {
  a <- data.frame(z,x)
  n <- nrow(a)
  r <- ncol(a)
  if (any(!vapply(a,function(v) is.numeric(v) && all(is.finite(v)),logical(1L))))
    stop("Conditional direct IV needs finite numeric coordinates",call.=FALSE)
  rng <- vapply(a,range,numeric(2L))
  width <- rng[2L,]-rng[1L,]
  if (any(!is.finite(width) | width<=0))
    stop("Conditional direct IV needs variation in each continuous coordinate",call.=FALSE)
  order <- as.integer(floor(n^(1/(4+r)) + 8*.Machine$double.eps))
  cap <- pmin(order,vapply(a,function(v) length(unique(v))-1L,integer(1L)))
  # Generate only terms within the total-degree budget, never the tensor grid.
  budget <- 64*1024^2/8
  powers <- matrix(0L,1L,0L)
  for (j in seq_len(r)) {
    counts <- 1L+pmin(cap[j],order-rowSums(powers))
    if (sum(counts)>n || sum(counts)*n>budget)
      stop("The conditional IV slope space exceeds the available rank or workspace",call.=FALSE)
    powers <- cbind(powers[rep(seq_len(nrow(powers)),counts),,drop=FALSE],sequence(counts)-1L)
  }
  space <- list(version=1L,order=order,powers=powers,lo=rng[1L,],span=width)
  D <- .np_iv_x_features(space,z,x)$D
  dec <- svd(D,nu=0L)
  if (any(!is.finite(dec$d)) || min(dec$d)<=sqrt(.Machine$double.eps)*max(dec$d))
    stop("Conditional IV slope metric is rank deficient",call.=FALSE)
  space$condition <- max(dec$d)/min(dec$d)
  space$R <- sweep(dec$v,2L,sqrt(n)/dec$d,"*")
  if (max(abs(crossprod(D%*%space$R)/n-diag(ncol(D))))>1e-9)
    stop("Conditional IV slope normalization is unresolved",call.=FALSE)
  space
}

.np_iv_x_features <- function(space,z,x) {
  A <- space$powers
  s <- space$span[1L]/2
  u <- (z[[1L]]-space$lo[1L])/s-1
  k <- max(A[,1L])
  b <- .np_iv_x_basis(u,k+1L)
  # The lower limit is z_min. The identity holds also between knots.
  V <- matrix(s*(u+1),ncol=1L)
  if (k) {
    j <- seq_len(k)
    V <- cbind(V,s*sweep(b[,j+2L,drop=FALSE]-b[,j,drop=FALSE],2L,2*j+1,"/"))
  }
  F <- matrix(1,nrow(x),nrow(A))
  for (j in seq_along(x)) {
    v <- 2*(x[[j]]-space$lo[j+1L])/space$span[j+1L]-1
    ix <- A[,j+1L]
    F <- F*.np_iv_x_basis(v,max(ix))[,ix+1L,drop=FALSE]
  }
  D <- b[,A[,1L]+1L,drop=FALSE]*F
  if (any(!is.finite(D)) || any(!is.finite(V)))
    stop("Nonfinite conditional IV primitive",call.=FALSE)
  list(D=D,F=F,V=V)
}

.np_iv_x_target <- function(space,z,x,T,V) {
  if (as.double(nrow(x))*nrow(space$powers)>64*1024^2/8)
    stop("Conditional IV evaluation exceeds the workspace. Evaluate smaller groups of rows.",
         call.=FALSE)
  a <- .np_iv_x_features(space,z,x)
  j <- space$powers[,1L]+1L
  anchored <- .np_iv_ad_action(T,cbind(1,V))
  if (any(!is.finite(anchored)) || max(abs(anchored[,1L]-1))>1e-9)
    stop("Conditional IV anchor does not preserve an integration constant",call.=FALSE)
  N <- (a$V-anchored[,-1L,drop=FALSE])[,j,drop=FALSE]*a$F
  list(T=T,D=a$D%*%space$R,N=N%*%space$R,F=a$F,V=a$V)
}

.np_iv_x_frame <- function(s,ze=NULL,xe=NULL) {
  z <- .np_iv_predictor_frame(s$design$z,"z")
  x <- .np_iv_predictor_frame(s$design$x,"x")
  ez <- if (is.null(ze)) z else as.data.frame(ze)
  ex <- if (is.null(xe)) x else as.data.frame(xe)
  if (!nrow(ez) || nrow(ez)!=nrow(ex) || !(z %~% ez) || !(x %~% ex) ||
      !all(vapply(c(ez,ex),function(v) is.numeric(v) && all(is.finite(v)),logical(1L))))
    stop("Supply aligned finite zeval and xeval matching the conditional IV roles",call.=FALSE)
  names(ez) <- names(z)
  names(ex) <- names(x)
  list(z=z,x=x,ez=ez,ex=ex,w=data.frame(.np_iv_predictor_frame(s$design$w,"w"),x),
       external=!is.null(ze) || !is.null(xe))
}

.np_iv_x_base <- function(s, rows=.np_iv_x_rows) {
  a <- .np_iv_x_frame(s)
  z <- data.frame(a$z,a$x)
  n <- nrow(z)
  H <- function(x,b,g=0L) rows(x,x,b,g,seq_len(n))
  sp <- s$conditional
  V <- .np_iv_x_features(sp,a$z,a$x)$V
  tr <- .np_iv_x_target(sp,a$z,a$x,H(a$x,s$path$anchor),V)
  fixed <- s$controls$starting.values
  nested <- is.null(fixed) && s$controls$start.from=="EEywz"
  matched <- s$controls$smooth.residuals
  P <- if (is.null(fixed)) H(z,s$path$E.y.z,1L)
  A <- if (nested || !matched) H(a$w,s$path$E.y.w)
  G <- crossprod(tr$D)/n
  list(n=n,sp=sp,tr=tr,P=P,A=A,G=G,inv=chol2inv(chol(G)),matched=matched,
       nested=nested,fixed=fixed)
}

.np_iv_x_pilot <- function(o,y,offset=TRUE) {
  if (is.null(o$fixed)) {
    v <- if (o$nested) .np_iv_ad_action(o$A,y) else y
    slope <- .np_iv_ad_action(o$P,v)
  } else slope <- matrix(if (offset) o$fixed else 0,o$n,ncol(y))
  p <- o$inv%*%crossprod(o$tr$D,slope)/o$n
  if (!is.null(o$fixed) && max(abs(slope-o$tr$D%*%p))>1e-9*max(abs(slope)))
    stop("Supplied starting slopes must lie in the conditional IV slope space",call.=FALSE)
  list(p=p,slope=slope)
}

.np_iv_x_build <- function(s) {
  o <- .np_iv_x_base(s)
  w <- .np_iv_x_frame(s)$w
  o$S <- .np_iv_x_rows(w,w,s$path$residual.w,0L,seq_len(o$n))
  o$B <- .np_iv_ad_action(o$S,o$tr$N)
  o$H <- crossprod(o$B)/o$n
  U <- backsolve(chol(o$G),diag(ncol(o$G)))
  spectrum <- svd(o$B%*%U/sqrt(o$n),nu=0L)
  o$spec <- spectrum$d
  o$directions <- U%*%spectrum$v
  o$scale <- max(stats::var(as.data.frame(s$design$z)[[1L]]),o$spec[1L]^2)
  if (!is.finite(o$scale) || o$scale<=0)
    stop("Unresolved scale for conditional direct IV",call.=FALSE)
  o
}

.np_iv_x_eval <- function(s,o,at) {
  if (!at$external) return(o$tr)
  H <- .np_iv_x_rows(at$x,at$ex,s$path$anchor,0L)
  .np_iv_x_target(o$sp,at$ez,at$ex,H,o$tr$V)
}

.np_iv_x_rhs <- function(o,y,transpose=FALSE) {
  # When the response and fitted level use different smoothers, the
  # anchor T y belongs to the level. Apply S to it in both directions.
  act <- .np_iv_ad_action
  if (!transpose) {
    anchor <- act(o$tr$T,y)
    if (o$matched) return(act(o$S,y-anchor))
    return(act(o$A,y)-act(o$S,anchor))
  }
  z <- act(o$S,y,TRUE)
  v <- if (o$matched) z else act(o$A,y,TRUE)
  v-act(o$tr$T,z,TRUE)
}

# The same small matrix maps a normal-equation residual to the update and
# supplies its exact reverse. No inverse of the unregularized Gram is used.
.np_iv_x_filter <- function(o,a,value) {
  if (a$method=="tikhonov") return(chol2inv(chol(o$H+value*o$G)))
  J <- 0*o$G
  for (j in seq_len(value)) {
    J <- J+a$step*o$inv%*%(diag(ncol(J))-o$H%*%J)
    if (j%%32L==0L) .np_iv_hat_pulse()
  }
  if (any(!is.finite(J))) stop("Unresolved conditional IV updates",call.=FALSE)
  J
}

.np_iv_x_state <- function(o,a,value,y,offset=TRUE) {
  y <- .np_iv_rhs(y,o$n)
  u <- .np_iv_x_pilot(o,y,offset)
  b <- .np_iv_x_rhs(o,y)
  J <- .np_iv_x_filter(o,a,value)
  c0 <- crossprod(o$B,b)/o$n
  theta <- u$p+J%*%(c0-o$H%*%u$p)
  if (any(!is.finite(theta))) stop("Nonfinite conditional IV solution",call.=FALSE)
  list(y=y,p=u$p,v=u$slope,b=b,c=c0,theta=theta,J=J,value=value)
}

.np_iv_x_calibrate <- function(record,spec,nmulti,seed) {
  a <- .np_iv_x_frame(record,record$grid$zeval,record$grid$xeval)
  if (!is.numeric(record$response))
    stop("Conditional IV needs a numeric response",call.=FALSE)
  y <- as.numeric(record$response)
  z <- data.frame(a$z,a$x)
  n <- nrow(z)
  if (!n || any(!is.finite(y)) || anyNA(a$w) ||
      any(vapply(a$w,function(v) !is.factor(v) && (!is.numeric(v) || any(!is.finite(v))),logical(1L))))
    stop("Supply complete finite IV observations",call.=FALSE)
  w <- as.data.frame(record$design$w)
  if (any(vapply(w,function(v)
      is.numeric(v) && any(vapply(a$x,function(h) all(h==v),logical(1L))),logical(1L))))
    stop("npregivderiv does not support a separate exogenous x duplicating an excluded instrument",
         call.=FALSE)
  if (nrow(unique(w))<2L)
    stop("Conditional IV requires variation in the excluded instrument",call.=FALSE)
  record$conditional <- .np_iv_x_space(a$z,a$x)
  fixed <- record$controls$starting.values
  if (!is.null(fixed)) {
    groups <- .np_plot_exact_row_groups(z)
    if (any(fixed!=fixed[groups$first[groups$index]]))
      stop("Supply one starting slope per structural profile",call.=FALSE)
  }
  guard <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(guard),add=TRUE)
  .np_rng_scope_seed(guard,seed)
  stage <- function(x,y,label,role="w") {
    .np_progress_iv_set_object(label=label)
    local <- spec
    if (role=="x") {
      if (!is.null(local[["degrees"]])) local$degrees$z <- local$degrees$z[-1L]
      role <- "z"
    }
    opt <- .np_iv_deriv_stage_args(local,x,role)
    dots <- record$dots
    for (key in c("ckerlb","ckerub")) {
      v <- dots[[key]]
      if (length(v)>1L) {
        coords <- names(x)[vapply(x,is.numeric,logical(1L))]
        if (!all(coords %in% names(v)) || anyDuplicated(names(v)))
          stop("Name the IV kernel bounds for all continuous coordinates",call.=FALSE)
        dots[[key]] <- unname(v[coords])
      }
    }
    args <- c(list(xdat=x,ydat=as.numeric(y),nmulti=nmulti),opt,dots)
    b <- .np_progress_with_legacy_suppressed(do.call(npregbw,args))
    if (!is.null(dots[["bwtype"]]) && !identical(b$type,
          match.arg(dots$bwtype,c("fixed","generalized_nn","adaptive_nn"))))
      stop("Conditional IV bandwidth type changed",call.=FALSE)
    b
  }
  checked <- function(v) .np_iv_ad_checked(.np_iv_ad_comm(),v)
  record$path$anchor <- stage(a$x,y,"E[y|x]","x")
  anchor <- spec
  if (!is.null(anchor[["degrees"]])) anchor$degrees$z <- anchor$degrees$z[-1L]
  # Preserve the original row and multiplication order on inputs to
  # bandwidth search. Even roundoff in the pilot can move a flat optimum.
  # Reuse profiles only after all stage bandwidths are fixed.
  nested <- is.null(fixed) && record$controls$start.from=="EEywz"
  if (nested || !record$controls$smooth.residuals)
    record$path$E.y.w <- stage(a$w,y,"E[y|w,x]")
  if (is.null(fixed)) {
    v <- if (nested) checked(.np_iv_ad_action(
      .np_iv_local_rows(a$w,a$w,record$path$E.y.w,0L,seq_len(n)),y)) else y
    record$path$E.y.z <- stage(z,v,"Initial d/dz","z")
  }
  phi <- checked({
    o <- .np_iv_x_base(record, rows=.np_iv_local_rows)
    p <- .np_iv_x_pilot(o,matrix(y,ncol=1L))
    drop(.np_iv_ad_action(o$tr$T,y)+o$tr$N%*%p$p)
  })
  record$path$residual.w <- stage(a$w,if (record$controls$smooth.residuals) y-phi else phi,
                                  "IV residual")
  s <- .np_iv_ad_calibration(record,"npregivderiv",spec,nmulti,z,a$w,record$path)
  s$stage.specs$anchor <- .np_iv_stage_spec("z",anchor,a$x)
  s$stage.specs$anchor$name <- "anchor"
  s
}

.np_iv_x_support <- function(s,o) {
  z <- as.data.frame(s$design$z)[[1L]]
  w <- as.data.frame(s$design$w)
  x <- as.data.frame(s$design$x)
  nw <- nrow(unique(w))
  nz <- length(unique(z))
  k <- ncol(o$B)
  tol <- sqrt(.Machine$double.eps)*sqrt(o$scale)
  rank <- sum(o$spec>tol)
  # Geometry of the training-average functional, in the empirical metric.
  mean.row <- drop(colMeans(o$tr$D)%*%o$directions)
  unresolved <- o$spec<=tol
  if (!rank) stop("No resolved conditional IV moment direction",call.=FALSE)
  if (nw==2L) warning("Binary instrument: at most one centered restriction at each x. ",
    "The conditional IV slope depends on regularization and smoothness.",call.=FALSE)
  if (nz<length(z) && all(z==trunc(z)))
    warning("Integer support does not identify derivatives between structural levels. ",
            "The reported slope describes a smooth extension.",call.=FALSE)
  if (rank<k) warning("Rank-deficient conditional IV moment operator. ",
                      "Null components depend on the starting slope.",call.=FALSE)
  list(dimension=k,rank=rank,singular.values=o$spec,tolerance=tol,
    z.sites=nz,w.sites=nw,x.sites=nrow(unique(x)),
    z.range=range(z),x.range=lapply(x,range),order=o$sp$order,
    condition=o$sp$condition,scale=o$scale,
    average.null.norm=sqrt(sum(mean.row[unresolved]^2)),
    average.norm=sqrt(sum(mean.row^2)),
    pilot=if (is.null(o$fixed)) s$controls$start.from else "supplied",
    identified=NA)
}

.np_iv_x_hat <- function(s,zeval,xeval,order) {
  if (order>1L) stop("Use s=0 or s=1 for a conditional IV derivative fit",call.=FALSE)
  a <- .np_iv_x_frame(s,zeval,xeval)
  o <- .np_iv_x_build(s)
  e <- .np_iv_x_eval(s,o,a)
  W <- if (order) e$D else e$N
  J <- .np_iv_x_filter(o,s$selection,s$selection$value)
  # Store the thin coefficient map, never the full hat matrix.
  L <- .np_iv_x_rhs(o,o$B%*%t(J)/o$n,TRUE)
  if (is.null(o$fixed)) {
    P <- .np_iv_ad_action(o$P,o$tr$D%*%o$inv/o$n,TRUE)
    if (o$nested) P <- .np_iv_ad_action(o$A,P,TRUE)
    L <- L+P-P%*%o$H%*%t(J)
  }
  n <- o$n
  m <- nrow(W)
  offset <- numeric(m)
  if (!is.null(o$fixed)) {
    p <- .np_iv_x_pilot(o,matrix(0,n,1L))$p
    offset <- drop(W%*%(p-J%*%o$H%*%p))
  }
  forward <- function(y) {
    y <- .np_iv_rhs(y,n)
    v <- W%*%crossprod(L,y)
    if (order) v else v+.np_iv_ad_action(e$T,y)
  }
  backward <- function(y) {
    y <- .np_iv_rhs(y,m)
    v <- L%*%crossprod(W,y)
    if (order) v else v+.np_iv_ad_action(e$T,y,TRUE)
  }
  structure(list(apply=forward,transpose=backward,offset=function()offset,
    n=n,m=m,family=s$family),class="npivoperator")
}

# Derivatives with respect to raw empirical masses at 1. All scales, bases,
# bandwidths and regularization choices are held fixed. The derivative of
# the empirical slope norm is not frozen.
# dB = dS N + S dN. Contract with S'B and S'b once per rank.
# The right hand side can use a different smoother from the operator.
.np_iv_x_dual <- function(o,state) {
  act <- .np_iv_ad_action
  SB <- act(o$S,o$B,TRUE)
  list(SB=SB,Sb=act(o$S,state$b,TRUE),
       base=if (o$nested) drop(act(o$A,state$y)) else drop(state$y),
       anchor=drop(act(o$tr$T,state$y)),
       err=drop(state$v-o$tr$D%*%state$p))
}

.np_iv_x_panel <- function(o,state,ix,ext=NULL,dual=.np_iv_x_dual(o,state)) {
  y <- drop(state$y)
  tr <- o$tr
  act <- .np_iv_ad_action
  D <- tr$D
  DT <- tr$T$panel(ix)
  DS <- o$S$panel(ix)
  dy <- DT(y)
  db <- if (o$matched) DS(y-dual$anchor) else
    o$A$panel(ix)(y)-DS(dual$anchor)
  Bdb <- crossprod(o$B,db)-crossprod(dual$SB,dy)
  dp <- matrix(0,ncol(D),length(ix))
  if (is.null(o$fixed)) {
    dv <- o$P$panel(ix)(dual$base)
    if (o$nested) dv <- dv+act(o$P,o$A$panel(ix)(y))
    err <- dual$err
    dp <- o$inv%*%(t(D[ix,,drop=FALSE]*err[ix])+crossprod(D,dv))/o$n
  }
  maps <- function(T) lapply(seq_len(ncol(tr$V)),function(j) T(tr$V[,j]))
  columns <- maps(DT)
  if (!is.null(ext)) {
    E <- ext$T$panel(ix)
    dey <- E(y)
    external <- maps(E)
  }
  dN <- function(a,maps,h) {
    vals <- do.call(cbind,lapply(maps,function(v) v[,h]))
    -(a$F*vals[,o$sp$powers[,1L]+1L,drop=FALSE])%*%o$sp$R
  }
  dS <- lapply(seq_len(ncol(D)),function(j) DS(tr$N[,j]))
  function(h) {
    i <- ix[h]
    N <- dN(tr,columns,h)
    M <- do.call(cbind,lapply(dS,function(v)v[,h]))
    H <- crossprod(o$B,M)+crossprod(dual$SB,N)
    list(dG=tcrossprod(D[i,])/o$n,
         dH=(H+t(H)+tcrossprod(o$B[i,]))/o$n,
         dc=(crossprod(M,state$b)+crossprod(N,dual$Sb)+Bdb[,h]+o$B[i,]*state$b[i])/o$n,
         dp=dp[,h,drop=FALSE],N=N,dy=dy[,h],
         Ne=if (!is.null(ext)) dN(ext,external,h),
         dye=if (!is.null(ext)) dey[,h])
  }
}

.np_iv_x_score <- function(o,a,states,d) {
  if (a$method=="tikhonov")
    return(do.call(cbind,lapply(states,function(u) {
      u$J%*%(d$dc-d$dH%*%u$theta+u$value*(o$G%*%d$dp+d$dG%*%(u$p-u$theta)))
    })))
  theta <- states[[1L]]$p
  q <- d$dp
  step <- a$step*o$inv
  prev <- 0L
  dots <- vector("list",length(states))
  for (i in seq_along(states)) {
    u <- states[[i]]
    for (j in seq_len(u$value-prev)) {
      change <- step%*%(u$c-o$H%*%theta)
      q <- q+step%*%(d$dc-d$dH%*%theta-o$H%*%q)-o$inv%*%d$dG%*%change
      theta <- theta+change
    }
    prev <- u$value
    dots[[i]] <- q
  }
  do.call(cbind,dots)
}

.np_iv_x_cases <- function(o,a,states,cases,se=FALSE,ext=NULL) {
  k <- length(states)
  metric <- chol(o$G)
  u <- states[[1L]]
  sums <- matrix(0,ncol(o$B),k)
  visited <- integer(o$n)
  gram <- matrix(0,k,k)
  out <- list(phi.se=numeric(o$n),phi.prime.se=numeric(o$n))
  if (!is.null(ext)) {
    out$phi.eval.se <- numeric(nrow(ext$D))
    out$phi.prime.eval.se <- numeric(nrow(ext$D))
  }
  dual <- .np_iv_x_dual(o,u)
  width <- max(1L,min(64L,floor(1048576/((o$n+NROW(ext$D))*ncol(o$B)))))
  if (length(cases)) for (ix in .np_iv_chunks(cases,width)) {
    panel <- .np_iv_x_panel(o,u,ix,ext,dual)
    for (h in seq_along(ix)) {
      d <- panel(h)
      q <- .np_iv_x_score(o,a,states,d)
      sums <- sums+q
      visited[ix[h]] <- 1L
      if (k>1L) gram <- gram+o$n*as.matrix(stats::dist(t(metric%*%q)))^2
      if (se) {
        out$phi.se <- out$phi.se+drop(d$dy+d$N%*%u$theta+o$tr$N%*%q)^2
        out$phi.prime.se <- out$phi.prime.se+drop(o$tr$D%*%q)^2
        if (!is.null(ext)) {
          out$phi.eval.se <- out$phi.eval.se+drop(d$dye+d$Ne%*%u$theta+ext$N%*%q)^2
          out$phi.prime.eval.se <- out$phi.prime.eval.se+drop(ext$D%*%q)^2
        }
      }
    }
    .np_iv_hat_pulse()
  }
  if (se) {
    if (any(!is.finite(unlist(out,use.names=FALSE))))
      stop("Nonfinite conditional IV case derivative",call.=FALSE)
    return(lapply(out,sqrt))
  }
  list(visited=visited,sums=sums,gram=gram)
}

.np_iv_x_select <- function(s,o,grid) {
  k <- length(grid$grid)
  grid$index <- 1L
  grid$compared <- k>1L
  if (k>1L) {
    comm <- .np_iv_ad_comm()
    cases <- .np_iv_ad_own(o$n,comm)
    states <- .np_iv_ad_checked(comm,lapply(grid$grid,function(a)
      .np_iv_x_state(o,grid,a,s$response)))
    part <- .np_iv_ad_checked(comm,.np_iv_x_cases(o,grid,states,cases))
    total <- lapply(part,.np_iv_ad_sum,comm=comm)
    grid$case.unit <- max(abs(s$response)/sqrt(grid$scale),abs(states[[1L]]$v))
    grid$case.sum <- .np_iv_ad_case_check(total,grid$case.unit)
    estimates <- o$tr$D%*%do.call(cbind,lapply(states,function(u)u$theta))
    grid$gap <- as.matrix(stats::dist(t(estimates)))/sqrt(o$n)
    grid$noise <- grid$bound <- sqrt(total$gram/o$n)
    if (grid$method=="tikhonov") {
      floor <- sqrt(c(0,cumsum(grid$noise[cbind(seq_len(k-1L),2:k)]^2)))
      grid$bound <- pmax(grid$noise,matrix(floor,k,k,byrow=TRUE))
    }
    ok <- grid$gap<=2*grid$bound
    ok[lower.tri(ok,diag=TRUE)] <- TRUE
    grid$index <- which(rowSums(ok)==k)[1L]
  }
  grid$value <- grid$grid[grid$index]
  grid$exhausted <- grid$rule=="adaptive" && grid$index==k
  grid
}

.np_iv_x_fit <- function(s,call,flags,start,o,cases) {
  if (!is.null(flags[["se"]])) .np_iv_validate_flag(flags$se,"se")
  if (isTRUE(flags$se)) .np_iv_ad_check_support(s$dots)
  if (is.null(o)) o <- .np_iv_x_build(s)
  a <- .np_iv_x_frame(s,s$grid$zeval,s$grid$xeval)
  e <- if (a$external) .np_iv_x_eval(s,o,a)
  u <- .np_iv_x_state(o,s$selection,s$selection$value,s$response)
  level <- function(t,p) drop(.np_iv_ad_action(t$T,u$y)+t$N%*%p)
  ans <- list(y=s$response,call=call,z=data.frame(a$z,a$x),x=a$x,
    w=a$w,weval=a$w,xeval=a$ex,zeval=data.frame(a$ez,a$ex),
    trainiseval=!a$external,method=s$method,selection=s$selection,
    smoothing.spec=s$smoothing.spec,stage.specs=s$stage.specs,nmulti=s$nmulti,
    regularization=s$regularization,bws=lapply(s$path,.np_iv_bw_payload),
    iv.record=unclass(s),iv.path=s$path,conditional.support=s$conditional$support,
    starting.values.phi=level(o$tr,u$p),starting.values.phi.prime=drop(o$tr$D%*%u$p),
    phi=level(o$tr,u$theta),phi.prime=drop(o$tr$D%*%u$theta))
  null <- o$spec<=ans$conditional.support$tolerance
  mean.row <- drop(colMeans(o$tr$D)%*%o$directions)
  contribution <- function(theta)
    sum(mean.row[null]*drop(crossprod(o$directions,o$G%*%theta))[null])
  ans$conditional.support$average.null.pilot <- contribution(u$p)
  ans$conditional.support$average.null.fitted <- contribution(u$theta)
  if (a$external) {
    ans$phi.eval <- level(e,u$theta)
    ans$phi.prime.eval <- drop(e$D%*%u$theta)
  }
  if (isTRUE(flags$se)) {
    vars <- .np_iv_x_cases(o,s$selection,list(u),cases,TRUE,e)
    ans[names(vars)] <- vars
    ans$se <- TRUE
  }
  if (s$method=="tikhonov") ans$alpha <- s$selection$value
  else ans$num.iterations <- as.integer(s$selection$value)
  ans[names(s$metadata)] <- s$metadata
  ans$ptm <- proc.time()-start
  class(ans) <- s$family
  ans
}

.np_iv_x_slice <- function(object,gradients,neval) {
  s <- .np_iv_tuning(object,"npregivderiv")
  d <- s$design
  x <- .np_iv_predictor_frame(d$x,"x")
  z <- .np_iv_predictor_frame(d$z,"z")
  if (!is.null(s[["strata"]])) {
    groups <- .np_iv_strata_layout(d,list())$train
    i <- groups[[which.max(lengths(groups))]]
    x <- x[i,,drop=FALSE]
    z <- z[i,,drop=FALSE]
  }
  if (is.null(neval)) neval <- 50L
  neval <- .np_iv_validate_integer(neval,"neval",1L)
  axis <- .np_plot_conmode_grid_values(z[[1L]],neval,c(0,1))
  base <- .np_plot_conmode_base_row(x,rep(.5,ncol(x)))
  xe <- base[rep(1L,length(axis)),,drop=FALSE]
  ze <- z[rep(1L,length(axis)),,drop=FALSE]
  ze[[1L]] <- axis
  op <- .np_iv_prepare(s,"npregivderiv",ze,xe,as.integer(gradients),1L)
  value <- drop(op$apply(s$response))+op$offset()
  list(training=.np_iv_predictor_frame(d$z,"z"),variable=names(z)[1L],
       x=axis,y=value,fixed=as.list(base),effect=FALSE,
       sites=list(z=ze,x=xe,variable=1L,partial=as.integer(gradients)))
}
