# Direct ordered increments or centered nominal effects within observed X
# strata. Work only with the support that occurs. The columns of J are
# implicit, even if each observation is a distinct category.
.np_iv_fd_geometry <- function(z,x=NULL) {
  stopifnot(is.factor(z),!anyNA(z))
  n <- length(z)
  group <- if (is.null(x)) rep.int(1L,n) else {
    d <- as.data.frame(x)
    if (nrow(d)!=n || anyNA(d) || !all(vapply(d,is.factor,logical(1))))
      stop("Direct table centering requires complete categorical X strata",call.=FALSE)
    .np_plot_exact_row_groups(d)$index
  }
  k <- nlevels(z)
  kx <- max(group)
  if (k<2L || as.double(k)*kx>n)
    stop("Missing structural levels within an IV stratum",call.=FALSE)
  position <- (group-1L)*k+as.integer(z)
  reps <- match(seq_len(k*kx),position)
  if (anyNA(reps)) stop("Missing structural levels within an IV stratum",call.=FALSE)
  ordered <- is.ordered(z)
  width <- k-as.integer(ordered)
  first <- seq.int(1L,k*kx,k)
  nonfirst <- setdiff(seq_len(k*kx),first)
  # Group and level each have a linear storage requirement. No ambient
  # Cartesian grid is constructed across X variables.
  by.level <- function(v) rowsum(as.matrix(v),position,reorder=TRUE)
  by.group <- function(v) rowsum(as.matrix(v),group,reorder=TRUE)
  J <- function(v,transpose=FALSE) {
    if (transpose) v <- by.level(v)
    if (ordered) {
      out <- matrix(0,if (transpose) width*kx else k*kx,ncol(v))
      for (h in seq_len(kx)) {
        i <- (h-1L)*k+seq_len(k)
        j <- (h-1L)*width+seq_len(width)
        for (r in seq_len(ncol(v))) {
          if (transpose) out[j,r] <- rev(cumsum(rev(v[i[-1L],r])))
          else out[i[-1L],r] <- cumsum(v[j,r])
        }
      }
      v <- out
    }
    if (transpose) v else v[position,,drop=FALSE]
  }
  # pilot and report are exact transposes of their own reverse actions.
  pilot <- function(v,transpose=FALSE) {
    if (!transpose) {
      u <- v[reps,,drop=FALSE]
      if (!ordered) return(u)
      return(u[nonfirst,,drop=FALSE]-u[nonfirst-1L,,drop=FALSE])
    }
    out <- matrix(0,n,ncol(v))
    if (ordered) {
      out[reps[nonfirst],] <- v
      out[reps[nonfirst-1L],] <- out[reps[nonfirst-1L],,drop=FALSE]-v
    } else out[reps,] <- v
    out
  }
  # Distinct edges enter the loss once. A repeated first display edge
  # and the nominal reference occur only in this reporting map.
  ref <- first[group]
  up <- if (ordered) pmax(position,ref+1L) else position
  lo <- if (ordered) up-1L else ref
  report <- function(v,transpose=FALSE) {
    if (!transpose) return(v[reps[up],,drop=FALSE]-v[reps[lo],,drop=FALSE])
    out <- matrix(0,n,ncol(v))
    for (j in seq_len(ncol(v))) {
      mass <- rowsum(matrix(c(v[,j],-v[,j]),ncol=1L),c(up,lo),reorder=TRUE)
      out[reps,j] <- mass
    }
    out
  }
  metric <- function(q) if (ordered) rep(drop(by.group(q)),each=width) else drop(by.level(q))
  list(n=n,m=width*kx,group=group,position=position,k=k,kx=kx,
       ordered=ordered,first=first,reps=reps,by.group=by.group,by.level=by.level,
       J=J,pilot=pilot,metric=metric,report=report)
}

# Contractions of the empirical probability operators at positive case
# weights. The physical row producer is the fitted categorical regression.
.np_iv_fd_operator <- function(geometry,S,P,initial=NULL,q=NULL,starting=NULL) {
  a <- geometry
  n <- a$n
  if (is.null(q)) q <- rep.int(1,n)
  stopifnot(length(q)==n,all(is.finite(q)),all(q>0))
  g <- a$metric(q)
  mass <- drop(a$by.group(q))
  act <- .np_iv_ad_action
  weighted <- function(K) {
    force(K)
    if (!is.null(K[["case.rows"]])) {
      if (any(q!=1)) stop("Rebuild the local polynomial stage at the requested case weights")
      fun <- function(v,t=FALSE) act(K,v,t)
      attr(fun,"case.rows") <- K$case.rows
      return(fun)
    }
    normal <- drop(act(K,q))
    if (any(!is.finite(normal)) || any(normal<=0))
      stop("Unresolved direct IV probability row",call.=FALSE)
    function(v,t=FALSE) if (t) q*act(K,v/normal,TRUE) else act(K,v*q)/normal
  }
  U <- weighted(S)
  V <- if (is.null(starting)) weighted(P)
  W <- if (!is.null(initial)) weighted(initial)
  T <- function(v,t=FALSE) {
    u <- a$by.group(if(t)v else q*v)/mass
    if (t) q*u[a$group,,drop=FALSE] else u[a$group,,drop=FALSE]
  }
  M <- function(v,t=FALSE) v-T(v,t)
  J <- a$J
  N <- function(v,t=FALSE) if (t) J(M(v,TRUE),TRUE) else M(J(v))
  B <- function(v,t=FALSE) if (t) N(U(v,TRUE),TRUE) else U(N(v))
  C <- function(v,t=FALSE) if (t) q*B(v/g) else B(q*v,TRUE)/g
  initial.map <- function(v,t=FALSE) {
    if (!is.null(starting))
      return(matrix(0,if (t) n else a$m,ncol(v)))
    if (t) {
      u <- a$pilot(v,TRUE)
      if (!a$ordered) u <- M(u,TRUE)
      u <- V(u,TRUE)
      if (is.null(W)) u else W(u,TRUE)
    } else {
      u <- V(if (is.null(W)) v else W(v))
      a$pilot(if (a$ordered) u else M(u))
    }
  }
  rhs <- function(v,t=FALSE) if (t) M(U(v,TRUE),TRUE) else U(M(v))
  # Bound the absolute mass in each direction, including signed LP
  # rows. Centering on X is an orthogonal projection in this metric.
  col.mass <- numeric(n)
  row.mass <- 0
  for (i in .np_iv_chunks(seq_len(n),.np_iv_mf_width(n))) {
    H <- S$rows(i)
    if (is.null(S[["case.rows"]])) {
      H <- sweep(H,2L,q,"*")
      H <- H/rowSums(H)
    }
    row.mass <- max(row.mass,rowSums(abs(H)))
    col.mass <- col.mass+drop(crossprod(abs(H),q[i]))
  }
  L <- row.mass*max(col.mass/q)
  if (a$ordered) {
    previous <- cumsum(drop(a$by.level(q)))
    sums <- previous-rep(c(0,cumsum(mass)[-a$kx]),each=a$k)
    p <- sums/rep(mass,each=a$k)
    L <- L*max(colSums(matrix(p*(1-p),nrow=a$k)))
  }
  if (!is.finite(L) || L<=0) stop("Unresolved direct IV edge scale",call.=FALSE)
  list(a=a,n=n,m=a$m,g=g,q=q,L=L,W=W,U=U,V=V,T=T,M=M,N=N,B=B,C=C,
       start=initial.map,starting=starting,rhs=rhs)
}

.np_iv_fd_system <- function(o,tk,value,step) {
  product <- function(v,t=FALSE) if (t) o$B(o$C(v,TRUE),TRUE) else o$C(o$B(v))
  solve.path <- function(v,t=FALSE) {
    if (!tk) {
      u <- 0*v
      for (k in seq_len(value)) u <- u+step*(v-product(u,t))
      return(u)
    }
    # Reuse the original-equation residual check of the IV solve.
    ans <- v
    op <- function(a) value*a+drop(product(matrix(a,ncol=1L),t))
    for (j in seq_len(ncol(v))) {
      target <- 32*.Machine$double.eps^.8*sqrt(sum(v[,j]^2))
      ans[,j] <- .np_iv_plot_solve(op,v[,j],target=target,shift=value)
    }
    ans
  }
  state <- function(y,offset=TRUE) {
    y <- .np_iv_rhs(y,o$n)
    p <- o$start(y)
    if (offset && !is.null(o$starting)) p <- p+o$starting
    b <- o$rhs(y)
    d <- p+solve.path(o$C(b-o$B(p)))
    f <- o$T(y)+o$N(d)
    list(y=y,b=b,p=p,d=d,f=f,e=o$a$report(f))
  }
  back <- function(v,effect=TRUE) {
    v <- .np_iv_rhs(v,o$n)
    if (effect) v <- o$a$report(v,TRUE)
    u <- o$N(v,TRUE)
    r <- o$C(solve.path(u,TRUE),TRUE)
    o$T(v,TRUE)+o$rhs(r,TRUE)+o$start(u-o$B(r,TRUE),TRUE)
  }
  list(tk=tk,value=value,step=step,state=state,back=back,solve=solve.path)
}

# Differentiate at unit case masses, with selected physical regularization,
# kernel values, support, and pilot prescription fixed. Include the adjoint
# metric and the estimated anchor in both conditional and unconditional fits.
.np_iv_fd_score <- function(o,sys,s,i,checkpoints=NULL) {
  stopifnot(ncol(s$y)==1L,all(o$q==1))
  a <- o$a
  unit <- matrix(as.double(seq_len(o$n)==i),ncol=1L)
  differential <- function(K) {
    force(K)
    factory <- attr(K,"case.rows",exact=TRUE)
    if (!is.null(factory)) {
      D <- factory(i)
      return(function(v,t=FALSE) .np_iv_ad_action(D,v,t))
    }
    h <- K(unit)
    function(v,t=FALSE) {
      if (t) return(unit*sum(h*v)-K(h*v,TRUE))
      h*(v[i]-K(v))
    }
  }
  T <- differential(o$T)
  S <- differential(o$U)
  N <- function(d) -T(a$J(d))
  B <- function(d) S(o$N(d))+o$U(N(d))
  dg <- a$metric(unit)
  C <- function(r) {
    da <- S(r,TRUE)
    adj <- o$M(da,TRUE)-T(o$U(r,TRUE),TRUE)
    (a$J(adj,TRUE)+o$B(unit*r[i],TRUE)-dg*o$C(r))/o$g
  }
  y <- s$y
  db <- if (is.null(o$initial)) S(o$M(y))-o$U(T(y)) else
    differential(o$initial)(o$M(y))-o$initial(T(y))
  dp <- 0*s$p
  if (is.null(o$starting)) {
    u <- if (is.null(o$W)) y else o$W(y)
    dv <- differential(o$V)(u)
    if (!is.null(o$W)) dv <- dv+o$V(differential(o$W)(y))
    dp <- a$pilot(if (a$ordered) dv else o$M(dv)-T(o$V(u)))
  }
  if (sys$tk) {
    dd <- sys$solve(C(s$b-o$B(s$d))+o$C(db-B(s$d))+sys$value*dp)
  } else {
    d <- s$p
    dd <- dp
    # Only the iteration count differs across the LF selection grid.
    # Carry the derivative's own residual recurrence through each prefix.
    steps <- if (is.null(checkpoints)) sys$value else checkpoints
    last <- 0L
    if (!is.null(checkpoints)) scores <- vector("list",length(steps))
    for (j in seq_along(steps)) {
      for (k in seq_len(steps[j]-last)) {
        r <- s$b-o$B(d)
        dd <- dd+sys$step*(C(r)+o$C(db-B(d)-o$B(dd)))
        d <- d+sys$step*o$C(r)
      }
      last <- steps[j]
      if (!is.null(checkpoints)) scores[[j]] <- dd
    }
    if (!is.null(checkpoints)) return(do.call(cbind,scores))
  }
  df <- T(y)+N(s$d)+o$N(dd)
  list(d=dd,f=df,e=a$report(df))
}

.np_iv_fd_frame <- function(z,x,key="z") {
  z <- .np_iv_predictor_frame(z,key)
  if (is.null(x)) z else data.frame(z,.np_iv_predictor_frame(x,"x"))
}

.np_iv_fd_query <- function(z,at) {
  if (!(z %~% at) || anyNA(at) || !nrow(at) ||
      !all(vapply(seq_along(z),function(j) identical(levels(z[[j]]),levels(at[[j]])),logical(1L))))
    stop("Use complete finite IV coordinates with the original factor levels and order",call.=FALSE)
  index <- match(.np_iv_profile_keys(at),.np_iv_profile_keys(z))
  if (anyNA(index)) stop("Direct IV evaluation requires an observed structural profile",call.=FALSE)
  index
}

.np_iv_fd_start <- function(a,values) {
  if (is.null(values)) return(NULL)
  if (!is.numeric(values) || !is.null(dim(values)) || length(values)!=a$n ||
      any(!is.finite(values)) || any(values!=values[a$reps[a$position]]))
    stop("Supply one finite direct contrast per row, constant within structural profiles",call.=FALSE)
  first <- a$reps[a$first]
  if (a$ordered) {
    if (any(values[first]!=values[a$reps[a$first+1L]]))
      stop("The first two ordered rows within each stratum must represent the same edge",call.=FALSE)
    values[a$reps[-a$first]]
  } else {
    if (any(values[first]!=0)) stop("A supplied nominal contrast must be zero at the reference",call.=FALSE)
    values[a$reps]
  }
}

.np_iv_fd_build <- function(s) {
  d <- s$design
  z <- .np_iv_fd_frame(d$z,d$x)
  w <- .np_iv_fd_frame(d$w,d$x,"w")
  a <- .np_iv_fd_geometry(z[[1L]],d$x)
  stage <- function(b,x) if (!is.null(b)) .np_iv_local_rows(x,x,b,0L,seq_len(a$n))
  p <- s$path
  o <- .np_iv_fd_operator(a,stage(p$residual.w,w),stage(p$E.y.z,z),
    if (s$controls$start.from=="EEywz") stage(p$E.y.w,w),
    starting=.np_iv_fd_start(a,s$controls$starting.values))
  if (!s$controls$smooth.residuals) {
    A <- stage(p$E.y.w,w)
    initial <- function(v,t=FALSE) .np_iv_ad_action(A,v,t)
    attr(initial,"case.rows") <- A[["case.rows"]]
    o$initial <- initial
    o$rhs <- function(v,t=FALSE) if (t) o$M(initial(v,TRUE),TRUE) else initial(o$M(v))
  }
  o
}

.np_iv_fd_calibrate <- function(record,spec,nmulti,seed) {
  d <- record$design
  z <- .np_iv_fd_frame(d$z,d$x)
  w <- .np_iv_fd_frame(d$w,d$x,"w")
  y <- as.numeric(record$response)
  if (anyNA(w) || anyNA(z) || any(!is.finite(y)))
    stop("Direct finite IV requires complete observations",call.=FALSE)
  a <- .np_iv_fd_geometry(z[[1L]],d$x)
  v <- .np_iv_fd_start(a,record$controls$starting.values)
  previous <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(previous),add=TRUE)
  .np_rng_scope_seed(previous,seed)
  stage <- function(x,r,label,role="w") {
    .np_progress_iv_set_object(label=label)
    opt <- .np_iv_deriv_stage_args(spec,x,role)
    dots <- record$dots
    if (identical(opt$regtype,"lp") && any(opt$degree>1L) &&
        !"bernstein.basis" %in% names(dots)) opt$bernstein.basis <- TRUE
    # Only the W stage may have continuous coordinates in this inverse.
    # Preserve bandwidth type and all categorical controls at every stage.
    if (role=="z" && any(vapply(w,is.numeric,logical(1L))))
      dots <- dots[setdiff(names(dots),c("ckertype","ckerorder","ckerbound","ckerlb","ckerub",
                                         "basis","bernstein.basis"))]
    args <- c(list(xdat=x,ydat=drop(r),nmulti=nmulti),opt,dots)
    b <- .np_progress_with_legacy_suppressed(do.call(npregbw,args))
    if (!is.null(dots[["bwtype"]]) && !identical(b$type,
        match.arg(dots$bwtype,c("fixed","generalized_nn","adaptive_nn"))))
      stop("Direct IV bandwidth selection changed the requested bandwidth type",call.=FALSE)
    b
  }
  initial <- stage(w,y,"E[y|w,x]")
  predict.stage <- function(b,x,r) .np_iv_ad_checked(.np_iv_ad_comm(),{
    H <- .np_iv_local_rows(x,x,b,0L,seq_len(nrow(x)))
    drop(.np_iv_ad_action(H,r))
  })
  pilot <- NULL
  if (is.null(v)) {
    q <- if (record$controls$start.from=="EEywz") predict.stage(initial,w,y) else y
    pilot <- stage(z,q,"Initial IV effects","z")
    f <- predict.stage(pilot,z,q)
  } else f <- drop(a$J(matrix(v,ncol=1L)))
  y0 <- stats::ave(y,a$group,FUN=mean)
  phi <- y0+f-stats::ave(f,a$group,FUN=mean)
  residual <- stage(w,if(record$controls$smooth.residuals)y-phi else phi,"IV residual")
  record$finite <- list(version=1L,effect=if(a$ordered)"adjacent" else "reference")
  record$finite$support <- .np_iv_effect_support(list(design=d,effects=.np_iv_effect_schema(d)))
  .np_iv_ad_calibration(record,"npregivderiv",spec,nmulti,z,w,
    list(E.y.w=initial,E.y.z=pilot,residual.w=residual))
}

.np_iv_fd_select <- function(s,o,grid) {
  k <- length(grid$grid)
  tk <- grid$method=="tikhonov"
  grid$index <- 1L
  grid$compared <- k>1L
  if (k>1L) {
    comm <- .np_iv_ad_comm()
    systems <- lapply(grid$grid,function(a) .np_iv_fd_system(o,tk,a,grid$step))
    states <- .np_iv_ad_checked(comm,lapply(systems,function(sys) sys$state(s$response)))
    # Local regression work sees a single rank. Partition before entering it.
    donors <- .np_iv_ad_own(o$n,comm)
    part <- .np_iv_ad_checked(comm,{
      visits <- integer(o$n)
      sums <- matrix(0,o$m,k)
      gram <- matrix(0,k,k)
      for (i in donors) {
        visits[i] <- 1L
        scores <- if (!tk)
          .np_iv_fd_score(o,systems[[k]],states[[k]],i,grid$grid) else
          do.call(cbind,lapply(seq_len(k),function(j)
            .np_iv_fd_score(o,systems[[j]],states[[j]],i)$d))
        sums <- sums+scores
        gram <- gram+as.matrix(stats::dist(t(scores*sqrt(o$g))))^2
        .np_iv_hat_pulse()
      }
      list(sums=sums,visited=visits,gram=gram)
    })
    result <- lapply(part,.np_iv_ad_sum,comm=comm)
    grid$case.unit <- max(abs(s$response),abs(states[[1L]]$p))
    grid$case.sum <- .np_iv_ad_case_check(result,grid$case.unit)
    estimates <- do.call(cbind,lapply(states,function(a)a$d))
    gap <- as.matrix(stats::dist(t(estimates*sqrt(o$g/o$n))))
    noise <- sqrt(result$gram/o$n)
    bound <- noise
    if (tk) {
      floor <- sqrt(c(0,cumsum(noise[cbind(seq_len(k-1L),2:k)]^2)))
      bound <- pmax(noise,matrix(floor,k,k,byrow=TRUE))
    }
    ok <- gap<=2*bound
    ok[lower.tri(ok,diag=TRUE)] <- TRUE
    grid$index <- which(rowSums(ok)==k)[1L]
    grid$gap <- gap
    grid$noise <- noise
    grid$bound <- bound
  }
  grid$value <- grid$grid[grid$index]
  grid$exhausted <- grid$rule=="adaptive" && grid$index==k
  grid
}

.np_iv_fd_selected <- function(o,s) {
  a <- s$selection
  .np_iv_fd_system(o,a$method=="tikhonov",a$value,a$step)
}

.np_iv_fd_hat <- function(s,z,at,order) {
  if (order>1L) stop("A direct categorical effect has order one",call.=FALSE)
  i <- .np_iv_fd_query(z,at)
  o <- .np_iv_fd_build(s)
  model <- .np_iv_fd_selected(o,s)
  target <- if (order) "e" else "f"
  act <- function(y,offset=FALSE) {
    out <- model$state(y,offset)[[target]][i,,drop=FALSE]
    dimnames(out) <- list(NULL,colnames(y))
    out
  }
  back <- function(v) {
    # Combine repeated targets before applying the training transpose.
    v <- .np_iv_rhs(v,length(i))
    input <- matrix(0,o$n,ncol(v))
    input[unique(i),] <- rowsum(v,i,reorder=FALSE)
    model$back(input,order==1L)
  }
  structure(list(apply=function(y) .np_iv_ad_local(act(y)),
    transpose=function(v) .np_iv_ad_local(back(v)),
    offset=function() if (is.null(s$controls$starting.values))
      numeric(length(i)) else .np_iv_ad_local(as.numeric(act(numeric(o$n),TRUE))),
    n=o$n,m=length(i),family=s$family),class="npivoperator")
}

.np_iv_fd_fit <- function(s,call,flags,ptm,o,cases) {
  if (is.null(o)) o <- .np_iv_fd_build(s)
  z <- .np_iv_fd_frame(s$design$z,s$design$x)
  w <- .np_iv_fd_frame(s$design$w,s$design$x,"w")
  zz <- if (is.null(s$grid$zeval)) s$design$z else s$grid$zeval
  xx <- if (is.null(s$grid$xeval)) s$design$x else s$grid$xeval
  if (!is.null(xx) && (NROW(zz)!=NROW(xx) || is.null(s$design$x)))
    stop("Provide corresponding exogenous IV evaluation rows",call.=FALSE)
  at <- .np_iv_fd_frame(zz,xx)
  i <- .np_iv_fd_query(z,at)
  model <- .np_iv_fd_selected(o,s)
  state <- model$state(s$response)
  f0 <- o$T(state$y)+o$N(state$p)
  a <- s$selection
  res <- list(phi=as.numeric(state$f),phi.prime=as.numeric(state$e),
    starting.values.phi=as.numeric(f0),starting.values.phi.prime=as.numeric(o$a$report(f0)),
    method=a$method,selection=a,regularization=a$rule,call=call,
    y=s$response,z=z,w=w,x=if (!is.null(s$design$x)) as.data.frame(s$design$x),
    zeval=at,xeval=xx,weval=w,trainiseval=is.null(s$grid$zeval)&&is.null(s$grid$xeval),
    smoothing.spec=s$smoothing.spec,stage.specs=s$stage.specs,nmulti=s$nmulti,
    bw.E.y.w=s$path$E.y.w,bw.E.y.z=s$path$E.y.z,
    iv.path=s$path,bws=lapply(s$path,.np_iv_bw_payload),iv.record=unclass(s))
  if (model$tk) res$alpha <- a$value else res$num.iterations <- a$value
  if (isTRUE(flags$se)) {
    variance <- matrix(0,o$n,2L)
    for (j in cases) {
      score <- .np_iv_fd_score(o,model,state,j)
      variance <- variance+cbind(score$f,score$e)^2
      .np_iv_hat_pulse()
    }
    res$phi.se <- sqrt(unname(variance[,1L]))
    res$phi.prime.se <- sqrt(unname(variance[,2L]))
    res$se <- TRUE
  }
  if (!res$trainiseval) for (key in c("phi","phi.prime")) {
    res[[paste0(key,".eval")]] <- res[[key]][i]
    if (isTRUE(flags$se)) res[[paste0(key,".eval.se")]] <- res[[paste0(key,".se")]][i]
  }
  res[names(s$metadata)] <- s$metadata
  res$ptm <- proc.time()-ptm
  class(res) <- s$family
  res
}

# Choose a joint observed conditioning stratum, without combining modes
# from different cells. All structural levels must occur in that stratum.
.np_iv_fd_slice <- function(object,gradient) {
  d <- object$iv.record$design
  z <- as.data.frame(d$z)
  names(z) <- names(object$z)[1L]
  idx <- seq_len(nrow(z))
  xe <- fixed <- NULL
  if (!is.null(d$x)) {
    x <- as.data.frame(d$x)
    g <- .np_plot_exact_row_groups(x)$index
    idx <- which(g==which.max(tabulate(g)))
    xe <- x[rep.int(idx[1L],nlevels(z[[1L]])),,drop=FALSE]
    fixed <- as.list(xe[1L,,drop=FALSE])
  }
  i <- idx[match(levels(z[[1L]]),as.character(z[[1L]][idx]))]
  values <- if (gradient) object$phi.prime else object$phi
  list(training=z,variable=names(z)[1L],x=z[[1L]][i],y=values[i],
       fixed=fixed,effect=gradient,sites=list(z=z[i,,drop=FALSE],x=xe,
       variable=1L,partial=as.integer(gradient)))
}

.np_iv_fd_scores <- function(s) {
  comm <- .np_iv_ad_comm()
  z <- .np_iv_fd_frame(s$design$z,s$design$x)
  o <- .np_iv_ad_checked(comm,.np_iv_fd_build(s))
  sys <- .np_iv_fd_selected(o,s)
  state <- .np_iv_ad_checked(comm,sys$state(s$response))
  donors <- .np_iv_ad_own(o$n,comm)
  function(at,gradient=FALSE,training=FALSE,training.rows=NULL) {
    i <- .np_iv_fd_query(z,at)
    key <- if (gradient) "e" else "f"
    block <- .np_iv_ad_checked(comm,{
      A <- matrix(0,length(i),o$n)
      for (j in donors) {
        A[,j] <- .np_iv_fd_score(o,sys,state,j)[[key]][i]
        .np_iv_hat_pulse()
      }
      A
    })
    list(value=state[[key]][i],scores=.np_iv_ad_sum(block,comm))
  }
}

.np_iv_fd_plot_fit <- function(s,ze,xe,gradient) {
  z <- .np_iv_fd_frame(s$design$z,s$design$x)
  rows <- .np_iv_fd_query(z,.np_iv_fd_frame(ze,xe))
  o <- .np_iv_fd_build(s)
  state <- .np_iv_fd_selected(o,s)$state(s$response)
  list(phi=drop(state$f),estimate=if (gradient) state$e[rows] else state$f[rows])
}

.np_iv_fd_plot <- function(x,gradient,overlay,rug,graphics,supplied,output,neval) {
  if (!is.null(neval)) stop("A finite IV grid uses the declared structural levels",call.=FALSE)
  spec <- .np_iv_plot_spec(x,"npregivderiv",gradient,overlay,rug,graphics,keep.sites=TRUE)
  if (!length(supplied)) {
    result <- .np_iv_saved_slice(spec)
    if (output!="data") .np_iv_plot_render(spec)
    if (output=="plot") return(invisible(NULL))
    return(result)
  }
  if (identical(supplied$center,"bias-corrected"))
    stop("Direct categorical IV intervals require center = 'estimate'",call.=FALSE)
  if (identical(supplied$errors,"asymptotic"))
    return(.np_iv_asymptotic_bands(x,spec,supplied,graphics,output))
  .np_iv_effect_boot(x,spec,supplied,graphics,output)
}
