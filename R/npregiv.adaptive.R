# The evaluation and inference paths share a single row producer.
# Caching is bounded by a fixed number of entries, irrespective of n.
.np_iv_ad_rows <- function(n,m,rows) {
  force(rows)
  if (as.double(n)*m<=32768) {
    block <- rows(seq_len(m))
    rows <- function(i) block[i,,drop=FALSE]
  }
  list(n=n,m=m,rows=rows)
}

# A categorical smoother has one distinct row per evaluation profile.
# Keep all donor columns, including repeat counts, for the case derivative.
.np_iv_ad_profiles <- function(n,at,rows) {
  if (!npUseCategoricalCompress(0L,ncol(at)) || !all(vapply(at,is.factor,logical(1)))) return(NULL)
  groups <- .np_plot_exact_row_groups(at)
  k <- length(groups$first)
  if (k>=nrow(at) || k>min(192L,n%/%2L)) return(NULL)
  B <- rows(groups$first)
  index <- groups$index
  Q <- qr.Q(qr(t(B),LAPACK=TRUE))
  L <- B%*%Q
  count <- tabulate(index,nbins=k)
  error <- sqrt(sum(count*rowSums((B-tcrossprod(L,Q))^2)))
  size <- sqrt(sum(count*rowSums(B^2)))
  list(n=n,m=nrow(at),rows=function(i) B[index[i],,drop=FALSE],
       Q=Q,L=L[index,,drop=FALSE],error=error,size=size)
}

.np_iv_ad_columns <- function(H,cases) {
  if (!is.null(H$L) && H$error<=1e-14*H$size)
    return(tcrossprod(H$L,H$Q[cases,,drop=FALSE]))
  out <- matrix(0,H$m,length(cases))
  for (i in .np_iv_chunks(seq_len(H$m),.np_iv_mf_width(H$n)))
    out[i,] <- H$rows(i)[,cases,drop=FALSE]
  out
}

.np_iv_ad_marginal <- function(z,at,h,dots,center.kernel=FALSE) {
  n <- length(z)
  m <- length(at)
  x <- data.frame(z=z)
  e <- data.frame(z=at)
  marginal <- function(op)
    as.numeric(npksum(txdat=x,exdat=e,bws=h,operator=op,bandwidth.divide=TRUE,
                      ukertype="liracine",okertype="liracine")$ksum)/n
  f <- marginal("normal")
  opts <- .np_iv_deriv_adjoint_dots(dots)
  # Historical records used the Gaussian CDF with all integrated kernels.
  # A new nondefault kernel supplies its own centering term on each tile.
  same <- center.kernel || .np_iv_default_marginal(opts)
  if (!center.kernel) Fz <- marginal("integral")
  kernel <- function(i,options) {
    u <- do.call(npksum,c(list(txdat=x,exdat=e[i,,drop=FALSE],bws=h,
      operator="integral",return.kernel.weights=TRUE,bandwidth.divide=TRUE,
      .np.internal.bandwidth.divide.weights=TRUE,ukertype="liracine",okertype="liracine"),options))
    t(matrix(u$kw,n,length(i)))
  }
  den <- n*NZD(f)
  H <- .np_iv_ad_rows(n,m,function(i) {
    K <- kernel(i,opts)
    center <- if (center.kernel) rowMeans(K) else Fz[i]
    (center-K)/den[i]
  })
  if (identical(z,at)) H <- .np_iv_ad_project(H,x,h)
  H$panel <- function(cases) {
    if (any(f==.Machine$double.eps)) stop("IV density is on its numerical floor")
    J <- .np_iv_ad_columns(H,cases)
    w <- stats::dnorm(outer(at,z[cases],"-")/h)/(h*den)
    w[f<.Machine$double.eps,] <- 1/n
    if (!same) {
      D <- .np_iv_ad_rows(n,m,function(i)(kernel(i,list())-Fz[i])/den[i])
      extra <- .np_iv_ad_columns(D,cases)
    }
    function(v,value=drop(.np_iv_ad_action(H,v))) {
      direct <- if (same) sweep(J,2L,v[cases]-mean(v),"*") else
        sweep(J,2L,v[cases],"*")+extra*mean(v)
      direct-w*value
    }
  }
  H
}

# Differentiate the actual regression rows. A sufficiently wide Gaussian
# window can select the global fit. The nominal finite-h kernel then gives
# different weights even when the primal residual is small.
.np_iv_ad_scalar <- function(x,at,p,g,make,positive,actions.only=FALSE) {
  n <- length(x)
  m <- length(at)
  stage <- function(order) {
    h <- .np_iv_ad_rows(n,m,make(order))
    if (identical(x,at)) .np_iv_ad_project(h,data.frame(x)) else h
  }
  # A direct pilot is a first derivative. Its affine actions use
  # only the requested row. Selection and SE work still use all rows.
  if (actions.only && g) return(stage(1L))
  L <- stage(0L)
  # Frozen level actions need no case-weight derivative. Keep the same
  # level producer, ridge choices and projection as the score path.
  if (actions.only) return(L)
  if (p || g) G <- stage(1L)
  # In one dimension the fitted p-th order polynomial at a donor is
  # exactly its finite Taylor expansion around the evaluation coordinate.
  # Retain derivative rows from the very same native regression owner.
  if (p>=2L) higher <- lapply(2:p,stage)
  H <- if (g) G else L
  if (!g && p==1L)
    H$contract <- function(left,inputs) {
      if (!is.null(positive())) return(NULL)
      .np_iv_ad_contract(L,G,x,left,inputs)
    }
  H$panel <- function(cases) {
    a <- .np_iv_ad_columns(L,cases)
    if (g) b <- .np_iv_ad_columns(G,cases)
    if (p) diff <- outer(at,x[cases],function(u,v) v-u)
    ridge <- positive()
    function(v) {
      residual <- rep(v[cases],each=m)-drop(.np_iv_ad_action(L,v))
      if (p || g) slope <- drop(.np_iv_ad_action(G,v))
      if (p) residual <- residual-diff*slope
      if (p>=2L) {
        term <- diff
        for (k in 2:p) {
          term <- term*diff/k
          residual <- residual-term*drop(.np_iv_ad_action(higher[[k-1L]],v))
        }
      }
      ans <- if (g) b*residual else a*residual
      if (g && !p) ans <- ans-a*slope
      if (!is.null(ridge)) ans[ridge$i,] <- ridge$score(v,g,cases)
      ans
    }
  }
  H
}

# Level GLP uses an additive ridge and blends the fitted level with a
# local constant. The slope is unblended. Differentiate at the selected
# ridge with empirical weights normalized to sum to n.
.np_iv_ad_level_ridge <- function(info) {
  force(info)
  X <- info$X
  n <- nrow(X)
  piece <- function(j) {
    k <- drop(info$kernel(info$i[j]))
    B <- info$inverse[,,j] %*% t(X*k)
    list(B=B,mu=k/NZD(info$mass[j]))
  }
  # Keep a bounded set of exceptional rows or regenerate one at a time.
  idx <- seq_along(info$i)
  saved <- if (length(idx)*as.double(n)<=32768) lapply(idx,piece)
  score <- function(v,g,cases) {
    out <- matrix(0,length(idx),length(cases))
    for (j in idx) {
      a <- if (is.null(saved)) piece(j) else saved[[j]]
      e <- if (g) info$gradient[j,] else info$level[j,]
      beta <- a$B %*% v
      d <- drop(e %*% a$B)*(v-drop(X%*%beta))
      if (!g) {
        share <- min(1,info$lambda[j])
        # Below the NZD floor the local constant denominator is fixed.
        mu <- if (abs(info$mass[j])<.Machine$double.eps) 0 else sum(a$mu*v)
        d <- (1-share)*d+share*a$mu*(v-mu)
      }
      # The denominator of the empirical measure affects every donor.
      out[j,] <- d[cases]-mean(d)
    }
    out
  }
  list(i=info$i,score=score)
}

# The native direct LL projection uses raw coordinates for the ridge.
# Its intercept receives a local-constant correction. Differentiate the
# scale of lambda at fixed step count, just as in the ranked LP owner.
.np_iv_ad_ridge <- function(x,at,h,r,make) {
  idx <- which(r>0)
  if (!length(idx)) return(NULL)
  n <- length(x)
  X <- cbind(1,x)
  pieces <- lapply(idx,function(i) {
    k <- stats::dnorm((x-at[i])/h)/h
    G <- crossprod(X,X*k)
    a <- which.max(diag(G))
    f <- r[i]/G[a,a]
    if (!is.finite(f) || abs(n*f-round(n*f))>1e-7 || n*f<0.5)
      stop("IV could not recover the native local-linear ridge scale")
    inv <- solve(G+diag(r[i],2L))
    # Store only local coefficients. Recreate each kernel column on demand.
    mu <- k/sum(k)
    B <- inv%*%rbind(k+r[i]*mu,x*k)
    for (g in 0:1) {
      e <- if (g) c(0,1) else c(1,at[i])
      if (!.np_iv_if_match(drop(e%*%B),drop(make(g)(i))))
        stop("IV could not reproduce the native local-linear ridge row")
    }
    list(inv=inv,column=a,fraction=f)
  })
  score <- function(v,g,cases) {
    D <- matrix(0,length(idx),length(cases))
    for (j in seq_along(idx)) {
      i <- idx[j]
      a <- pieces[[j]]
      k <- stats::dnorm((x-at[i])/h)/h
      rhs <- drop(crossprod(X,k*v))
      mu <- rhs[1L]/sum(k)
      rhs[1L] <- rhs[1L]+r[i]*mu
      beta <- drop(a$inv%*%rhs)
      dual <- drop(a$inv%*%(if (g) c(0,1) else c(1,at[i])))
      U <- X[cases,,drop=FALSE]
      dl <- a$fraction*k[cases]*U[,a$column]^2
      D[j,] <- k[cases]*drop(U%*%dual)*(v[cases]-drop(U%*%beta))+
        r[i]*dual[1L]*k[cases]*(v[cases]-mu)/sum(k)+dl*(dual[1L]*mu-sum(dual*beta))
    }
    D
  }
  list(i=idx,score=score)
}

# Match npreghat's fitted Gaussian projection. A fixed bandwidth can
# pool all coordinates, or just a subset. Recover that decision from the
# same fitted tile instead of guessing it from the nominal bandwidth.
.np_iv_ad_direct_kernel <- function(x,at,bw) {
  if (ncol(x)<2L || !.np_regression_precision_scope(bw)) return(NULL)
  cap <- .np_plot_lsq_gradient_projection(bw,x,numeric(nrow(x)),at,
    gradient.order=rep.int(1L,bw$ncon),capture.gradient=TRUE,
    capture.mean.only=TRUE,training=FALSE)
  if (isTRUE(cap$fit.projection[[3L]]))
    return(matrix(1,nrow(at),nrow(x)))
  geometry <- .np_plot_lsq_gate_geometry(bw,x,at,max.bytes=.Machine$double.xmax)
  attr(geometry,".np.fit.gate") <- cap$gate
  t(.np_plot_lsq_gate_weights(bw,geometry,seq_len(nrow(at)),training=FALSE,
                              max.bytes=.Machine$double.xmax))
}

.np_iv_ad_regression <- function(s,actions.only=FALSE) {
  direct <- s$family=="npregivderiv"
  deg <- s$smoothing$degree
  ranked <- .np_iv_ranked(s)
  if (ranked) owner <- .np_iv_rank_owner(max(deg))
  function(x,at,h,g,role) {
    force(x); force(at); force(h); force(g)
    names(at) <- names(x)
    n <- nrow(x)
    m <- nrow(at)
    nc <- sum(vapply(x,is.numeric,logical(1)))
    local.degree <- if (is.null(s$smoothing.spec[["degrees"]])) deg else
      .np_iv_stage_degree(s$smoothing.spec,role,nc)
    dots <- s$dots
    if (!is.null(s[["stage.bounds"]]))
      dots <- .np_iv_bound_args(dots,s$stage.bounds[[role]])
    p <- if (nc) max(local.degree) else 0L
    r <- numeric(m)
    cache <- new.env(parent=emptyenv())
    # rows.only must pass the streamed-action branch. This call returns
    # the row closure and never asks the helper to materialize all rows.
    cache$remaining <- Inf
    make <- function(target) {
      force(target)
      ord <- if (direct) as.integer(target) else if (target<0L) 2L else as.integer(target>0L)
      var <- max(1L,abs(target))
      if (direct) return(function(i) {
        H <- unclass(npreghat(h,txdat=x,exdat=at[i,,drop=FALSE],s=if (ord) ord else NULL))
        ridge <- attr(H,"ridge.used",exact=TRUE)
        if (!is.null(ridge)) r[i] <<- ridge
        H
      })
      if (ranked) return(function(i)owner$get(x,at[i,,drop=FALSE],h,ord)$H)
      .np_iv_glp_stage(x,at,h,local.degree,ord,var,dots,cache,rows.only=TRUE,
                       certify.response=p==1L && ncol(x)==1L && nc==1L)
    }
    # A scalar polynomial's Taylor identity depends on the actual hat
    # rows, irrespective of kernel shape, support or a pooled large h.
    simple <- nc==1L && ncol(x)==1L && (p<=1L || direct)
    if (simple) {
      positive <- function() if (!direct && !is.null(cache$level.ridge)) {
        if (is.null(cache$level.score))
          cache$level.score <- .np_iv_ad_level_ridge(cache$level.ridge)
        cache$level.score
      } else if (direct && p && any(r>0)) {
        if (h$ckertype!="gaussian" || h$ckerorder!=2L || h$ckerbound!="none")
          stop("Cannot verify a positive IV ridge for this kernel and support",call.=FALSE)
        if (p>1L) {
          if (!isTRUE(h$bernstein.basis))
            stop("A positive direct polynomial ridge needs its fitted basis for inference")
          i <- which(r>0)
          rank <- .np_iv_rank_owner(p)
          function.score <- function(v,g,cases) {
            out <- matrix(0,length(i),length(cases))
            for (j in .np_iv_chunks(seq_along(i),.np_iv_mf_width(n))) {
              stage <- .np_iv_rank_score_stage(x,at[i[j],,drop=FALSE],h$bandwidth$x,p,rank)
              if (!.np_iv_if_match(stage$rows(g),make(g)(i[j])))
                stop("Direct IV could not verify the fitted polynomial ridge")
              out[j,] <- stage$score(v,g,cases)
            }
            out
          }
          return(list(i=i,score=function.score))
        }
        .np_iv_ad_ridge(x[[1L]],at[[1L]],h$bandwidth$x,r,make)
      }
      action <- actions.only && !length(setdiff(names(dots),c("bernstein.basis","basis"))) &&
        (if (!direct) !g && p==1L else
           (p==1L || (p==2L && isTRUE(h$bernstein.basis))) &&
           identical(h$type,"fixed") && identical(h$ckertype,"gaussian") &&
           isTRUE(h$ckerorder==2L) && identical(h$ckerbound,"none"))
      return(.np_iv_ad_scalar(x[[1L]],at[[1L]],p,g,make,positive,action))
    }
    H <- if (!nc && !g) .np_iv_ad_profiles(n,at,make(g))
    if (is.null(H)) H <- .np_iv_ad_rows(n,m,make(g))
    if (!p) {
      L <- if (g) .np_iv_ad_rows(n,m,make(0L)) else H
      H$panel <- function(cases) {
        a <- .np_iv_ad_columns(L,cases)
        if (g) b <- .np_iv_ad_columns(H,cases)
        function(v) {
          residual <- rep(v[cases],each=m)-drop(.np_iv_ad_action(L,v))
          if (g) b*residual-a*drop(.np_iv_ad_action(H,v)) else a*residual
        }
      }
      return(H)
    }
    build <- function(i) {
      e <- at[i,,drop=FALSE]
      # Perturbing positive case weights leaves the observed endpoints
      # unchanged. For selection use the exact recorded limits on this
      # stage only. The fitted bandwidth object retains its range policy.
      bh <- h
      if (direct && identical(h$ckerbound,"range")) bh$ckerbound <- "fixed"
      b <- if (direct) .np_iv_direct_stage(x,e,bh,g!=0L,K=.np_iv_ad_direct_kernel(x,e,bh)) else
        if (ranked) .np_iv_rank_score_stage(x,e,h,p,owner) else
          .np_iv_if_poly_stage(x,e,h,local.degree,dots)
      if (!.np_iv_if_match(b$rows(g),H$rows(i)))
        stop("IV uncertainty could not reproduce the fitted polynomial response weights",call.=FALSE)
      b
    }
    groups <- .np_iv_chunks(seq_len(m),.np_iv_mf_width(n))
    saved <- NULL
    H$panel <- function(cases) {
      if (is.null(saved) && n*as.double(m)<=32768) saved <<- lapply(groups,build)
      function(v) {
        ans <- matrix(0,m,length(cases))
        for (j in seq_along(groups)) {
          i <- groups[[j]]
          b <- if (is.null(saved)) build(i) else saved[[j]]
          ans[i,] <- b$score(v,g,cases)
        }
        ans
      }
    }
    H
  }
}

# A stage represents a row action, its transpose and a fixed-input
# derivative with respect to a panel of empirical case weights.
.np_iv_ad_action <- function(H, v, transpose=FALSE)
  .np_iv_mf_apply(H, as.matrix(v), transpose)

.np_iv_ad_project <- function(H,x=NULL,h=NULL) {
  if (!is.null(H$Q)) return(H)
  S <- .np_iv_mf_project(H,x,h)
  n <- S$n
  limit <- min(192L,n%/%2L)
  # Enrich the thin basis for unsampled directions as in the archived
  # control. Recheck the full residual. A failed certificate always leaves
  # the streamed operator available to the original solver.
  if (ncol(S$Q)>=limit || S$error<=1e-14*S$size) return(S)
  Q <- S$Q
  for (i in .np_iv_chunks(seq_len(n),32L)) {
    if (ncol(Q)>=limit) break
    M <- t(S$rows(i))
    R <- M-Q%*%crossprod(Q,M)
    R <- R-Q%*%crossprod(Q,R)
    f <- qr(R,LAPACK=TRUE)
    k <- min(limit-ncol(Q),sum(abs(diag(qr.R(f)))>16*.Machine$double.eps*max(sqrt(colSums(M^2)))))
    if (k>0L) {
      V <- qr.Q(f)[,seq_len(k),drop=FALSE]
      Q <- cbind(Q,qr.Q(qr(V-Q%*%crossprod(Q,V),LAPACK=TRUE)))
    }
  }
  S$Q <- Q
  S$L <- matrix(0,n,ncol(Q))
  err <- 0
  for (i in .np_iv_chunks(seq_len(n),.np_iv_mf_width(n))) {
    M <- S$rows(i)
    S$L[i,] <- M%*%Q
    err <- err+sum((M-tcrossprod(S$L[i,,drop=FALSE],Q))^2)
  }
  S$error <- sqrt(err)
  S
}

.np_iv_ad_integral <- function(z,at=NULL) {
  integrate <- if (is.null(at)) .np_iv_integrator(z) else .np_iv_grid_integrator(z,at)
  if (!anyDuplicated(z)) return(integrate)
  # Projected rows at the same structural knot can differ in their last
  # bits. The discrete integral and its transpose use the first ordinate.
  # User-provided slopes must pass the original exact check separately.
  first <- match(z,z)
  function(rhs,transpose=FALSE) {
    if (transpose) return(integrate(rhs,TRUE))
    canonical <- rhs[first,,drop=FALSE]
    if (any(abs(rhs-canonical)>1e-8*(1+abs(canonical))))
      stop("The fitted IV slope is inconsistent at repeated structural coordinates")
    integrate(canonical)
  }
}

.np_iv_ad_build <- function(s,actions.only=FALSE) {
  d <- s$family == "npregivderiv"
  roles <- s$design
  augment <- function(x) if (is.null(roles$x)) as.data.frame(x) else data.frame(x,roles$x)
  z <- augment(roles$z)
  w <- augment(roles$w)
  n <- nrow(z)
  k <- s$controls
  h <- s$path
  initial <- if (d) h$E.y.w else h$bw.E.y.w
  residual <- if (d) h$residual.w else h$bw.resid.w[1L,]
  reverse <- if (d) h$marginal else h$bw.resid.fitted.w.z[1L,]
  pilot <- if (d) h$E.y.z else h$bw.E.y.z
  local <- s[["regression.stages",exact=TRUE]]
  if (is.null(local)) {
    owner <- .np_iv_ad_regression(s,actions.only)
    op <- function(x,at,h,g,role,index=NULL) owner(x,at,h,g,role)
  } else {
    initial <- local$initial
    pilot <- local$pilot
    residual <- local$residual
    reverse <- local$reverse
    op <- function(x,at,h,g,role,index=NULL) .np_iv_local_rows(x,at,h,g,index)
  }
  fixed <- k$starting.values
  nested <- is.null(fixed) && k$start.from=="EEywz"
  training <- seq_len(n)
  P <- function(at,g,index=NULL) op(z,at,pilot,g,"z",index)
  marginal <- if (d && !is.null(local)) list() else s$dots
  if (d && !is.null(s[["stage.bounds"]]))
    marginal <- .np_iv_bound_args(marginal,s$stage.bounds$z)
  centered <- identical(s[["marginal.spec"]][["centering"]],"integrated-row")
  C <- if (d) function(at,g,index=NULL)
    .np_iv_ad_marginal(z[[1L]],at[[1L]],reverse,marginal,centered) else
    function(at,g,index=NULL) op(z,at,reverse,g,"z",index)
  A <- .np_iv_ad_project(op(w,w,residual,0L,"w",training))
  initial.stage <- function() op(w,w,initial,0L,"w",training)
  S <- if (nested || !k$smooth.residuals) initial.stage()
  U <- if (is.null(fixed)) P(z,as.integer(d),training)
  V <- .np_iv_ad_project(C(z,as.integer(d),training))
  if (d && !is.null(fixed)) .np_quadrature_values(fixed,.np_quadrature_prepare(z[[1L]]))
  J <- if (d) .np_iv_ad_integral(z[[1L]]) else function(v,transpose=FALSE) v
  AJ <- if (d) .np_iv_ad_project(list(n=n,m=n,rows=function(i)t(J(t(A$rows(i)),TRUE)))) else A
  # AJ C can have much lower rank than C. Project the product in
  # instrument space. Bound both omitted AJ directions and the final QR.
  joint <- NULL
  if (AJ$error<=1e-14*AJ$size && V$error>1e-14*V$size) {
    R <- .np_iv_mf_apply(V,AJ$Q,TRUE,TRUE)
    Q <- qr.Q(qr(R,LAPACK=TRUE))
    small <- crossprod(Q,R)
    loss <- AJ$error*V$size+norm(AJ$L,"F")*norm(R-Q%*%small,"F")
    joint <- list(U=tcrossprod(AJ$L,small),Q=Q,error=loss,CL=.np_iv_mf_apply(V,AJ$L,FALSE,TRUE))
  }
  list(z=z,n=n,d=d,A=A,S=S,C=V,P=U,J=J,AJ=AJ,joint=joint,pilot=P,reverse=C,
       nested=nested,matched=k$smooth.residuals,fixed=fixed,initial=initial.stage)
}

.np_iv_ad_inputs <- function(o,y,offset=FALSE) {
  act <- .np_iv_ad_action
  y <- .np_iv_rhs(y,o$n)
  a <- if (is.null(o$S)) NULL else act(o$S,y)
  parent <- if (o$nested) a else y
  if (is.null(o$fixed)) m <- act(o$P,parent) else {
    m <- matrix(0,o$n,ncol(y))
    if (offset) m <- m + o$fixed
  }
  level <- o$J(m)
  if (o$d) level <- level + .np_iv_repeat_mean(y)
  r <- if (o$matched) act(o$A,y-level) else a-act(o$A,level)
  list(y=y,parent=parent,m=m,r=r)
}

# F maps an instrument-space discrepancy to a cumulative correction.
# LF is a finite polynomial. TK is the resolvent at the supplied shift.
.np_iv_ad_filter <- function(o,tk,param,step) {
  force(param)
  force(step)
  if (tk) {
    sys <- .np_iv_mf_system(o$AJ,o$C,param,product=o$joint)
    return(function(rhs,transpose=FALSE) .np_iv_mf_solve(sys,rhs,transpose))
  }
  function(rhs,transpose=FALSE) {
    x <- .np_iv_rhs(rhs,o$n)
    out <- x*0
    for (j in seq_len(param)) {
      if (j>1L) x <- x-step*.np_iv_ad_product(o,x,transpose)
      out <- out+step*x
      if (j%%16L==0L) .np_iv_hat_pulse()
    }
    out
  }
}

.np_iv_ad_product <- function(o,x,transpose=FALSE) {
  act <- .np_iv_ad_action
  B <- o$joint
  if (!is.null(B) && B$error<=1e-14*o$AJ$size*o$C$size)
    return(if (transpose) B$Q%*%crossprod(B$U,x) else B$U%*%crossprod(B$Q,x))
  if (transpose) act(o$C,o$J(act(o$A,x,TRUE),TRUE),TRUE) else act(o$A,o$J(act(o$C,x)))
}

.np_iv_ad_path <- function(o,y,tk,param,step) {
  inputs <- .np_iv_ad_inputs(o,y,TRUE)
  q <- inputs$m
  u <- q*0
  states <- vector("list",length(param))
  .np_iv_hat_pulse(if (tk) "IV penalties" else "IV iterations",total=if (tk) length(param) else max(param))
  last <- 0L
  for (j in seq_along(param)) {
    if (tk) {
      filter <- .np_iv_ad_filter(o,TRUE,param[j],step)
      u <- filter(inputs$r)
    } else {
      filter <- NULL
      for (i in seq_len(param[j]-last)) {
        u <- u+step*(inputs$r-.np_iv_ad_product(o,u))
        if (i%%16L==0L) .np_iv_hat_pulse(done=last+i)
      }
      last <- param[j]
    }
    q <- inputs$m+.np_iv_ad_action(o$C,u)
    if (any(!is.finite(q))) stop("IV regularization produced a non-finite estimate",call.=FALSE)
    states[[j]] <- list(u=u,q=q,filter=filter)
    .np_iv_hat_pulse(done=if (tk) j else param[j])
  }
  list(inputs=inputs,states=states,tk=tk,step=step,param=param,
       estimates=do.call(cbind,lapply(states,function(b)b$q)))
}

# Differentiate u, keeping the pilot, both smoothers and the direct
# centering term in the same empirical measure. The derivative of a
# fixed supplied pilot is zero. No response-only covariance shortcut.
.np_iv_ad_panel <- function(o,path,cases,output=NULL) {
  act <- .np_iv_ad_action
  inp <- path$inputs
  y <- drop(inp$y)
  b <- length(cases)
  zero <- matrix(0,o$n,b)
  panel <- function(h) if (!is.null(h)) h$panel(cases)
  ds <- panel(o$S)
  da <- panel(o$A)
  dc <- panel(o$C)
  dsY <- if (!is.null(ds)) ds(y)
  pilot <- function(H) {
    dm <- panel(H)(drop(inp$parent))
    if (o$nested) dm <- dm+act(H,dsY)
    dm
  }
  dm <- if (is.null(o$fixed)) pilot(o$P) else zero
  if (is.null(output) && !is.null(path$thin)) return(path$thin(da,dc,dm,cases))
  correction <- function(q,dq) {
    level <- drop(o$J(q))
    dlevel <- o$J(dq)
    if (o$d) {
      level <- level+mean(y)
      dlevel <- sweep(dlevel,2L,(y-level)[cases]/o$n,"+")
    }
    partial <- if (o$matched) da(y-level) else dsY-da(level)
    partial-act(o$A,dlevel)
  }
  out <- vector("list",length(path$param))
  u <- inp$m*0
  du <- zero
  if (!path$tk && !is.null(o$joint)) {
    innovation <- act(o$C,inp$r)
    cq <- inp$m*0
  }
  last <- 0L
  for (j in seq_along(path$param)) {
    fit <- path$states[[j]]
    if (path$tk) {
      u <- fit$u
      d0 <- dm+if (o$d) dc(drop(u),drop(fit$q-inp$m)) else dc(drop(u))
      du <- fit$filter(correction(fit$q,d0))
    } else {
      for (i in seq_len(path$param[j]-last)) {
        if (is.null(o$joint)) cq <- act(o$C,u)
        q <- inp$m+cq
        dbase <- dm+if (o$d) dc(drop(u),drop(cq)) else dc(drop(u))
        du <- du+path$step*(correction(q,dbase)-.np_iv_ad_product(o,du))
        if (!is.null(o$joint))
          cq <- cq+path$step*(innovation-o$joint$CL%*%crossprod(o$AJ$Q,cq))
        u <- u+path$step*(inp$r-.np_iv_ad_product(o,u))
        if (i%%16L==0L) .np_iv_hat_pulse()
      }
      last <- path$param[j]
      if (!is.null(o$joint) && !isTRUE(max(abs(inp$m+cq-fit$q))<=1e-8*(1+max(abs(fit$q)))))
        stop("Projected LF updates disagree with the selected path")
      d0 <- dm+if (o$d) dc(drop(u),drop(fit$q-inp$m)) else dc(drop(u))
    }
    out[[j]] <- d0+act(o$C,du)
  }
  if (is.null(output)) return(out)
  if (length(out)!=1L) stop("select one IV state before computing uncertainty")
  lapply(output,function(e) {
    if (e$integral) {
      level <- drop(o$J(fit$q))+mean(y)
      return(sweep(e$integrate(out[[1L]]),2L,(y-level)[cases]/o$n,"+"))
    }
    if (e$training) return(out[[1L]])
    d <- panel(e$C)(drop(u))+act(e$C,du)
    if (is.null(o$fixed)) return(d+pilot(e$P))
    # A fixed training vector has zero sensitivity. Its fitted interpolant
    # at other sites or for derivatives still depends on the case weights.
    if (!is.null(e[["interpolant"]])) d <- d+panel(e$interpolant)(as.numeric(o$fixed))
    d
  })
}

.np_iv_ad_partial <- function(o,path,donors) {
  # Run preparation within the same coordinated failure boundary as scores.
  if (!is.null(path$plan)) path$thin <- .np_iv_ad_thin(path$plan,o,path)
  n <- o$n
  k <- length(path$param)
  visits <- integer(n)
  total <- matrix(0,n,k)
  gram <- matrix(0,k,k)
  groups <- .np_iv_chunks(donors,32L)
  .np_iv_hat_pulse("IV case contributions",total=length(donors))
  count <- 0L
  for (cases in groups) {
    D <- .np_iv_ad_panel(o,path,cases)
    visits[cases] <- visits[cases]+1L
    for (j in seq_len(k)) {
      total[,j] <- total[,j]+rowSums(D[[j]])
      for (l in seq_len(j-1L)) gram[l,j] <- gram[l,j]+sum((D[[l]]-D[[j]])^2)
    }
    count <- count+length(cases)
    .np_iv_hat_pulse(done=count)
  }
  list(sums=total,gram=gram+t(gram),visited=visits)
}



.np_iv_ad_grid <- function(s,method,rule,constant=NULL,limit=NULL,alpha=NULL) {
  d <- s$family=="npregivderiv"
  n <- NROW(s$response)
  scale <- if (!is.null(s[["finite"]])) s$finite$scale else if (d)
    stats::var(as.data.frame(s$design$z)[[1L]]) else 1
  if (!is.finite(scale) || scale<=0) stop("IV regularization requires positive design scale")
  tk <- method=="tikhonov"
  step <- if (is.null(constant)) 0.5/scale else constant
  positive <- function(x) is.numeric(x) && length(x)==1L && is.finite(x) && x>0
  if (!positive(step)) stop("constant must be a positive finite scalar",call.=FALSE)
  if (!is.null(limit) && (!positive(limit) || limit!=floor(limit) || limit>.Machine$integer.max))
    stop("iterate.max must be a positive integer",call.=FALSE)
  if (!is.null(alpha) && !positive(alpha)) stop("alpha must be a positive finite scalar",call.=FALSE)
  powers <- if (rule=="rule-of-thumb") 6L else if (tk) 4:12 else 4:8
  par <- if (!is.null(alpha)) alpha else scale*n^(-powers/12)
  truncated <- FALSE
  if (!tk) {
    par <- pmax(1,round(1/(step*par)))
    if (!is.null(limit)) {
      truncated <- any(par>limit)
      par <- pmin(par,limit)
    }
    if (any(!is.finite(par) | par>.Machine$integer.max))
      stop("LF iteration grid exceeds integer range, supply iterate.max",call.=FALSE)
    par <- as.integer(par)
  }
  list(method=method,rule=if (is.null(alpha)) rule else "supplied",step=if (!tk) step,
       scale=scale,grid=unique(par),truncated=truncated,limit=limit)
}

# A level score has response units, a direct score response per Z unit.
# Certify the zero sum in these units without changing the actual scores
# or either side of a pairwise comparison.
.np_iv_ad_case_check <- function(result,unit) {
  error <- max(abs(result$sums))
  if (any(result$visited!=1L) || !is.finite(unit) || !is.finite(error) ||
      error>1e-8*unit || any(!is.finite(result$gram)))
    stop("unresolved IV case-weight derivatives",call.=FALSE)
  error
}

# Contract a scalar response derivative with the left test before
# selecting donors. T, L and Q have the original certified ranks.
.np_iv_ad_contract <- function(H, G, x, test, V) {
  r <- ncol(test)
  u <- ncol(V)
  z <- x-x[1L]
  R <- crossprod(test,H$L)
  center <- slope <- matrix(0,r*u,ncol(H$L))
  for (j in seq_len(u)) {
    slot <- (j-1L)*r+seq_len(r)
    w <- V[,j]
    value <- drop(.np_iv_ad_action(H,w))
    if (!is.null(G)) {
      g <- drop(.np_iv_ad_action(G,w))
      value <- value-z*g
      slope[slot,] <- crossprod(test,H$L*g)
    }
    center[slot,] <- crossprod(test,H$L*value)
  }
  function(cases) {
    B <- H$Q[cases,,drop=FALSE]
    m <- tcrossprod(R,B)
    coeff <- tcrossprod(center,B)
    if (!is.null(G))
      coeff <- coeff+tcrossprod(slope,B*z[cases])
    out <- matrix(0,r*length(cases),u)
    for (j in seq_len(u)) {
      slot <- (j-1L)*r+seq_len(r)
      out[,j] <- as.vector(m*rep(V[cases,j],each=r)-coeff[slot,,drop=FALSE])
    }
    out
  }
}

# Fixed-operator, finite-iteration LF. Store the coordinate of a case
# derivative in Q_C, the only coordinate ever consumed by the next step
# and by the selected estimates. Derivatives of A and C stay distinct.
.np_iv_ad_thin <- function(s,o,path) {
  if (path$tk || o$d || !is.null(o$joint) || !o$matched ||
      !is.null(s[["regression.stages"]]) || !is.null(s[["stage.bounds"]]) ||
      !is.null(s$design$x) || NCOL(s$design$z)!=1L || NCOL(s$design$w)!=1L ||
      !is.numeric(as.data.frame(s$design$z)[[1L]]) ||
      !is.numeric(as.data.frame(s$design$w)[[1L]]) ||
      length(setdiff(names(s$dots),c("bernstein.basis","basis"))) ||
      .np_iv_ranked(s) || !identical(s$smoothing$regtype,"ll") ||
      !isTRUE(s$smoothing$degree==1L) ||
      !is.null(s$smoothing.spec$requested$degree)) return(NULL)
  A <- o$A
  C <- o$C
  if (is.null(A$L) || is.null(C$L) ||
      !isTRUE(A$error<=1e-14*A$size && C$error<=1e-14*C$size)) return(NULL)
  ra <- ncol(A$L)
  rc <- ncol(C$L)
  last <- max(path$param)
  # A projected basis score costs one panel and a thin contraction.
  # Decline a plan with no amortization or a large time-by-rank table.
  if (!ra || !rc || 2*(ra+rc+1L)>=last ||
      32*as.double(max(ra,rc))*(as.double(last)+ra+rc)>2097152 ||
      2*o$n*as.double(ra+rc)>4194304) return(NULL)
  step <- path$step
  Tca <- crossprod(C$Q,A$L)
  Tac <- crossprod(A$Q,C$L)
  K <- Tca%*%Tac
  v <- drop(path$inputs$y-path$inputs$m)
  start <- crossprod(A$Q,v)
  # u_t=L_A a_t, C u_t=L_C b_t; the estimate itself stays untouched.
  alpha <- matrix(0,ra,last)
  beta <- matrix(0,rc,last)
  a <- start*0
  for (i in seq_len(last)) {
    b <- Tca%*%a
    alpha[,i] <- a
    beta[,i] <- b
    a <- a+step*(start-Tac%*%b)
  }
  if (is.null(A$contract) || is.null(C$contract) ||
      2*as.double(ra)*rc*(ra+rc+1L)>2097152) return(NULL)
  leftAction <- A$contract(C$Q,cbind(v,C$L))
  rightAction <- C$contract(A$Q,A$L)
  if (is.null(leftAction) || is.null(rightAction)) return(NULL)
  function(da,dc,dm,cases) {
    columns <- ncol(dm)
    dz <- leftAction(cases)
    initial <- matrix(dz[,1L],rc,columns)-Tca%*%crossprod(A$Q,dm)
    left <- dz[,-1L,drop=FALSE]
    tmp <- rightAction(cases)
    dim(tmp) <- c(ra,columns*ra)
    right <- Tca%*%tmp
    dim(right) <- c(rc*columns,ra)
    terms <- left%*%beta+right%*%alpha
    state <- initial*0
    out <- vector("list",length(path$param))
    begin <- 0L
    for (j in seq_along(path$param)) {
      for (i in seq_len(path$param[j]-begin)) {
        state <- state+step*(initial-terms[,begin+i]-K%*%state)
        if (i%%16L==0L) .np_iv_hat_pulse()
      }
      begin <- path$param[j]
      out[[j]] <- dm+dc(drop(path$states[[j]]$u))+C$L%*%state
    }
    out
  }
}

.np_iv_ad_select <- function(s,o,grid) {
  tk <- grid$method=="tikhonov"
  x <- grid$grid
  k <- length(x)
  path <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_ad_path(o,s$response,tk,x,grid$step))
  choice <- 1L
  if (k>1L) {
    if (!tk && !o$d && identical(s$smoothing$regtype,"ll")) path$plan <- s
    result <- .np_iv_ad_reduce(s,o,path)
    unit <- max(abs(s$response))/sqrt(grid$scale)
    if (!is.null(o$fixed)) unit <- max(unit,abs(o$fixed))
    grid$case.sum <- .np_iv_ad_case_check(result,unit)
    grid$case.unit <- unit
    gap <- as.matrix(stats::dist(t(path$estimates)))/sqrt(o$n)
    noise <- sqrt(result$gram/o$n)
    bound <- noise
    if (tk) {
      floor <- sqrt(c(0,cumsum(noise[cbind(seq_len(k-1L),2:k)]^2)))
      bound <- pmax(noise,matrix(floor,k,k,byrow=TRUE))
    }
    ok <- gap<=2*bound
    ok[lower.tri(ok,diag=TRUE)] <- TRUE
    choice <- which(rowSums(ok)==k)[1L]
    grid$gap <- gap
    grid$noise <- noise
    grid$bound <- bound
  }
  grid$index <- choice
  grid$value <- x[choice]
  grid$compared <- k>1L
  grid$exhausted <- grid$rule=="adaptive" && choice==k
  grid
}

# Replay uses the selected physical parameter at every evaluation point.
.np_iv_ad_target <- function(o,at,g=0L,training=FALSE,indices=NULL) {
  force(at); force(g)
  if (o$d && !g)
    return(list(integral=TRUE,integrate=if (training && is.null(indices)) o$J else
      .np_iv_ad_integral(o$z[[1L]],at[[1L]])))
  same <- training && (o$d || !g) && is.null(indices)
  if (same) return(list(integral=FALSE,training=TRUE,C=o$C,P=o$P,b=o$fixed))
  b <- NULL
  P <- NULL
  occurrence <- if (training) { if (is.null(indices)) seq_len(o$n) else indices }
  if (is.null(o$fixed)) P <- o$pilot(at,g,occurrence) else if (o$d || (training && !g)) {
    if (is.null(indices)) indices <- match(at[[1L]],o$z[[1L]])
    if (anyNA(indices)) stop("A supplied direct IV slope requires the original training sites.",call.=FALSE)
    b <- o$fixed[indices]
  } else {
    interpolant <- o$pilot(at,g,occurrence)
    b <- drop(.np_iv_ad_action(interpolant,o$fixed))
    return(list(integral=FALSE,training=FALSE,C=o$reverse(at,g,occurrence),P=P,b=b,interpolant=interpolant))
  }
  list(integral=FALSE,training=FALSE,C=o$reverse(at,g,occurrence),P=P,b=b)
}

.np_iv_ad_evaluate <- function(o,inputs,u,target,offset=TRUE) {
  act <- .np_iv_ad_action
  if (target$integral) {
    q <- inputs$m+act(o$C,u)
    return(sweep(target$integrate(q),2L,colMeans(inputs$y),"+"))
  }
  value <- act(target$C,u)
  if (!is.null(target$P)) value <- value+act(target$P,inputs$parent)
  else if (offset) value <- value+target$b
  value
}

.np_iv_ad_selected <- function(s,o) {
  a <- s$selection
  .np_iv_ad_path(o,s$response,a$method=="tikhonov",a$value,a$step)
}

.np_iv_ad_operator <- function(s,o,target,m) {
  act <- .np_iv_ad_action
  a <- s$selection
  F <- .np_iv_ad_filter(o,a$method=="tikhonov",a$value,a$step)
  run <- function(y,offset=FALSE) {
    inputs <- .np_iv_ad_inputs(o,y,offset)
    value <- .np_iv_ad_evaluate(o,inputs,F(inputs$r),target,offset)
    colnames(value) <- colnames(y)
    value
  }
  reverse <- function(v) {
    v <- .np_iv_rhs(v,m)
    # The direct level has both the mean anchor and an integrated slope.
    rhs <- if (target$integral) target$integrate(v,TRUE) else v
    C <- if (target$integral) o$C else target$C
    P <- if (target$integral) o$P else target$P
    t <- F(act(C,rhs,TRUE),TRUE)
    ay <- act(o$A,t,TRUE)
    ans <- if (o$matched) ay else act(o$S,t,TRUE)
    if (o$d) {
      anchor <- (if (target$integral) colSums(v) else 0)-colSums(ay)
      ans <- sweep(ans,2L,anchor/o$n,"+")
    }
    if (is.null(o$fixed)) {
      pilot <- act(P,rhs,TRUE)-act(o$P,o$J(ay,TRUE),TRUE)
      ans <- ans+if (o$nested) act(o$S,pilot,TRUE) else pilot
    }
    colnames(ans) <- colnames(v)
    ans
  }
  offset <- function() if (is.null(o$fixed)) numeric(m) else drop(run(numeric(o$n),TRUE))
  stages <- NULL
  if (a$method=="landweber-fridman") {
    stage <- function(h) {
      force(h)
      if (!is.null(h)) function(rhs,transpose=FALSE)
        .np_iv_ad_local(.np_iv_ad_action(h,rhs,transpose))
    }
    repeated <- function(h) rep(list(stage(h)),a$value)
    stages <- list(initial.w=stage(if (is.null(o$S)) o$initial() else o$S),
                   start=stage(o$P),start.eval=stage(if (target$integral) o$P else target$P),
                   residual.w=repeated(o$A),update.z=repeated(o$C),
                   update.eval=repeated(if (target$integral) o$C else target$C))
  }
  structure(list(apply=function(rhs) .np_iv_ad_local(run(rhs)),
                 transpose=function(rhs) .np_iv_ad_local(reverse(rhs)),
                 offset=function() .np_iv_ad_local(offset()),
                 stages=stages,n=o$n,m=m,family=s$family),class="npivoperator")
}

.np_iv_ad_hat <- function(s,at,g,training) {
  o <- .np_iv_ad_build(s,actions.only=TRUE)
  if (o$d && g && !is.null(o$fixed) && !training &&
      !identical(as.numeric(at[[1L]]),as.numeric(o$z[[1L]])))
    stop("starting.values with a separate zeval grid is not supported for npregivderiv")
  target <- .np_iv_ad_target(o,at,g,training)
  .np_iv_ad_operator(s,o,target,nrow(at))
}

.np_iv_ad_plot <- function(s,ze,xe,gradient,partial) {
  o <- .np_iv_ad_build(s)
  at <- .np_iv_plot_columns(ze,xe)
  e <- if (gradient && is.character(partial))
    .np_iv_effect_target(o, at, match(partial, s$effects$labels)) else
    .np_iv_ad_target(o,at,if (gradient) partial else 0L)
  path <- .np_iv_ad_selected(s,o)
  state <- path$states[[1L]]
  phi <- if (o$d) drop(o$J(state$q))+mean(s$response) else drop(state$q)
  list(phi=phi,estimate=drop(.np_iv_ad_evaluate(o,path$inputs,state$u,e)))
}

.np_iv_ad_influence <- function(s) {
  o <- .np_iv_ad_build(s)
  path <- .np_iv_ad_selected(s,o)
  function(at,gradient=FALSE,training=FALSE,left=NULL,training.rows=NULL) {
    at <- as.data.frame(at)
    e <- if (is.character(gradient))
      .np_iv_effect_target(o, at, match(gradient, s$effects$labels)) else
      .np_iv_ad_target(o,at,as.integer(gradient),training,training.rows)
    compress <- if (is.null(left)) identity else function(x) left%*%x
    value <- compress(.np_iv_ad_evaluate(o,path$inputs,path$states[[1L]]$u,e))
    D <- matrix(0,length(value),o$n)
    for (cases in .np_iv_chunks(seq_len(o$n),32L)) {
      block <- .np_iv_ad_panel(o,path,cases,list(e))[[1L]]
      D[,cases] <- compress(block)
      .np_iv_hat_pulse()
    }
    list(value=drop(value),scores=D)
  }
}

.np_iv_ad_direct_scores <- function(s,spec) {
  tr <- !isTRUE(spec$evaluated)
  z <- as.data.frame(s$design$z)[[1L]]
  calc <- .np_iv_ad_influence(s)
  raw <- calc(if (tr) z else spec$curve.args$x,spec$gradients,tr,
              training.rows=spec[["training.rows"]])
  if (tr) {
    i <- order(z)
    raw$value <- raw$value[i]
    raw$scores <- raw$scores[i,,drop=FALSE]
  }
  raw
}

.np_iv_ad_outputs <- function(o,at,training,p,axes=NULL) {
  target <- function(g) .np_iv_ad_target(o,at,g,training)
  tag <- if (training) "" else ".eval"
  a <- list(target(0L))
  names(a) <- paste0("phi",tag)
  if (o$d) {
    a[[paste0("phi.prime",tag)]] <- target(1L)
    return(a)
  }
  vars <- which(vapply(at,is.numeric,logical(1)))
  for (j in seq_along(vars)) {
    if (!is.null(axes) && !axes[j]) next
    a[[paste0("phi.deriv",tag,".1.",j)]] <- target(j)
    if (p>=2L && (is.null(axes) || axes[j]>=2L))
      a[[paste0("phi.deriv",tag,".2.",j)]] <- target(-j)
  }
  a
}

.np_iv_ad_collapse <- function(values,axes=NULL) {
  for (tag in c("phi.deriv.","phi.deriv.eval.")) for (g in 1:2) {
    key <- paste0(tag,g)
    fields <- names(values)[startsWith(names(values),paste0(key,"."))]
    if (length(fields)) {
      mat <- do.call(cbind,unname(values[fields]))
      if (!is.null(axes) && any(axes<g)) {
        padded <- matrix(NA_real_,nrow(mat),length(axes))
        padded[,axes>=g] <- mat
        mat <- padded
      }
      values[[key]] <- mat
      values[fields] <- NULL
    }
  }
  values
}

.np_iv_ad_variance <- function(o,path,targets,cases) {
  if (!length(cases)) return(lapply(targets,function(e) {
    value <- .np_iv_ad_evaluate(o,path$inputs,path$states[[1L]]$u,e)
    numeric(NROW(value))
  }))
  total <- NULL
  .np_iv_hat_pulse("IV standard errors",total=length(cases))
  completed <- 0L
  for (i in .np_iv_chunks(cases,32L)) {
    block <- .np_iv_ad_panel(o,path,i,targets)
    var <- lapply(block,function(d) rowSums(d^2))
    total <- if (is.null(total)) var else Map("+",total,var)
    completed <- completed+length(i)
    .np_iv_hat_pulse(done=completed)
  }
  if (any(!is.finite(unlist(total,use.names=FALSE)))) stop("Non-finite IV case scores")
  total
}

.np_iv_ad_fit <- function(s,call,flags,ptm=proc.time(),o=NULL,cases=seq_along(s$response)) {
  force(ptm)
  if (!is.null(s[["strata"]]))
    return(.np_iv_strata_fit(s,call,flags,ptm,cases))
  if (!is.null(s[["finite"]]))
    return(.np_iv_fd_fit(s,call,flags,ptm,o,cases))
  if (isTRUE(flags$se)) .np_iv_ad_check_support(s$dots)
  if (is.null(o))
    o <- .np_iv_ad_build(s,actions.only=is.null(flags$se) || identical(flags$se,FALSE))
  if (length(flags)) for (name in names(flags)) flags[[name]] <- .np_iv_validate_flag(flags[[name]],name)
  if (isTRUE(flags[[".effects"]]))
    return(.np_iv_effect_columns(s, o, isTRUE(flags$se), cases))
  d <- o$d
  axes <- .np_iv_axis_orders(s)
  p <- if (is.null(s$smoothing.spec[["degrees"]])) s$smoothing$degree else
    max(0L,s$smoothing.spec$degrees$z)
  x <- s$design$x
  z <- o$z
  w <- if (is.null(x)) as.data.frame(s$design$w) else data.frame(s$design$w,x)
  grid <- s$grid
  external <- !is.null(grid$zeval) || !is.null(grid$xeval)
  ze <- if (is.null(grid$zeval)) as.data.frame(s$design$z) else as.data.frame(grid$zeval)
  xe <- if (is.null(grid$xeval)) x else grid$xeval
  if (is.null(x) && !is.null(xe)) stop("xeval requires an exogenous training role")
  if (!is.null(x) && (NROW(xe)!=NROW(ze) || !(as.data.frame(x) %~% as.data.frame(xe))))
    stop("xeval must supply matching exogenous columns for each evaluation row")
  at <- if (is.null(xe)) ze else data.frame(ze,xe)
  if (!nrow(at) || anyNA(at) || ncol(at)!=ncol(z) || !(z %~% at))
    stop("zeval must match the structural predictor types",call.=FALSE)
  names(at) <- names(z)
  if (d && !is.null(o$fixed) && external &&
      !identical(as.numeric(at[[1L]]),as.numeric(z[[1L]])))
    stop("starting.values with a separate zeval grid is not supported for npregivderiv")
  targets <- .np_iv_ad_outputs(o,z,TRUE,p,axes)
  if (external) targets <- c(targets,.np_iv_ad_outputs(o,at,FALSE,p,axes))
  path <- .np_iv_ad_selected(s,o)
  inputs <- path$inputs
  values <- lapply(targets,function(e)
    drop(.np_iv_ad_evaluate(o,inputs,path$states[[1L]]$u,e)))
  coordinates <- names(z)[vapply(z,is.numeric,logical(1))]
  collapse <- function(values) {
    res <- .np_iv_ad_collapse(values,axes)
    for (key in grep("^phi[.]deriv[.]",names(res),value=TRUE))
      colnames(res[[key]]) <- coordinates
    res
  }
  res <- collapse(values)
  if (isTRUE(flags$se)) {
    variance <- .np_iv_ad_variance(o,path,targets,cases)
    diag <- lapply(collapse(variance),sqrt)
    res[paste0(names(diag),".se")] <- diag
    res$se <- TRUE
  }
  request <- c(isTRUE(flags$return.weights.phi),isTRUE(flags$return.weights.phi.deriv.1),
               isTRUE(flags$return.weights.phi.deriv.2))
  if (any(request)) {
    if (!request[1L]) stop("derivative weights require return.weights.phi=TRUE")
    if (any(request[-1L]) && !length(coordinates))
      stop("IV derivative weights require a continuous structural coordinate")
    if (request[3L] && p<2L)
      stop("second derivative weights require regtype='lp' with degree at least two")
    if (any(request[-1L]) && !is.null(axes) && any(axes < max(which(request))-1L))
      stop("Some IV columns lack the requested order. Use npregivhat for an available coordinate.",call.=FALSE)
    for (tag in if (external) c("",".eval") else "") {
      for (j in which(request)) {
        key <- if (j==1L) paste0("phi",tag) else paste0("phi.deriv",tag,".",j-1L)
        fields <- if (j==1L) key else paste0(key,".",seq_along(coordinates))
        weights <- lapply(fields,function(field) {
          op <- .np_iv_ad_operator(s,o,targets[[field]],if (!nzchar(tag)) o$n else nrow(at))
          .np_iv_response_rows(op,seq_len(op$m))
        })
        if (length(fields)>1L) names(weights) <- coordinates else weights <- weights[[1L]]
        res[[paste0(key,".weights")]] <- weights
      }
    }
  }
  a <- s$selection
  tk <- a$method=="tikhonov"
  h <- s$path
  if (d) {
    res$iv.path <- h
    res$starting.values.phi.prime <- drop(inputs$m)
    res$starting.values.phi <- drop(o$J(inputs$m))+mean(s$response)
    res$bw.E.y.w <- h$E.y.w
    res$bw.E.y.z <- h$E.y.z
    res$weval <- w
    if (!tk) res$num.iterations <- a$value
    res$bws <- lapply(h[c("E.y.w","E.y.z","residual.w")],.np_iv_bw_payload)
  } else {
    res[names(h)] <- h
    res$p <- p
    res$return.weights.phi <- request[1L]
    res$starting.values.phi <- drop(inputs$m)
    if (!tk) res$norm.index <- a$value
    res$bws <- list(E.y.w=h$bw.E.y.w,E.y.z=h$bw.E.y.z,resid.w=h$bw.resid.w,
                    resid.fitted.w.z=h$bw.resid.fitted.w.z)
  }
  if (tk) res$alpha <- a$value
  res$method <- a$method
  res$selection <- a
  res$regularization <- a$rule
  res$call <- call
  res$y <- s$response
  res$z <- z
  res$w <- w
  res$x <- x
  if (external || d) res$zeval <- at
  res$xeval <- xe
  res$trainiseval <- !external
  res$smoothing.spec <- s$smoothing.spec
  res$stage.specs <- s$stage.specs
  res$nmulti <- s$nmulti
  res$iv.record <- unclass(s)
  res[names(s$metadata)] <- s$metadata
  res$ptm <- proc.time()-ptm
  class(res) <- s$family
  res
}

.np_iv_ad_calibration <- function(record,family,spec,nmulti,z,w,path) {
  d <- family=="npregivderiv"
  record$family <- family
  if (!d) record$effects <- .np_iv_effect_schema(record$design)
  if (!is.null(record[["effects"]]))
    record$effects$support <- .np_iv_effect_support(record)
  record$path <- path
  if (d && is.null(record[["finite"]]) && is.null(record[["regression.stages"]]) &&
      !.np_iv_default_marginal(.np_iv_deriv_adjoint_dots(record$dots)))
    record$marginal.spec <- list(bwtype="fixed",ckertype="gaussian",ckerorder=2L,
                                 centering="integrated-row")
  record$smoothing.spec <- spec
  record$smoothing <- spec$effective
  record$nmulti <- nmulti
  record$controls <- record$controls[c("smooth.residuals","start.from","starting.values")]
  record$stage.specs <- if (d) list(E.y.w=.np_iv_stage_spec("E.y.w",spec,w),
    E.y.z=.np_iv_stage_spec("E.y.z",spec,z),residual.w=.np_iv_stage_spec("residual.w",spec,w)) else
    list(w=.np_iv_stage_spec("w",spec,w),z=.np_iv_stage_spec("z",spec,z))
  structure(record,class=c(paste0(family,"bandwidth"),"npivbandwidth"))
}

.np_iv_ad_local <- function(expr) .npRmpi_with_local_regression(force(expr))

.np_iv_reject_retired <- function(keys) {
  lf <- intersect(keys,c("iterate.diff.tol","iterate.break","penalize.iteration","stop.on.increase"))
  tk <- intersect(keys,c("alpha.iter","alpha.min","alpha.max","alpha.tol",
                         "iterate.Tikhonov","iterate.Tikhonov.num"))
  if (length(lf)+length(tk))
    stop("Obsolete IV controls for new fits: ",paste(c(lf,tk),collapse=", "),". ",
         "Use regularization='adaptive' or 'rule-of-thumb'. ",
         if (length(lf)) "For Landweber-Fridman use constant for the step or iterate.max for a cap. ",
         if (length(tk)) "For Tikhonov supply alpha alone for a fixed penalty. ",
         "To replay an earlier fit pass its saved IV bandwidth object to the estimator.",call.=FALSE)
  if (any(c(".iv.calibrate",".iv.path") %in% keys))
    stop("Use bws for a saved IV bandwidth object.",call.=FALSE)
  invisible(NULL)
}

.np_iv_ad_check_support <- function(dots) {
  if (identical(dots[["ckerbound"]],"range"))
    stop("IV standard errors require fixed kernel support bounds. ",
         "Use ckerbound='fixed' with specified limits or omit se and asymptotic bands.",
         call.=FALSE)
}

.np_iv_ad_call <- function(family,cl,args,dots) {
  start <- proc.time()
  d <- family=="npregivderiv"
  base <- if (d) .np_iv_original_direct else .np_iv_original_level
  solvers <- c("landweber-fridman","tikhonov")
  rules <- c("adaptive","rule-of-thumb")
  supplied <- names(args)
  solver <- if ("method" %in% supplied)
    .np_match_arg_named(args$method,solvers,"method",suggest=TRUE) else solvers[1L]
  rule <- if ("regularization" %in% supplied)
    .np_match_arg_named(args$regularization,rules,"regularization",suggest=TRUE) else rules[1L]
  tk <- solver=="tikhonov"
  if (!is.null(args[["constant"]])) .np_iv_validate_number(args$constant,"constant",0,lower.open=TRUE)
  if (!is.null(args[["iterate.max"]])) .np_iv_validate_integer(args$iterate.max,"iterate.max",1L)
  if (!is.null(args[["alpha"]])) .np_iv_validate_number(args$alpha,"alpha",0,lower.open=TRUE)
  for (key in intersect(supplied,c("return.weights.phi","return.weights.phi.deriv.1",
                                   "return.weights.phi.deriv.2","se")))
    .np_iv_validate_flag(args[[key]],key)
  if (!is.null(args[["bw"]])) {
    previous <- args[["bw"]]
    if (inherits(previous,c("npregiv","npivbandwidth"))) {
      frozen <- if (inherits(previous,"npivbandwidth")) previous else .np_iv_tuning(previous,family)
      # bw=fit historically allowed reaffirming the same smoothing choices.
      # Reject conflicting requests instead of overriding the record.
      same <- list(method=tolower(frozen$method),regtype=frozen$smoothing$regtype,
                   degree=frozen$smoothing$degree)
      for (key in intersect(names(same),supplied)) {
        value <- if (key=="method") solver else args[[key]]
        if (key=="degree" && length(same$degree)>1L && length(value)==length(same$degree) &&
            setequal(names(value),names(same$degree)))
          value <- value[names(same$degree)]
        if (!isTRUE(all.equal(same[[key]],value,tolerance=0)))
          stop(key," conflicts with the saved IV bandwidth path",call.=FALSE)
      }
      rest <- args[setdiff(supplied,c("y","bw",names(same)))]
      return(.np_iv_refit(frozen,family,args$y,c(rest,dots),cl))
    }
    if ("regularization" %in% supplied)
      stop("regularization cannot override an existing IV bandwidth path")
    if (!is.list(previous)) stop("bw must contain a saved IV bandwidth path",call.=FALSE)
    if (!"method" %in% supplied) tk <- !is.null(previous[["alpha"]])
    if (tk != !is.null(previous[["alpha"]]))
      stop("method conflicts with the saved IV bandwidth path",call.=FALSE)
    if (tk && any(c("constant","iterate.max") %in% supplied))
      stop("constant and iterate.max cannot be applied to a saved Tikhonov path",call.=FALSE)
    if (!is.null(args[["alpha"]]) &&
        (!tk || !isTRUE(all.equal(args$alpha,previous[["alpha"]],tolerance=0))))
      stop("alpha conflicts with the saved IV bandwidth path",call.=FALSE)
    if (!is.null(args[["iterate.max"]]) && isTRUE(args$iterate.max<previous[["norm.index"]]))
      stop("iterate.max is below the selected iteration in the saved IV bandwidth path",call.=FALSE)
    # The old list carries its own iteration count. A nonbinding cap
    # may reaffirm that count, including the single-update case.
    args$iterate.max <- NULL
    args$method <- if (tk) "Tikhonov" else "Landweber-Fridman"
    return(do.call(base,c(args,dots)))
  }
  if ("start.from" %in% supplied && !is.null(args$starting.values))
    stop("supply only one of start.from and starting.values",call.=FALSE)
  if (!is.null(args[["alpha"]]) && (!tk || "regularization" %in% supplied))
    stop("alpha requires method='tikhonov' without an explicit regularization rule",call.=FALSE)
  if (tk && any(c("iterate.max","constant") %in% supplied))
    stop("constant and iterate.max apply only to method='landweber-fridman'",call.=FALSE)
  # The public generics and default methods reject obsolete controls before calibration.
  if (isTRUE(args$se)) .np_iv_ad_check_support(dots)
  if (d && !is.null(args[["x"]]) && !is.null(args[["w"]]) &&
      NCOL(args[["z"]])==1L && is.numeric(as.data.frame(args[["z"]])[[1L]]) &&
      all(vapply(as.data.frame(args[["x"]]),is.factor,logical(1L))))
    return(.np_iv_strata_new(args,dots,cl,start))
  flags <- intersect(supplied,c("se","return.weights.phi","return.weights.phi.deriv.1","return.weights.phi.deriv.2"))
  pilot <- args[setdiff(supplied,c(flags,"constant","iterate.max","alpha","method","regularization"))]
  if (d && identical(args[["regtype"]],"lp") && is.numeric(args[["degree"]]) &&
      any(args[["degree"]]>1L,na.rm=TRUE) &&
      !"bernstein.basis" %in% names(dots)) dots$bernstein.basis <- TRUE
  pilot$.iv.calibrate <- TRUE
  pilot$iterate.max <- 2L
  s <- do.call(base,c(pilot,dots))
  s$method <- solver
  if (!is.null(s[["finite"]])) {
    o <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_fd_build(s))
    s$finite$scale <- o$L
  }
  grid <- .np_iv_ad_grid(s,solver,rule,args[["constant"]],args[["iterate.max"]],args[["alpha"]])
  s$controls$constant <- grid$step
  .np_iv_hat_run("IV regularization",{
    if (!is.null(s[["finite"]])) {
      s$selection <- .np_iv_fd_select(s,o,grid)
    } else {
      o <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_ad_build(s))
      s$selection <- .np_iv_ad_select(s,o,grid)
    }
    s$regularization <- s$selection$rule
    .np_iv_ad_replay(s,cl,args[flags],start,o)
  })
}

# The pilot-centered shift uses the existing counts inner product and
# restarted solver. All columns retain their own empirical centering.
.np_iv_ad_batch_level <- function(s,z,w,q,counts,gradient,indices) {
  p <- s$path
  n <- length(z)
  tr <- seq_len(n)
  ev <- seq.int(n+1L,length(q))
  y <- as.numeric(s$response)
  nested <- identical(s$controls$start.from,"EEywz")
  matched <- s$controls$smooth.residuals
  S <- if (nested || !matched) .np_iv_plot_batch_stage(w,w,counts,p$bw.E.y.w,FALSE,indices)
  P <- .np_iv_plot_batch_stage(z,q,counts,p$bw.E.y.z,FALSE,indices,gradient)
  A <- .np_iv_plot_batch_stage(w,w,counts,p$bw.resid.w[1L,],FALSE,indices)
  C <- .np_iv_plot_batch_stage(z,q,counts,p$bw.resid.fitted.w.z[1L,],FALSE,indices,gradient)
  if (is.null(P) || is.null(A) || is.null(C) || ((nested || !matched) && is.null(S))) return(NULL)
  valid <- attr(P,"valid") & attr(A,"valid") & attr(C,"valid")
  if (!is.null(S)) {
    valid <- valid & attr(S,"valid")
    sy <- S(y)
  }
  if (!any(valid)) return(NULL)
  initial <- if (nested) sy else y
  pilot <- P(initial)
  rhs <- if (matched) A(y-pilot[tr,,drop=FALSE]) else sy-A(pilot[tr,,drop=FALSE])
  B <- function(v) s$selection$value*v+A(C(v)[tr,,drop=FALSE])
  sol <- .np_iv_plot_batch_solve(B,rhs,counts,valid)
  if (!any(sol$valid)) return(NULL)
  result <- pilot+C(sol$value)
  value <- if (gradient) P(initial,"slope")+C(sol$value,"slope") else result
  list(train=result[tr,,drop=FALSE],value=value[ev,,drop=FALSE],valid=sol$valid)
}

# When the native LL owner groups a site into a global fit, use that
# group's empirical coefficients. The original lane order stays intact.
.np_iv_ad_batch_reg <- function(x,at,counts,bw,indices) {
  stage <- .np_iv_plot_batch_stage(x,at,counts,bw$bw)
  if (is.null(stage)) return(NULL)
  omit <- nrow(indices)==1L && all(indices<0L)
  rows <- lapply(seq_len(ncol(counts)),function(j) {
    ix <- if (omit) seq_along(x)[indices[1L,j]] else indices[,j]
    group <- .np_regression_global_groups(bw,x[ix],at)
    which(group>0L)
  })
  lanes <- which(lengths(rows)>0L)
  if (!length(lanes)) return(stage)
  center <- colSums(counts*x)/colSums(counts)
  dev <- x-rep(center,each=length(x))
  dim(dev) <- dim(counts)
  gram <- colSums(counts*dev^2)
  valid <- attr(stage,"valid") & gram>0
  apply <- function(response,which="level") {
    fit <- stage(response,which)
    slope <- colSums(counts*response*dev)/gram
    mu <- colSums(counts*response)/colSums(counts)
    for (j in lanes) {
      i <- rows[[j]]
      fit[i,j] <- if (which=="slope") slope[j] else mu[j]+(at[i]-center[j])*slope[j]
    }
    fit
  }
  attr(apply,"valid") <- valid
  apply
}

.np_iv_ad_batch_direct <- function(s,counts,integrate,adjoint,residual,initial,slope,valid,
                                   z,y,at,gradient,ev) {
  level <- integrate(z,slope)
  r <- if (s$controls$smooth.residuals) residual(y-level) else initial-residual(level)
  mu <- colSums(counts*y)/colSums(counts)
  B <- function(v) {
    centered <- sweep(integrate(z,adjoint(v)),2L,mu,"-")
    s$selection$value*v+residual(centered)
  }
  solution <- .np_iv_plot_batch_solve(B,r,counts,valid)
  if (!any(solution$valid)) return(NULL)
  result <- slope+adjoint(solution$value)
  list(train=integrate(z,result),value=if (gradient)result[ev,,drop=FALSE] else integrate(at,result),
       valid=solution$valid)
}

# The existing public default methods broadcast a collective invocation.
# An explicit local call, including frozen replay, owns all of its cases.
.np_iv_ad_comm <- function() {
  if (!isTRUE(getOption("npRmpi.local.regression.mode")) &&
      (.npRmpi_autodispatch_in_context() || .npRmpi_manual_bcast_in_context() ||
       .npRmpi_autodispatch_called_from_bcast())) 1L
}

.np_iv_ad_checked <- function(comm,expr,return.failure=FALSE) {
  if (is.null(comm)) return(.np_iv_ad_local(expr))
  rank <- mpi.comm.rank(comm)
  size <- mpi.comm.size(comm)
  ans <- .npRmpi_capture_local_work(.np_iv_ad_local(expr))
  bad <- inherits(ans,"npRmpi_local_failure")
  first <- mpi.allreduce(as.integer(if (bad) rank else size),type=1L,op="min",comm=comm)
  if (first<size) {
    msg <- if (first==rank) conditionMessage(ans$condition)
    got <- mpi.bcast.Robj(msg,rank=first,comm=comm)
    cause <- simpleError(sprintf("IV computation on rank %d failed (%s)",
                                 first,if (first==rank) msg else got),call=NULL)
    if (return.failure)
      return(structure(list(condition=cause),class="npRmpi_local_failure"))
    stop(cause)
  }
  ans
}

.np_iv_ad_own <- function(n,comm) {
  if (is.null(comm)) return(seq_len(n))
  which((seq_len(n)-1L) %% mpi.comm.size(comm)==mpi.comm.rank(comm))
}

.np_iv_ad_sum <- function(x,comm) {
  if (is.null(comm)) return(x)
  ans <- mpi.allreduce(as.numeric(x),type=2L,op="sum",comm=comm)
  if (!is.null(dim(x))) dim(ans) <- dim(x)
  ans
}

.np_iv_ad_replay <- function(s,cl,flags,start=proc.time(),o=NULL,collective=FALSE) {
  force(start)
  comm <- if (collective) 1L else .np_iv_ad_comm()
  if (is.null(comm) && is.null(o) && isTRUE(flags$se) && .npRmpi_admit_automatic_task(comm=1L)) {
    cmd <- substitute(base::local({
      replay <- get(".np_iv_ad_replay",asNamespace("npRmpi"),inherits=FALSE)
      replay(SPEC,quote(CALL),FLAGS,collective=TRUE)
    }),list(SPEC=s,CALL=cl,FLAGS=flags))
    # The manual command loop treats an unhandled error as a worker exit.
    # Signal the agreed failure only on the initiating controller, after
    # all ranks have completed the diagnostic exchange.
    result <- .npRmpi_bcast_cmd_expr(cmd,comm=1L,caller.execute=TRUE)
    if (inherits(result,"npRmpi_local_failure"))
      .npRmpi_raise_completed_failure(result)
    return(result)
  }
  cases <- .np_iv_ad_own(length(s$response),comm)
  ans <- .np_iv_ad_checked(comm,.np_iv_ad_fit(s,cl,flags,start,o,cases),
                           return.failure=collective)
  if (inherits(ans,"npRmpi_local_failure")) return(ans)
  if (!is.null(comm) && isTRUE(flags$se)) {
    for (name in grep("[.]se$",names(ans),value=TRUE)) {
      value <- ans[[name]]
      ans[[name]] <- sqrt(.np_iv_ad_sum(value^2,comm))
      attributes(ans[[name]]) <- attributes(value)
    }
  }
  ans
}

.np_iv_ad_reduce <- function(s,o,path) {
  comm <- .np_iv_ad_comm()
  donors <- .np_iv_ad_own(o$n,comm)
  part <- .np_iv_ad_checked(comm,.np_iv_ad_partial(o,path,donors))
  lapply(part,.np_iv_ad_sum,comm=comm)
}

.np_iv_ad_plot_cases <- function(s,at,g,training,rows,donors) {
  o <- .np_iv_ad_build(s)
  path <- .np_iv_ad_selected(s,o)
  e <- .np_iv_ad_target(o,as.data.frame(at),as.integer(g),training,rows)
  value <- drop(.np_iv_ad_evaluate(o,path$inputs,path$states[[1L]]$u,e))
  D <- matrix(0,length(at),length(donors))
  for (j in .np_iv_chunks(seq_along(donors),32L))
    D[,j] <- .np_iv_ad_panel(o,path,donors[j],list(e))[[1L]]
  list(value=value,scores=D)
}
