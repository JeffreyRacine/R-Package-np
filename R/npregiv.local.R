# A positive occurrence identifies a training query. An external point at
# the same coordinates is still an external query for generalized NN.
.np_iv_local_rows <- function(x, at, bw, g, index=NULL) {
  names(at) <- names(x)
  n <- nrow(x)
  m <- nrow(at)
  training <- !is.null(index)
  if (training) {
    if (length(index)!=m || anyNA(index) || any(index<1L | index>n) ||
        !all(vapply(seq_along(x),function(j) all(x[[j]][index]==at[[j]]),logical(1L))))
      stop("IV training occurrences do not match the evaluation rows",call.=FALSE)
    index <- as.integer(index)
  } else index <- seq_len(m)
  evaluation <- if (training) x else at
  spec <- npValidatedConditionalRegSpec(bw,where="IV regression",ncon.field="ncon")
  lc <- !bw$ncon || npIsCanonicalLp0Spec(spec,bw$ncon)
  if (g && (abs(g)>bw$ncon || (lc && g<0L)))
    stop("Unavailable IV regression derivative",call.=FALSE)
  if (lc) {
    L <- .np_plot_plreg_operator(bw,x,numeric(n),if (!training) at)
    level <- .np_iv_ad_profiles(n,at,function(i) L(index[i]))
    if (is.null(level)) level <- .np_iv_ad_rows(n,m,function(i) L(index[i]))
    H <- if (!g) level else .np_iv_ad_rows(n,m,function(i) {
      if (training && identical(bw$type,"generalized_nn")) {
        beta <- identical(bw$ckertype,"beta")
        z <- npksum(bw,txdat=x,exdat=at[i,,drop=FALSE],
          bandwidth.divide=!beta,.np.internal.bandwidth.divide.weights=!beta,
          .np.internal.eval.train.index=index[i],return.kernel.weights=TRUE,
          return.derivative.kernel.weights=TRUE,permutation.operator="derivative")
        K <- matrix(z$kw,nrow=n)
        G <- matrix(array(z$p.kw,c(n,length(i),bw$ncon))[,,g],nrow=n)
        D <- colSums(K)
        return((t(G)-level$rows(i)*colSums(G))/D)
      }
      orders <- integer(bw$ncon)
      orders[g] <- 1L
      npreghat(bw,txdat=x,exdat=at[i,,drop=FALSE],s=orders)
    })
    H$panel <- function(cases) {
      a <- .np_iv_ad_columns(level,cases)
      if (g) b <- .np_iv_ad_columns(H,cases)
      function(v) {
        residual <- rep(v[cases],each=m)-drop(.np_iv_ad_action(level,v))
        if (g) b*residual-a*drop(.np_iv_ad_action(H,v)) else a*residual
      }
    }
    return(H)
  }

  # Replay the accepted fitted projection as in npreghat. Retain compact
  # coefficients and apply them only to the current tile of kernel rows.
  orders <- rep.int(1L,bw$ncon)
  if (g<0L) orders[-g] <- 2L
  if (g && orders[abs(g)]>spec$degree.engine[abs(g)])
    stop("IV regression derivative exceeds the selected degree",call.=FALSE)
  lean <- .npreghat_fitted_capture_scope(bw)
  if (lean) {
    cap <- .np_plot_lsq_gradient_projection(bw,x,numeric(n),evaluation,
      gradient.order=orders,capture.gradient=TRUE,capture.mean.only=!g,training=training)
    projection <- cap$fit.projection
    X <- projection[[1L]]
    width <- ncol(X)
    pooled <- isTRUE(projection[[3L]])
  } else {
    pooled <- FALSE
    derivative <- integer(bw$ncon)
    if (g) derivative[abs(g)] <- orders[abs(g)]
    X <- W.lp(xdat=x,degree=spec$degree.engine,basis=spec$basis.engine,
              bernstein.basis=spec$bernstein.basis.engine)
    E <- W.lp(xdat=x,exdat=at,degree=spec$degree.engine,basis=spec$basis.engine,
              bernstein.basis=spec$bernstein.basis.engine,gradient.vec=if (g) derivative)
  }
  if (!pooled) {
    geometry <- .np_plot_lsq_gate_geometry(bw,x,evaluation,max.bytes=.Machine$double.xmax)
    if (lean && identical(bw$type,"fixed")) attr(geometry,".np.fit.gate") <- cap$gate
  }
  weights <- function(i) {
    if (pooled) return(NULL)
    if (identical(bw$ckertype,"beta"))
      return(.np_plot_lsq_beta_moment_weights(bw,x,numeric(n),X,
        ex=if (!training) at,index=index[i],max.bytes=.Machine$double.xmax))
    .np_plot_lsq_gate_weights(bw,geometry,index[i],training=training,max.bytes=.Machine$double.xmax)
  }
  rows <- function(i) {
    if (!lean) {
      K <- weights(i)
      for (j in seq_along(i)) {
        a <- K[,j]
        fit <- .npreghat_solve_eval(W=X,w.eval=E[i[j],],k=a,ridge.base=0,canonical.lp=TRUE)
        if (is.null(fit) || fit$ridge>0)
          stop("IV local regression needs a resolved polynomial row",call.=FALSE)
        K[,j] <- a*drop(X%*%fit$v)
      }
      return(t(K))
    }
    P <- if (g) .np_plot_projection_slice(cap$gradient.projection,index[i],
      (abs(g)-1L)*width+seq_len(width)) else .np_plot_projection_slice(projection[[2L]],index[i])
    if (!pooled) attr(P,".np.fit.accepted") <- TRUE
    .Call(C_np_plot_projection_apply,X,P,weights(i))
  }
  H <- .np_iv_ad_rows(n,m,rows)
  # Only smooth case weights change here. Neighbour radii are fixed.
  groups <- .np_iv_chunks(seq_len(m),.np_iv_mf_width(n))
  # A direct finite inverse needs the transpose of the derivative of
  # the instrument smoother. Assemble only the requested case and rows.
  if (!g) H$case.rows <- function(case) {
    force(case)
    if (lean && any(cap$ridge[index]>0))
      stop("Positive regression ridges require a separate case derivative",call.=FALSE)
    .np_iv_ad_rows(n,m,function(i) {
      K <- weights(i)
      h <- H$rows(i)[,case]
      R <- matrix(0,length(i),n)
      for (j in seq_along(i)) {
        a <- if (pooled) rep.int(1,n) else K[,j]
        v <- solve(crossprod(X,a*X),X[case,])
        R[j,] <- -a*drop(X%*%v)
      }
      R[,case] <- R[,case]+1
      h*R
    })
  }
  H$panel <- function(cases) {
    if (lean && any(cap$ridge[index]>0))
      stop("IV NN case scores require the accepted positive ridge correction",call.=FALSE)
    target <- .np_iv_ad_columns(H,cases)
    function(v) {
      ans <- matrix(0,m,length(cases))
      for (i in groups) {
        K <- weights(i)
        for (k in seq_along(i)) {
          a <- if (pooled) rep.int(1,n) else K[,k]
          fit <- solve(crossprod(X,a*X),crossprod(X,a*v))
          ans[i[k],] <- target[i[k],]*(v[cases]-drop(X[cases,,drop=FALSE]%*%fit))
        }
      }
      ans
    }
  }
  H
}

.np_iv_neighbour <- function(dots) {
  type <- dots[["bwtype"]]
  !is.null(type) && match.arg(type,c("fixed","generalized_nn","adaptive_nn"))!="fixed"
}

.np_iv_local_calibrate <- function(record,spec,nmulti,z,w,seed,direct=FALSE) {
  y <- record$response
  settings <- record$controls
  dots <- record$dots
  previous <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(previous),add=TRUE)
  .np_rng_scope_seed(previous,seed)
  stage <- function(role,response,label) {
    x <- if (role=="z") z else w
    .np_progress_iv_set_object(label=label)
    opt <- .np_iv_deriv_stage_args(spec,x,role)
    if (identical(opt$regtype,"lp") && !("bernstein.basis" %in% names(dots)) &&
        any(opt$degree>1L)) opt$bernstein.basis <- TRUE
    for (key in c("ckerlb","ckerub")) {
      value <- dots[[key]]
      if (length(value)>1L && !is.null(names(value))) {
        cols <- names(x)[vapply(x,is.numeric,logical(1L))]
        if (!all(cols %in% names(value)) || anyDuplicated(names(value)))
          stop("Named IV kernel bounds must cover the continuous coordinates",call.=FALSE)
        dots[[key]] <- unname(value[cols])
      }
    }
    a <- c(list(xdat=x,ydat=as.numeric(response),nmulti=nmulti),opt,dots)
    b <- .np_progress_with_legacy_suppressed(do.call(npregbw,a))
    if (!identical(b$type,match.arg(dots$bwtype,c("generalized_nn","adaptive_nn"))))
      stop("IV bandwidth selection changed the requested bandwidth type",call.=FALSE)
    b
  }
  predict.stage <- function(b,x,v,g=0L) .np_iv_ad_checked(.np_iv_ad_comm(),{
    H <- .np_iv_local_rows(x,x,b,g,seq_len(nrow(x)))
    drop(.np_iv_ad_action(H,v))
  })
  initial <- stage("w",y,"E[y|w]")
  a <- predict.stage(initial,w,y)
  nested <- settings$start.from=="EEywz"
  initial.response <- if (nested) a else y
  # A fixed start still needs the pilot smoother for external interpolation.
  v <- settings$starting.values
  pilot <- if (is.null(v) || !direct)
    stage("z",initial.response,if(nested)"E[E[y|w]|z]" else "E[y|z]")
  if (is.null(v)) v <- predict.stage(pilot,z,initial.response,as.integer(direct))
  if (direct) v <- drop(.np_iv_ad_integral(z[[1L]])(matrix(v,ncol=1L)))+mean(y)
  matched <- settings$smooth.residuals
  residual <- stage("w",if(matched)y-v else v,if(matched)"E[y-phi(z)|w]" else "E[phi(z)|w]")
  if (direct) {
    # The regression stages use the chosen NN law. The scalar inverse uses
    # a separate common Gaussian reference PDF and its own integrated CDF.
    .np_progress_iv_set_object(label="Direct IV marginal")
    h <- .np_progress_with_legacy_suppressed(npudensbw(dat=z,bwmethod="normal-reference"))$bw
    record$regression.stages <- list(initial=initial,pilot=pilot,residual=residual,reverse=h)
    record$marginal.spec <- list(bwtype="fixed",ckertype="gaussian",ckerorder=2L)
    return(.np_iv_ad_calibration(record,"npregivderiv",spec,nmulti,z,w,
      list(E.y.w=initial,E.y.z=pilot,residual.w=residual,marginal=h)))
  }
  r <- if (matched) predict.stage(residual,w,y-v) else a-predict.stage(residual,w,v)
  reverse <- stage("z",r,"IV update")
  record$regression.stages <- list(initial=initial,pilot=pilot,residual=residual,reverse=reverse)
  path <- list(bw.E.y.w=.np_physical_bandwidth(initial),bw.E.y.z=.np_physical_bandwidth(pilot),
               bw.resid.w=matrix(.np_physical_bandwidth(residual),nrow=1L),
               bw.resid.fitted.w.z=matrix(.np_physical_bandwidth(reverse),nrow=1L))
  .np_iv_ad_calibration(record,"npregiv",spec,nmulti,z,w,path)
}
