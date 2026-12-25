# Integrated density kernels without an observation-by-observation Gram.
# On either boundary the more distant centre sets the overlap limit.
# With u=(centre-t)/h the other kernel is cubic in its displacement d:
# (1-(u+d)^2) (a-d*b). Integrate its four coefficients once per centre.
.np_bho_edge <- function(v,h,gl) {
  end <- min(h,.5)
  l <- pmax(v-h,0)
  ok <- which(l<end)
  ans <- matrix(0,length(v),4L)
  if (!length(ok)) return(ans)
  start <- l[ok]
  for (cut in sort(unique(c(min(end,max(0,1-h)),end)))) {
    width <- pmax(cut-start,0)
    if (!any(width>0)) next
    for (j in seq_along(gl$t)) {
      t <- start+gl$t[j]*width
      u <- (v[ok]-t)/h
      left <- pmax(-1,-t/h)
      right <- pmin(1,(1-t)/h)
      moment <- function(k) .75*((right^(k+1)-left^(k+1))/(k+1)-
                                   (right^(k+3)-left^(k+3))/(k+3))
      m0 <- moment(0); m1 <- moment(1); m2 <- moment(2)
      den <- m0*m2-m1^2
      if (any(!is.finite(den) | den<=64*.Machine$double.eps*m0*m2))
        stop("unresolved kernel moment matrix")
      b <- m1/den
      a <- m2/den-u*b
      base <- 1-u*u
      ans[ok,] <- ans[ok,,drop=FALSE]+
        (gl$wt[j]*width*(.75/h)^2*base*a)*
        cbind(base*a,-2*u*a-base*b,2*u*b-a,b)
    }
    start <- pmax(start,cut)
  }
  ans
}

.np_bho_axis <- function(v,h,mass=NULL) {
  if (is.factor(v)) return(list(code=as.integer(v),mass=mass))
  group <- match(v,unique(v))
  a <- unique(v)
  gl <- .np_bh_gl(24L)
  L <- .np_bho_edge(a,h,gl)
  R <- .np_bho_edge(1-a,h,gl)
  diagonal <- L[,1L]+R[,1L]
  if (h<.5) diagonal <- diagonal+.np_bho_middle(a,a,h)
  err <- max(abs(diagonal-.np_bh_pair(a,a,h,.np_bh_gl(16L),FALSE)))/max(diagonal)
  if (!is.finite(err) || err>1e-8 || any(diagonal<=0))
    stop("unresolved BH integral")
  list(v=v,L=L[group,,drop=FALSE],R=R[group,,drop=FALSE],error=err)
}

# Interior polynomial integrated about the midpoint of the centres.
.np_bho_middle <- function(lo,hi,h) {
  half <- (hi-lo)/(2*h)
  d <- half^2
  a <- pmax((h-lo)/h-half,half-1)
  b <- pmin(((1-h)-hi)/h+half,1-half)
  (.75^2/h)*pmax(b-a,0)*((1-d)^2-(2/3)*(1+d)*(a^2+a*b+b^2)+
    ((a^2+b^2)*(a^2+a*b+b^2)-a^2*b^2)/5)
}

.np_bho_rows <- function(axes,i,n,h) {
  m <- length(i)
  j <- rep(seq_len(n),each=m)
  k <- rep(i,n)
  result <- rep(1,length(j))
  for (s in axes) {
    if (!is.null(s$code)) {
      a <- s$code[k]
      b <- s$code[j]
      value <- if (is.null(s$mass)) a==b else .np_exog_mass_pair(s$mass,a,b)
    } else {
      overlap <- which(abs(s$v[k]-s$v[j])<2*h)
      lo <- k[overlap]
      hi <- j[overlap]
      sw <- which(s$v[lo]>s$v[hi])
      hi[sw] <- k[overlap[sw]]
      lo[sw] <- j[overlap[sw]]
      delta <- (s$v[lo]-s$v[hi])/h
      value <- s$L[hi,4L]+s$R[lo,4L]
      for (r in 3:1) value <- value*delta+(s$L[hi,r]+s$R[lo,r])
      if (h<.5) value <- value+.np_bho_middle(s$v[lo],s$v[hi],h)
      sparse <- numeric(length(k))
      sparse[overlap] <- value
      value <- sparse
    }
    result <- result*value
  }
  if (any(!is.finite(result))) stop("nonfinite BH integrated rows")
  matrix(result,m,n)
}

# Unit-penalty Gaussian regression in orthonormal profile coordinates.
# Only the sampled columns of the kernel are required. When the residual
# trace certificate fails, solve the actual system in panels instead.
.np_bho_kernel <- function(g,i) {
  out <- tcrossprod(g$r[i],g$r)
  for (v in g$coord) out <- out*exp(-.5*(outer(v[i],v,"-")/g$h)^2)
  for (a in g$factor) {
    v <- a$value
    out <- out*if (a$ordered) a$lambda^abs(outer(v[i],v,"-")) else
      a$lambda+(1-a$lambda)*outer(v[i],v,"==")
  }
  out
}

.np_bho_inverse <- function(g,cap) {
  r <- g$r
  n <- length(r)
  cap <- min(n,cap)
  if (cap<1L) return(list(error=sum(r^2)))
  L <- matrix(0,n,cap)
  d <- r^2
  stop.at <- 8*.Machine$double.eps*max(d)
  used <- 0L
  for (j in seq_len(cap)) {
    p <- which.max(d)
    if (d[p]<=stop.at) break
    a <- drop(.np_bho_kernel(g,p))
    if (j>1L) {
      t <- seq_len(j-1L)
      a <- a-drop(L[,t,drop=FALSE]%*%L[p,t])
    }
    L[,j] <- a/sqrt(d[p])
    d <- d-L[,j]^2
    used <- j
    if (any(!is.finite(d))) stop("nonfinite BH kernel residual")
  }
  error <- sum(abs(d))
  if (error>1e-9) return(list(error=error))
  L <- L[,seq_len(used),drop=FALSE]
  # By positivity, the trace bounds the residual spectral norm.
  U <- chol(diag(ncol(L))+crossprod(L))
  F <- t(forwardsolve(t(U),t(L)))
  list(F=F,error=error)
}

.np_bho_solve <- function(g,b) {
  applyA <- function(p) {
    ans <- p
    for (i in .np_exog_tile(nrow(p)))
      ans[i,] <- p[i,,drop=FALSE]+.np_bho_kernel(g,i)%*%p
    ans
  }
  # Independent CG recurrences. Certify each true residual separately.
  active <- seq_len(ncol(b))
  x <- matrix(0,nrow(b),ncol(b))
  norm <- sqrt(colSums(b^2))
  p <- r <- b
  rr <- norm^2
  for (i in seq_len(nrow(b)+1L)) {
    use <- which(sqrt(rr)>1e-12*norm[active])
    if (!length(use)) break
    active <- active[use]
    p <- p[,use,drop=FALSE]
    a <- applyA(p)
    den <- colSums(p*a)
    if (any(!is.finite(den) | den<=0)) stop("unresolved BH kernel iteration")
    step <- rr[use]/den
    x[,active] <- x[,active,drop=FALSE]+sweep(p,2L,step,"*")
    r <- r[,use,drop=FALSE]-sweep(a,2L,step,"*")
    next.rr <- colSums(r^2)
    p <- r+sweep(p,2L,next.rr/rr[use],"*")
    rr <- next.rr
  }
  delta <- sqrt(colSums((b-applyA(x))^2))
  if (any(!is.finite(delta) | delta>1e-10*norm))
    stop("unresolved BH kernel solve residual")
  x
}

.np_bho_q <- function(g,b) {
  if (!is.null(g$V)) return(b-g$V%*%(g$J%*%crossprod(g$V,b)))
  for (j in 1:2)
    b <- .np_bho_solve(g,b)-g$trend%*%crossprod(g$trend,b)
  b
}

.np_bho_fit <- function(d,n,lambda,limit=512L) {
  numeric.axis <- !vapply(d,is.factor,TRUE)
  exact <- !numeric.axis
  smooth <- which(lambda>0)
  exact[smooth] <- FALSE
  cell <- if (any(exact)) .np_exog_codes(d[exact]) else rep.int(1L,n)
  blocks <- split(seq_len(n),cell)
  bandwidth <- profiles <- bound <- numeric(length(blocks))
  solver <- character(length(blocks))
  qvar <- numeric(n)
  for (s in seq_along(blocks)) {
    i <- blocks[[s]]
    m <- length(i)
    dims <- sum(numeric.axis)
    if (m<=dims+1) stop("insufficient observations within an exact profile")
    axes <- which(numeric.axis | seq_along(d) %in% smooth)
    id <- if (length(axes)) .np_exog_codes(lapply(d[axes],function(a) a[i])) else rep.int(1L,m)
    at <- i[!duplicated(id)]
    k <- length(at)
    f <- as.double(tabulate(id))
    r <- sqrt(f)
    h <- .5*m^(-1/(6+dims))
    T <- matrix(r,k,1L)
    for (v in d[numeric.axis]) T <- cbind(T,r*(v[at]-mean(v[i])))
    ev <- eigen(crossprod(T),symmetric=TRUE,only.values=TRUE)$values
    if (min(ev)<=m*1e-10) stop("insufficient affine rank within a conditioning profile")
    g <- list(r=r,h=h,coord=lapply(d[numeric.axis],function(a) a[at]),
      factor=lapply(smooth,function(j) {
        a <- d[[j]]
        v <- as.integer(a[at])
        list(ordered=is.ordered(a),lambda=lambda[j],value=if (is.ordered(a)) dlev(a)[v] else v)
      }))
    inv <- .np_bho_inverse(g,min(limit,floor(2^21/k)))
    F <- inv$F
    CT <- if (is.null(F)) .np_bho_solve(g,T) else T-F%*%crossprod(F,T)
    U <- crossprod(T,CT)
    ev <- eigen(U,symmetric=TRUE,only.values=TRUE)$values
    if (min(ev)<=1e-10*max(ev)) stop("unresolved affine trend")
    trend <- t(forwardsolve(t(chol(U)),t(CT)))
    if (max(abs(CT-trend%*%crossprod(trend,T))/r)>1e-8) stop("affine reproduction failed")
    if (is.null(F)) {
      g$trend <- trend
      q <- numeric(k)
      for (j in .np_exog_tile(k)) {
        I <- matrix(0,k,length(j))
        I[cbind(j,seq_along(j))] <- 1
        q[j] <- colSums(.np_bho_q(g,I)^2)
      }
      solver[s] <- "CG"
    } else {
      V <- cbind(F,trend)
      D <- crossprod(V)
      J <- 2*diag(ncol(V))-D
      g <- list(V=V,J=J)
      # R = I - VV', Q = R^2. diag(Q'Q) without forming either square.
      q <- 1+rowSums(V*(V%*%(J%*%D%*%J-2*J)))
      # For a near-interpolated singleton the expansion subtracts
      # nearly equal numbers. Re-evaluate its squared column norm.
      small <- which(f==1 & q<sqrt(.Machine$double.eps))
      if (length(small)) for (pos in .np_exog_tile(length(small),64L)) {
        j <- small[pos]
        I <- matrix(0,k,length(j))
        I[cbind(j,seq_along(j))] <- 1
        q[j] <- colSums(.np_bho_q(g,I)^2)
      }
      solver[s] <- "certified factor"
    }
    qvar[i] <- (1-1/f+q/f)[id]
    blocks[[s]] <- list(i=i,id=id,r=r,g=g)
    bandwidth[s] <- h
    profiles[s] <- k
    bound[s] <- inv$error
  }
  if (any(!is.finite(qvar)) || min(qvar)<=1e-12)
    stop("insufficient conditional residual support for the refined fit")
  list(blocks=blocks,qvar=qvar,profiles=sum(profiles),bandwidth=bandwidth,
       solver=solver,trace.bound=bound)
}

.np_bho_apply <- function(fit,M) {
  out <- as.matrix(M)
  for (s in fit$blocks) {
    a <- out[s$i,,drop=FALSE]
    if (length(s$r)==length(s$i)) {
      out[s$i,] <- .np_bho_q(s$g,a)
    } else {
      b <- rowsum(a,s$id,reorder=FALSE)/s$r
      out[s$i,] <- a+((.np_bho_q(s$g,b)-b)/s$r)[s$id,,drop=FALSE]
    }
  }
  out
}

# Slices of the joint projection. Deletion applies to the observed
# statistic only. The published correction retains its self-contribution.
.np_bho_gram <- function(cols,b,mass=NULL) {
  id <- .np_exog_codes(cols)
  at <- which(!duplicated(id))
  axes <- lapply(seq_along(cols),function(j)
    .np_bho_axis(cols[[j]][at],b,mass[[j]]))
  list(id=id,k=length(at),axes=axes,b=b)
}

.np_bho_times <- function(A,gram) {
  k <- gram$k
  group <- k<ncol(A)
  if (group) A <- t(rowsum(t(A),gram$id,reorder=FALSE))
  out <- matrix(0,nrow(A),k)
  width <- min(128L,max(1L,floor(2^16/k)))
  for (j in .np_exog_tile(k,width))
    out[,j] <- tcrossprod(A,.np_bho_rows(gram$axes,j,k,gram$b))
  if (group) out[,gram$id,drop=FALSE] else out
}

# Retain even the NULL decisions. The model is replaced at every stage.
.np_bho_maps <- function(s) {
  if (s$refined) return(list(wx=.np_bh_profiles(c(s$w,s$x),s$n)))
  list(x=.np_bh_profiles(s$x,s$n),w=.np_bh_profiles(s$w,s$n),
       z=.np_bh_profiles(s$z,s$n))
}

.np_bho_projection <- function(s,i) {
  n <- s$n
  if (s$refined) {
    A <- .np_bh_rows(c(s$w,s$x),i,n,s$b,mass=s$mwx,map=s$maps$wx)/n
    A[cbind(seq_along(i),i)] <- 0
    return(list(A=A))
  }
  X <- .np_bh_rows(s$x,i,n,s$b,map=s$maps$x)
  W <- .np_bh_rows(s$w,i,n,s$b,map=s$maps$w)
  D <- X*.np_bh_rows(s$z,i,n,s$b,map=s$maps$z)
  C <- X*(W-.np_bho_times(D/(n*s$d[i]),s$kw))/n
  A <- X*W/n
  A[cbind(seq_along(i),i)] <- 0
  list(A=A,C=C)
}

.np_bho_task <- function(a,rank,state) {
  i <- a$ids
  ans <- list(ids=i,rank=rank)
  if (!length(i)) return(ans)
  s <- state$model
  if (a$type=="bh.deleted")
    return(c(ans,.np_bh_loo(s$y,c(s$z,s$x),i,s$h,s$order)))
  if (a$type!="bh.operator") stop("unknown BH operator request")
  if (is.null(s[["maps"]])) {
    s$maps <- .np_bho_maps(s)
    state$model <- s
  }
  n <- s$n
  L <- .np_bho_projection(s,i)
  # Form only these rows of the observation-space Gram, multiplying
  # the integrated Z kernel before the control kernel.
  first <- isTRUE(a$first)
  A <- .np_bho_times(if (s$refined) L$A else if (first) rbind(L$A,L$C) else L$C,s$kz)
  m <- length(i)
  rows <- seq_len(m)
  if (first && !s$refined) {
    obs <- A[rows,,drop=FALSE]
    A <- A[m+rows,,drop=FALSE]
    ans$scale <- sum(obs*L$A)
    ans$signal <- numeric(m)
    ans$raw <- sum(A*L$C*s$e[i]^2)
  }
  L <- NULL
  G <- matrix(0,m,n)
  # With no controls move the common W Gram onto the left block.
  # This avoids rebuilding every corrected feature for every pair of tiles.
  adjoint <- !s$refined && !length(s$x)
  if (adjoint) left <- .np_bho_times(A,s$kw)/n
  for (j in .np_exog_tile(n,s$step)) {
    if (adjoint) {
      W <- .np_bh_rows(s$w,j,n,s$b,map=s$maps$w)
      D <- .np_bh_rows(s$z,j,n,s$b,map=s$maps$z)/s$d[j]
      G[,j] <- (tcrossprod(A,W)-tcrossprod(left,D))/n
      if (first) {
        W[cbind(seq_along(j),j)] <- 0
        ans$signal <- ans$signal+drop(tcrossprod(obs,W)%*%s$e[j])/n
      }
      next
    }
    R <- .np_bho_projection(s,j)
    X <- if (!length(s$x)) 1 else {
      v <- rep(i,length(j))
      w <- rep(j,each=m)
      gram <- rep(1,length(v))
      for (axis in s$x)
        gram <- gram*.np_bh_pair(axis[v],axis[w],s$b,NULL,TRUE)
      matrix(gram,m)
    }
    if (s$refined) {
      G[,j] <- tcrossprod(A,R$A)*X
    } else {
      if (first) ans$signal <- ans$signal+drop((tcrossprod(obs,R$A)*X)%*%s$e[j])
      G[,j] <- tcrossprod(A,R$C)*X
    }
  }
  ans$draw <- colSums(s$panel[i,,drop=FALSE]*(G%*%s$panel))/n
  if (!first) return(ans)
  if (s$refined) {
    ans$scale <- sum(G[cbind(rows,i)])
    ans$signal <- drop(G%*%s$e)
    # Exact contributions to diag(Q G Q), including off-block terms.
    ans$energy <- numeric(n)
    for (r in .np_exog_tile(m,min(64L,m))) {
      I <- matrix(0,n,length(r))
      I[cbind(i[r],seq_along(r))] <- 1
      ans$energy <- ans$energy+rowSums(.np_bho_apply(s$fit,I)*
                               .np_bho_apply(s$fit,t(G[r,,drop=FALSE])))
    }
  } else {
    ans$energy <- G[cbind(rows,i)]
  }
  ans$score <- s$e[i]*ans$signal/n
  ans$signal <- NULL
  ans
}

.np_bho_step <- function(n) {
  min(320L,max(1L,floor(2^19/n)),max(1L,floor(n/4)))
}

# A PSD quadratic form can accumulate a tiny negative sign. Restrict
# recovery to roundoff small relative to BOTH the reference expectation
# and an observed norm bound (trace of the Gram times squared norm).
.np_bho_score <- function(value,trace,bound) {
  if (!is.finite(value)) stop("unresolved BH operator score")
  if (value>=0) return(value)
  if (!is.finite(bound) || bound<=0 ||
      -value>64*.Machine$double.eps*min(trace,bound))
    stop("unresolved BH operator score")
  warning("BH statistic rounded to zero within numerical precision",call.=FALSE)
  0
}

.np_bho_normals <- function(s,B,seed,size,session) {
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope),add=TRUE)
  .np_rng_scope_seed(scope,seed)
  n <- s$n
  done <- exceed <- 0
  width <- min(512L,max(1L,floor(2^21/n)))
  # Tiling is independent of rank count, including the reduction order.
  s$step <- .np_bho_step(n)
  batches <- .np_exog_tile(n,s$step)
  work <- integer(size)
  energy <- score <- numeric(n)
  scale <- raw <- 0
  while (done<B) {
    count <- min(width,B-done)
    panel <- matrix(stats::rnorm(n*count),n,count)
    s$panel <- if (s$refined) .np_bho_apply(s$fit,panel*sqrt(s$v)) else panel*s$e
    panel <- NULL
    .np_exog_stage(s,size,session)
    reference <- numeric(count)
    for (j in seq.int(1L,length(batches),by=size)) {
      packets <- lapply(seq_len(size),function(k) {
        t <- j+k-1L
        list(type="bh.operator",owner=k-1L,first=done==0,
             ids=if (t<=length(batches)) batches[[t]] else integer())
      })
      for (part in session$exchange(packets)) {
        i <- part$ids
        if (!length(i)) next
        if (!done) {
          work[part$rank+1L] <- work[part$rank+1L]+length(i)
          score[i] <- part$score
          scale <- scale+part$scale
          if (s$refined) energy <- energy+part$energy else {
            energy[i] <- part$energy
            raw <- raw+part$raw
          }
        }
        reference <- reference+part$draw
      }
    }
    if (!done) {
      if (sum(work)!=n) stop("incomplete BH operator rows")
      computed <- sum(score)
      if (!s$refined && (!is.finite(raw) || !is.finite(scale) ||
             raw<=1e-24*scale*diff(range(s$y))^2)) stop("unresolved BH score variance")
      energy <- energy*s$v/n
      trace <- sum(energy)
      if (any(!is.finite(energy)) || !is.finite(trace) || trace<=0 ||
          (s$refined && trace<=1e-24*diff(range(s$y))^2) ||
          min(energy)< -1e-10*trace) stop("unresolved BH operator variance")
      value <- .np_bho_score(computed,trace,scale*mean(s$e^2))
    }
    if (any(!is.finite(reference) | reference<0)) stop("unresolved BH operator draw")
    exceed <- exceed+sum(reference>=value)
    done <- done+count
  }
  tail <- list(p=(1+exceed)/(B+1),B=B,seed=seed,exceed=exceed,
               resolution=1/(B+1),law="Gaussian quadratic form, plus-one tail")
  list(statistic=c(BH=value),p.value=tail$p,rows.by.rank=work,energy=energy,
       calibration=list(engine="operator",row.width=s$step,panel.width=width,
                        score.roundoff=computed-value,
                        spectrum=list(trace=trace),tail=tail))
}

.np_bho_original <- function(y,z,x,w,b,h,order,dims,B,seed,size,session) {
  n <- length(y)
  s <- list(y=y,n=n,z=z,x=x,w=w,b=b,h=h,order=order,refined=FALSE)
  .np_exog_stage(s,size,session)
  den <- matrix(0,n,5L)
  e <- numeric(n)
  for (block in .np_exog_tile(n)) {
    parts <- .np_exog_assign(block,size)
    for (a in session$exchange(lapply(seq_len(size),function(k)
      list(owner=k-1L,type="bh.deleted",ids=parts[[k]])))) {
      i <- a$ids
      if (!length(i)) next
      e[i] <- a$e
      den[i,] <- cbind(a$den,a$d,a$leverage,a$ratio,a$neighbors)
    }
  }
  diagnostics <- c(min.den=min(abs(den[,1L])),min.d=min(den[,2L]),
        max.weight=max(den[,3L]),min.ratio=min(den[,4L]),
        min.neighbors=min(den[,5L]),negative=sum(den[,1L]<0))
  if (diagnostics["negative"]>0 || diagnostics["min.ratio"]<1e-4)
    warning("BH signed deleted mass is negative or nearly cancels",call.=FALSE)
  if (diagnostics["max.weight"]>1+sqrt(.Machine$double.eps))
    warning("BH deleted regression uses individual weights exceeding one in magnitude",call.=FALSE)
  s$d <- den[,2L]
  s$e <- e
  s$v <- e^2
  s$kw <- .np_bho_gram(w,b)
  s$kz <- .np_bho_gram(z,b)
  ans <- .np_bho_normals(s,B,seed,size,session)
  share <- ans$energy/sum(ans$energy)
  if (max(share)>.5)
    warning("One observation contributes over half the BH covariance trace",call.=FALSE)
  ans$energy <- NULL
  ans$support <- list(diagnostics=diagnostics,numeric.dimensions=dims,
    max.trace.share=max(share),trace.row=which.max(share),trace.effective.n=1/sum(share^2),
    numeric="sample range",factors="exact counting measure")
  ans$calibration <- c(list(approximation="integrated",h=h,b=b,order=order),ans$calibration)
  ans$method <- "Experimental Blundell-Horowitz integrated test"
  ans
}

.np_bho_refined <- function(y,z,x,w,b,fit,v,mz,mwx,B,seed,size,session) {
  n <- length(y)
  s <- list(n=n,y=y,z=z,x=x,w=w,b=b,fit=fit,refined=TRUE,v=v,mwx=mwx,
            e=drop(.np_bho_apply(fit,y)))
  s$kz <- .np_bho_gram(z,b,mz)
  ans <- .np_bho_normals(s,B,seed,size,session)
  ans$support <- list()
  ans$calibration <- c(list(b=b,solver=fit$solver,factor.residual=fit$trace.bound),ans$calibration)
  ans$method <- "Blundell-Horowitz integrated projection with corrected kernel fit (experimental)"
  ans
}

# Only named workspace failures may select the alternative calculation.
# An unresolved statistic, fit or rank must propagate to the caller.
.np_bho_capacity <- function(...) {
  stop(errorCondition(paste0(...),class="np_bh_capacity"))
}

.np_bho_dispatch <- function(y,z,w,x,statistic,B,seed,control,size,session,rule) {
  engine <- if ("engine" %in% names(control))
    .np_exog_choice(control[["engine"]],c("auto","spectral","operator"),"engine") else "auto"
  control[["engine"]] <- NULL
  if (rule=="refined") {
    if (length(setdiff(names(control),c("mean.lambda","projection.lambda"))))
      stop("refined BH only takes engine, mean.lambda and projection.lambda")
    .np_exog_lambda(control,"projection.lambda",c(z,w,x))
  }
  paper <- identical(control[["approximation"]],"schooling")
  if (paper && engine=="operator")
    stop("the schooling comparison uses the spectral engine")
  run <- function(op) {
    if (rule=="refined")
      .np_exog_k2(y,z,w,x,"blundell-horowitz",statistic,B,seed,control,size,session,op)
    else .np_exog_bh_general(y,z,w,x,control,size,session,B,seed,op)
  }
  if (engine!="auto" || paper) return(run(engine=="operator"))
  warned <- character()
  attempt <- function(w) warned <<- c(warned,conditionMessage(w))
  tryCatch(withCallingHandlers(run(FALSE),warning=attempt),np_bh_capacity=function(err) {
    if (isTRUE(getOption("np.messages",TRUE))) {
      n <- length(y)
      profiles <- max(.np_exog_codes(c(z,x)))
      message("BH spectral workspace exceeded, using the Gaussian operator (n = ",
              n,", Z/X profiles = ",profiles,", row blocks per panel = ",
              ceiling(n/.np_bho_step(n)),"). This can be slow.")
    }
    once <- function(w) {
      if (conditionMessage(w) %in% warned) tryInvokeRestart("muffleWarning")
    }
    ans <- withCallingHandlers(run(TRUE),warning=once)
    ans$calibration$workspace <- conditionMessage(err)
    ans
  })
}
