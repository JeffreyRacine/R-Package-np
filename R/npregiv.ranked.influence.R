# Conditional derivative in empirical case weights. The local rank branch
# and step count are fixed. The kernel mass, intercept correction and the
# scale of the ridge vary with the empirical measure.
.np_iv_rank_score_stage <- function(x, at, h, p, owner) {
  x <- as.data.frame(x)
  at <- as.data.frame(at)
  names(at) <- names(x)
  n <- nrow(x)
  if (length(unique(x[[1L]])) <= p)
    stop("IV influence requires a resolved, unregularized local polynomial projection",
         call.=FALSE)
  idx <- which(!duplicated(at[[1L]]))
  group <- match(at[[1L]],at[[1L]][idx])
  target <- at[idx,,drop=FALSE]
  cap <- owner$panel(x,target,h,0L,details=TRUE)
  X <- cap$X
  K <- cap$K
  if (any(!is.finite(K)) || any(K<0) || any(colSums(K)<=.Machine$double.xmin))
    stop("IV inference cannot resolve the local kernel mass",call.=FALSE)
  r <- cap$ridge
  maps <- new.env(parent=emptyenv())
  rows <- function(g) {
    order <- if (g<0L) 2L else as.integer(g)
    key <- as.character(order)
    if (is.null(maps[[key]])) {
      z <- owner$get(x,target,h,order)
      if (!identical(as.numeric(z$ridge),as.numeric(r)))
        stop("IV inference cannot reproduce the selected local ridge",call.=FALSE)
      maps[[key]] <- z$H
    }
    maps[[key]]
  }
  L <- rows(0L)
  # The response is fixed during each stage differentiation. Never use
  # a stabilized inverse as proof of identification of the original design.
  prepared <- r>0
  prepared[cap$refine] <- TRUE
  stage <- lapply(seq_along(idx),function(j) {
    if (!r[j]) return(NULL)
    w <- K[,j]
    .np_iv_rank_local(x[[1L]],target[[1L]][j],w,p,check.only=TRUE)
    G <- crossprod(X,X*w)
    scale <- max(diag(G))
    steps <- r[j]*n/scale
    if (!is.finite(steps) || round(steps)<1L ||
        abs(steps-round(steps)) > 64*.Machine$double.eps*n*max(1,steps))
      stop("IV inference cannot recover the fitted ridge scale",call.=FALSE)
    top <- which(scale-diag(G) <= 8*.Machine$double.eps*n*scale)
    a <- w*X[,top[1L]]^2
    for (k in top[-1L]) if (any(a != w*X[,k]^2))
      stop("IV influence requires a differentiable local ridge scale",call.=FALSE)
    list(inv=chol2inv(chol(G+diag(r[j],ncol(X)))),column=top[1L],mass=G[1L,1L],
         fraction=round(steps)/n)
  })
  cache <- new.env(parent=emptyenv())
  score <- function(v, g=FALSE, cases=seq_along(v)) {
    v <- as.numeric(v)
    if (!identical(cache$v,v)) {
      beta <- .Call(C_np_iv_case_qr,X,K,v,prepared)
      mu <- numeric(length(r))
      for (j in which(r>0)) {
        a <- stage[[j]]
        rhs <- crossprod(X,K[,j]*v)
        mu[j] <- rhs[1L]/a$mass
        rhs[1L] <- rhs[1L]+r[j]*mu[j]
        beta[,j] <- a$inv%*%rhs
      }
      # Keep only the residual and the three dual vectors per
      # sensitive site. Never retain an entire batch of QR factors.
      cache$local <- lapply(cap$refine,function(j) {
        cell <- .np_iv_rank_local(x[[1L]],target[[1L]][j],K[,j],p)
        response <- cell$sw*v
        coef <- cell$inv %*% crossprod(cell$B,response)
        list(residual=response-drop(cell$B %*% coef),dual=cell$dual)
      })
      cache$beta <- beta
      cache$mu <- mu
      cache$v <- v
    }
    H <- rows(g)
    U <- X[cases,,drop=FALSE]
    ans <- H[,cases,drop=FALSE] * (rep(v[cases],each=length(idx))-t(cache$beta)%*%t(U))
    order <- if (g<0L) 2L else as.integer(g)
    for (k in seq_along(cap$refine)) {
      cell <- cache$local[[k]]
      ans[cap$refine[k],] <- cell$dual[cases,order+1L]*cell$residual[cases]
    }
    if (any(r>0)) {
      E <- W.lp(xdat=x,exdat=target,degree=p,gradient.vec=if (order) order)
    }
    for (j in which(r>0)) {
      a <- stage[[j]]
      b <- cache$beta[,j]
      mu <- cache$mu[j]
      w <- K[cases,j]
      dual <- drop(a$inv%*%E[j,])
      local <- drop(U%*%dual)
      dmu <- w*(v[cases]-mu)/a$mass
      dl <- a$fraction*w*U[,a$column]^2
      ans[j,] <- w*local*(v[cases]-drop(U%*%b)) +
        r[j]*dual[1L]*dmu + dl*(dual[1L]*mu-sum(dual*b))
    }
    ans[group,,drop=FALSE]
  }
  # Expose the actual local basis and exceptional equations only when
  # the adaptive owner asks. The closures live for one bounded block.
  parts <- function() {
    list(X=X,K=K,group=group,r=r,stage=stage,prepared=prepared,refine=cap$refine,
         local=function(j) .np_iv_rank_local(x[[1L]],target[[1L]][j],K[,j],p),
         eval=function() W.lp(xdat=x,exdat=target,degree=p,gradient.vec=NULL))
  }
  list(level=L[group,,drop=FALSE],rows=function(g)rows(g)[group,,drop=FALSE],score=score,
       parts=parts)
}

# Each equal evaluation point has the same whole case derivative.
# Preserve every donor column, including perturbations of both stages.
# A reverse action must consume the original left weights in order.
.np_iv_rank_stream <- function(n, at, ranked) {
  full <- .np_iv_stream(n,nrow(at),function(i) ranked(at[i,,drop=FALSE]))
  sites <- at[[1L]]
  if (!anyDuplicated(sites)) return(full)
  first <- which(!duplicated(sites))
  m <- length(first)
  if (m>128L || 4L*m>length(sites) || n*as.double(m)>524288) return(full)
  group <- match(sites,sites[first])
  last <- block <- NULL
  reduced <- .np_iv_stream(n,m,function(i) {
    if (!identical(i,last)) {
      block <<- ranked(at[first[i],,drop=FALSE])
      last <<- i
    }
    block
  })
  action <- function(v,g=0L,cases=integer(),J=NULL,sign=1,left=NULL) {
    if (!is.null(left)) return(full(v,g,cases,J,sign,left))
    result <- reduced(v,g,cases,J,sign)
    list(result[[1L]][group],result[[2L]][group,,drop=FALSE])
  }
  attr(action,"repeated.sites") <- TRUE
  action
}
