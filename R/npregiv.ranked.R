# The same resolved projection drives new higher-order scalar Tikhonov fits,
# their fixed-path operators and the influence calculation. Stored records
# without this tag continue to replay their original arithmetic.
.np_iv_ranked <- function(s) identical(s[["projection",exact=TRUE]], "ranked")

.np_iv_rank_scope <- function(z, w, p, dots) {
  if (p < 2L || ncol(z) != 1L || ncol(w) != 1L ||
      !is.numeric(z[[1L]]) || !is.numeric(w[[1L]])) return(FALSE)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))) ||
      length(setdiff(names(dots), c("bwmethod","debug","bw.init",
        "bwtype","ckertype","ckerorder","bandwidth.divide"))))) return(FALSE)
  (is.null(dots[["bwtype"]]) || identical(dots[["bwtype"]], "fixed")) &&
    (is.null(dots[["ckertype"]]) || identical(dots[["ckertype"]], "gaussian")) &&
    (is.null(dots[["ckerorder"]]) || isTRUE(dots[["ckerorder"]] == 2L)) &&
    (is.null(dots[["bandwidth.divide"]]) || isTRUE(dots[["bandwidth.divide"]]))
}

.np_iv_rank_bw <- function(x, h, p, y, method="cv.ls") {
  npregbw(xdat=x, ydat=y, bws=as.numeric(h), regtype="lp",
          degree=p, basis="glp", bernstein.basis=TRUE, bwmethod=method,
          bandwidth.compute=FALSE)
}

.np_iv_rank_cv <- function(x, y, h, degree, method, cache=NULL) {
  if (any(!is.finite(h)) || any(h <= 0)) return(sqrt(.Machine$double.xmax))
  x <- as.data.frame(x)
  y <- as.numeric(y)
  # The fixed-degree evaluation entry reads its candidate from bw$bw
  # and computes scales from x. Keep the template local to this loss,
  # training sample and degree. It is never used for a fitted row.
  key <- list(x,y,degree,method)
  if (is.null(cache) || !identical(cache$key,key)) {
    # Numeric accumulation for a loss always sees the same records.
    # The response breaks exact predictor ties only within this loss.
    idx <- order(x[[1L]],y,method="radix")
    x <- x[idx,,drop=FALSE]
    y <- y[idx]
    bw <- .np_iv_rank_bw(x,h,degree,y,method)
    groups <- .np_iv_rank_groups(x,y,degree,method)
    if (!is.null(cache)) {
      cache$key <- key
      cache$groups <- groups
      cache$template <- bw
      cache$x <- x
      cache$y <- y
    }
  } else {
    x <- cache$x
    y <- cache$y
    groups <- cache$groups
    bw <- cache$template
    bw$bw[] <- as.numeric(h)
  }
  if (!is.null(groups)) {
    loss <- .np_iv_rank_group_loss(x,y,h,degree,bw,groups,cache)
    if (!is.null(loss)) return(loss)
  }
  cv <- .npregbw_eval_only(x,y,bw)
  if (isTRUE(cv$num.feval.fast[1L]>0) && diff(range(x[[1L]])) < h)
    return(.np_iv_rank_wide_cv(x,as.numeric(y),h,degree,method))
  unname(cv$objective[1L])
}

# Cache only bounded repeated-site blocks in this computation. Never put
# rows or a live closure into a fitted object, tuning record or saved plot.
.np_iv_rank_owner <- function(p) {
  force(p)
  blocks <- list()
  states <- list()
  layout <- function(x,h) {
    key <- list(x[[1L]],names(x),as.numeric(h))
    for (item in states) if (identical(item$key,key)) return(item)
    # Keep a consistent rank decision across permutations of the data.
    # Identical predictors have identical kernel and design entries.
    inverse <- NULL
    if (is.unsorted(x[[1L]])) {
      index <- order(x[[1L]],method="radix")
      inverse <- integer(length(index))
      inverse[index] <- seq_along(index)
      x <- x[index,,drop=FALSE]
    }
    bw <- .np_iv_rank_bw(x,h,p,numeric(nrow(x)))
    item <- list(key=key,x=x,bw=bw,inverse=inverse)
    states <<- c(list(item),states[seq_len(min(length(states),3L))])
    item
  }
  panel <- function(x,at,h,g,details=FALSE) {
    item <- layout(x,h)
    a <- .npRmpi_with_local_regression(.np_iv_rank_panel(item$x,at,h,p,item$bw,g,details))
    inverse <- item$inverse
    if (is.null(inverse)) return(a)
    # Restore the original donor order before any response or contrast.
    if (details) {
      a$X <- a$X[inverse,,drop=FALSE]
      a$K <- a$K[inverse,,drop=FALSE]
      return(a)
    }
    H <- a[,inverse,drop=FALSE]
    attr(H,"ridge.used") <- attr(a,"ridge.used",exact=TRUE)
    H
  }
  # The projection traverses every training site. When a full row table
  # exceeds the budget, keep one column per tied predictor if expansion
  # reproduces the original coefficients exactly. Products are still
  # accumulated over all donors in the original order.
  pack <- TRUE
  packed.rows <- function(x, u, h, g, width) {
    xx <- x[[1L]]
    first <- match(u,xx)
    donor <- match(xx,u)
    m <- length(u)
    H <- matrix(0,m,m)
    ridge <- numeric(m)
    for (i in .np_iv_chunks(seq_len(m),width)) {
      z <- panel(x,x[first[i],,drop=FALSE],h,g)
      r <- attr(z,"ridge.used",exact=TRUE)
      if (length(r)!=length(i) || any(!is.finite(r)) || any(!is.finite(z)))
        stop("unresolved ranked IV projection",call.=FALSE)
      part <- z[,first,drop=FALSE]
      if (!identical(as.double(z),as.double(part[,donor,drop=FALSE]),num.eq=FALSE))
        return(NULL)
      H[i,] <- part
      ridge[i] <- r
    }
    list(H=H,ridge=ridge,donor=donor)
  }
  get.rows <- function(x, at, h, g, training=FALSE) {
    x <- as.data.frame(x)
    at <- as.data.frame(at)
    names(at) <- names(x)
    xx <- x[[1L]]
    key <- list(xx,as.numeric(h),as.integer(g))
    for (item in blocks) {
      if (identical(item$key,key)) {
        index <- match(at[[1L]],item$u)
        if (!anyNA(index)) {
          if (!is.null(item$donor)) {
            if (!training) next
            return(list(H=item$H[index,item$donor,drop=FALSE],ridge=item$ridge[index]))
          }
          return(list(H=item$H[index,,drop=FALSE], ridge=item$ridge[index]))
        }
        break
      }
    }
    width <- max(1L,min(512L,floor(262144/nrow(x))))
    u <- unique(xx)
    cache <- length(u) <= min(512L,width)
    if (cache) {
      index <- match(at[[1L]],u)
      cache <- !anyNA(index)
    }
    if (training && pack && length(u)>width && length(u)<=512L &&
        4L*length(u)<=nrow(x)) {
      index <- match(at[[1L]],u)
      if (!anyNA(index)) {
        a <- packed.rows(x,u,h,g,width)
        if (!is.null(a)) {
          entry <- c(list(key=key,u=u),a)
          blocks <<- c(list(entry),blocks[seq_len(min(length(blocks),7L))])
          return(list(H=a$H[index,a$donor,drop=FALSE],ridge=a$ridge[index]))
        }
        pack <<- FALSE
      }
    }
    target <- if (cache) x[match(u,xx),,drop=FALSE] else at
    H <- matrix(0,nrow(target),nrow(x))
    ridge <- numeric(nrow(target))
    for (i in .np_iv_chunks(seq_len(nrow(target)),width)) {
      z <- panel(x,target[i,,drop=FALSE],h,g)
      r <- attr(z,"ridge.used",exact=TRUE)
      if (length(r)!=length(i) || any(!is.finite(r)) || any(!is.finite(z)))
        stop("unresolved ranked IV projection",call.=FALSE)
      H[i,] <- z
      ridge[i] <- r
    }
    if (cache) {
      entry <- list(key=key,u=u,H=H,ridge=ridge)
      blocks <<- c(list(entry),blocks[seq_len(min(length(blocks),7L))])
      H <- H[index,,drop=FALSE]
      ridge <- ridge[index]
    }
    list(H=H,ridge=ridge)
  }
  rows <- function(mydata.train, mydata.eval=NULL, bws, p, deriv=0L,
                   deriv.index=1L, ..., .iv.row.index=NULL, .iv.report=NULL) {
    if (is.null(mydata.eval)) mydata.eval <- mydata.train
    a <- get.rows(mydata.train,mydata.eval,bws,deriv,training=!is.null(.iv.report))
    for (j in which(a$ridge>0)) {
      row <- if (is.null(.iv.row.index)) j else .iv.row.index[j]
      if (is.null(.iv.report)) .np_iv_tikh_warning(row,a$ridge[j],TRUE)
      else .iv.report(row,a$ridge[j],TRUE)
    }
    a$H
  }
  stage <- function(x,at,h,g,cache) {
    force(x); force(at); force(h); force(g)
    .np_iv_row_stage(nrow(x),nrow(at),
      function(i) get.rows(x,at[i,,drop=FALSE],h,g)$H,cache)
  }
  mean.fit <- function(x,y,h) {
    x <- as.data.frame(x)
    i <- which(!duplicated(x[[1L]]))
    a <- stage(x,x[i,,drop=FALSE],h,0L,list(remaining=0L))
    drop(a(y))[match(x[[1L]],x[[1L]][i])]
  }
  list(cv=new.env(parent=emptyenv()),layout=layout,panel=panel,get=get.rows,rows=rows,stage=stage,mean=mean.fit)
}

# The ordinary regression fit can treat a broad Gaussian as constant.
# IV response weights historically use the literal Gaussian, whose small
# variation can be amplified by the inverse. Retain those weights inside
# a bounded panel, including the local rank decision and the case scores.
.np_iv_rank_panel <- function(x, at, h, p, bw, g, details=FALSE) {
  n <- nrow(x)
  cap <- .np_plot_lsq_gradient_projection(bw,x,numeric(n),at,
    gradient.order=if (g) as.integer(g) else 1L, capture.gradient=TRUE,
    capture.mean.only=!g,training=FALSE)
  X <- cap$fit.projection[[1L]]
  index <- seq_len(nrow(at))
  if (isTRUE(cap$fit.projection[[3L]])) {
    E <- W.lp(xdat=x,exdat=at,degree=p,gradient.vec=if (g) as.integer(g))
    z <- .np_iv_rank_gaussian(x[[1L]],at[[1L]],h,X,E)
    if (details) return(list(X=X,K=z$K,ridge=z$ridge))
    return(z$H)
  }
  geo <- .np_plot_lsq_gate_geometry(bw,x,at,max.bytes=.Machine$double.xmax)
  attr(geo,".np.fit.gate") <- cap$gate
  K <- .np_plot_lsq_gate_weights(bw,geo,index,training=FALSE,
                                  max.bytes=.Machine$double.xmax)
  ridge <- cap$ridge
  policy <- attr(cap$fit.projection[[2L]],".np.fit.precision",exact=TRUE)
  refine <- if (is.null(policy)) integer() else which(ridge==0 & policy[,2L]>0)
  if (details) return(list(X=X,K=K,ridge=ridge,refine=refine))
  regular <- if (length(refine)) index[-refine] else index
  if (length(regular)) {
    P <- if (g) .np_plot_projection_slice(cap$gradient.projection,regular,seq_len(ncol(X))) else
      .np_plot_projection_slice(cap$fit.projection[[2L]],regular)
    attr(P,".np.fit.accepted") <- TRUE
    weights <- if (length(refine)) K[,regular,drop=FALSE] else K
    H <- .Call(C_np_plot_projection_apply,X,P,weights)
  }
  if (length(refine)) {
    result <- matrix(0,length(index),n)
    if (length(regular)) result[regular,] <- H
    for (j in refine) {
      cell <- .np_iv_rank_local(x[[1L]],at[[1L]][j],K[,j],p)
      result[j,] <- cell$sw*cell$dual[,g+1L]
    }
    H <- result
  }
  attr(H,"ridge.used") <- ridge
  H
}

# On a certified near-constant Gaussian panel, retain the small
# departures from a constant in the IV equation and the deletion loss.
.np_iv_rank_gaussian <- function(x, at, h, X, E, omit=NULL) {
  K <- stats::dnorm(outer(x,at,"-")/as.numeric(h))/as.numeric(h)
  if (!is.null(omit)) K[cbind(omit,seq_along(omit))] <- 0
  attr(K,".np.precision.eligible") <- TRUE
  attr(K,".np.report.ridge") <- TRUE
  H <- .Call(C_np_reghat_lp_matrix_fast,K,X,E)
  ridge <- attr(H,"ridge.used",exact=TRUE)
  if (length(ridge)!=length(at) || any(!is.finite(ridge)) || any(!is.finite(H)))
    stop("unresolved ranked IV projection",call.=FALSE)
  list(H=H,K=K,ridge=ridge)
}

.np_iv_rank_wide_cv <- function(x,y,h,p,method) {
  X <- W.lp(xdat=x,degree=p)
  n <- nrow(X)
  v <- numeric(n)
  trace <- 0
  deletion <- identical(method,"cv.ls")
  width <- max(1L,min(512L,floor(262144/n)))
  for (i in .np_iv_chunks(seq_len(n),width)) {
    H <- .np_iv_rank_gaussian(x[[1L]],x[[1L]][i],h,X,X[i,,drop=FALSE],
                              if (deletion) i)$H
    v[i] <- H%*%y
    if (!deletion) trace <- trace+sum(H[cbind(seq_along(i),i)])
  }
  mse <- mean((y-v)^2)
  if (deletion) return(mse)
  if (trace+2>=n || !is.finite(mse) || mse<=0) return(sqrt(.Machine$double.xmax))
  log(mse)+(1+trace/n)/(1-(trace+2)/n)
}

# Solve an accepted, unpenalized scalar polynomial on its original
# support. A pivot at the largest remaining weighted product keeps the
# Newton columns bounded. At repeated sites all equal donors must have
# identical weights, even when very few observations support a slope.
.np_iv_rank_local <- function(x, at, w, p, check.only=FALSE,compact=FALSE) {
  fail <- function()
    stop("IV influence requires a resolved, unregularized local polynomial projection",
         call.=FALSE)
  if (length(unique(x[w>0])) <= p) fail()
  x <- as.numeric(x)
  B <- matrix(0, length(w), p+1L)
  E <- matrix(0, 3L, p+1L)
  sw <- sqrt(w)
  b <- sw
  if (compact) shift <- scales <- numeric(p+1L)
  e <- c(1,0,0)
  for (j in seq_len(p+1L)) {
    pivot <- which.max(abs(b))
    scale <- abs(b[pivot])
    if (!is.finite(scale) || scale <= .Machine$double.xmin) fail()
    if (compact) {
      shift[j] <- x[pivot]
      scales[j] <- scale
    }
    b <- b/scale
    e <- e/scale
    B[,j] <- b
    E[,j] <- e
    if (j <= p) {
      b <- b*(x-x[pivot])
      e <- e*(at-x[pivot])+c(0,e[1L],2*e[2L])
    }
  }
  R <- qr.R(qr(B, LAPACK=TRUE))
  if (!isTRUE(rcond(R) > .Machine$double.eps*max(dim(B)))) fail()
  if (check.only) return(TRUE)
  G <- crossprod(B)
  if (!isTRUE(rcond(G) > .Machine$double.eps*max(dim(B)))) fail()
  inv <- chol2inv(chol(G))
  if (compact) return(list(shift=shift,scale=scales,inv=inv,coeff=inv%*%t(E)))
  dual <- B %*% (inv %*% t(E))
  if (any(!is.finite(dual))) fail()
  list(sw=sw, B=B, inv=inv, dual=dual)
}

# A deletion at one of several equal predictors has the same design as
# deletion at any other occurrence. The coefficients below multiply the
# response totals at each site, with the deleted response subtracted once.
.np_iv_rank_groups <- function(x,y,p,method) {
  if (!identical(method,"cv.ls")) return(NULL)
  value <- x[[1L]]
  index <- which(!duplicated(value))
  m <- length(index)
  if (m<=p || m>128L || 4L*m>length(value)) return(NULL)
  site <- value[index]
  group <- match(value,site)
  count <- tabulate(group,m)
  list(index=index,site=site,group=group,count=count,
       sum=drop(rowsum(y,group,reorder=FALSE)),X=W.lp(xdat=x,degree=p))
}

.np_iv_rank_deletions <- function(x,bw,h,p,a) {
  n <- nrow(x)
  m <- length(a$index)
  out <- matrix(0,m,m)
  width <- max(1L,min(m,floor(262144/n)))
  for (i in .np_iv_chunks(seq_len(m),width)) {
    at <- x[a$index[i],,drop=FALSE]
    geo <- .np_plot_lsq_gate_geometry(bw,x,at,max.bytes=.Machine$double.xmax)
    K <- .np_plot_lsq_gate_weights(bw,geo,max.bytes=.Machine$double.xmax)
    if (diff(range(a$site)) < h)
      K <- stats::dnorm(outer(x[[1L]],at[[1L]],"-")/h)/h
    weights <- K[a$index,,drop=FALSE]
    K[cbind(a$index[i],seq_along(i))] <- 0
    if (any(!is.finite(K)) || any(colSums(K)<=.Machine$double.xmin))
      return(NULL)
    attr(K,".np.report.ridge") <- TRUE
    H <- .Call(C_np_reghat_lp_matrix_fast,K,a$X,a$X[a$index[i],,drop=FALSE])
    r <- attr(H,"ridge.used",exact=TRUE)
    if (length(r)!=length(i) || any(!is.finite(r)))
      stop("unresolved ranked IV deletion",call.=FALSE)
    for (l in seq_along(i)) {
      j <- i[l]
      count <- a$count
      count[j] <- count[j]-1L
      keep <- count>0L
      if (r[l]>0) {
        source <- a$index
        source[j] <- source[j]+1L
        out[j,keep] <- H[l,source[keep]]
      } else {
        # Scaling by the number of copies is exact for the unpenalized
        # polynomial. Keep the original basis for the penalized rows.
        b <- .np_iv_rank_local(a$site,a$site[j],weights[,l]*count,p)
        out[j,keep] <- (b$sw*b$dual[,1L])[keep]/count[keep]
      }
    }
  }
  if (any(!is.finite(out))) stop("unresolved ranked IV deletion",call.=FALSE)
  out
}

.np_iv_rank_group_loss <- function(x,y,h,p,bw,a,cache) {
  # A loss is specific to its response. Only the linear map is shareable.
  memo <- NULL
  if (!is.null(cache) && npObjectiveCacheEnabled()) {
    key <- list(x[[1L]],p)
    for (entry in cache$designs)
      if (identical(entry$key,key)) memo <- entry
    if (is.null(memo)) {
      memo <- new.env(parent=emptyenv())
      memo$key <- key
      memo$maps <- new.env(hash=TRUE,parent=emptyenv())
      memo$left <- min(128L,floor(262144/length(a$site)^2))
      cache$designs <- c(list(memo),utils::head(cache$designs,1L))
    }
    token <- .np_objective_exact_cache_key(h)
  }
  H <- if (!is.null(memo)) memo$maps[[token]]
  if (is.null(H)) {
    H <- .npRmpi_with_local_regression(.np_iv_rank_deletions(x,bw,h,p,a))
    if (is.null(H)) return(NULL)
    if (!is.null(memo) && memo$left>0L) {
      memo$maps[[token]] <- H
      memo$left <- memo$left-1L
    }
  }
  v <- drop(H%*%a$sum)[a$group]-diag(H)[a$group]*y
  mean((y-v)^2)
}
