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
  if (k>=nrow(at)) return(NULL)
  # Keep the certified low-rank representation where previously available.
  # A larger partition still serves exact row actions in bounded tiles.
  if (k>min(192L,n%/%2L)) return(.np_iv_site_rows(n,groups,rows))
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
  H$bind <- function(v) {
    value <- drop(.np_iv_ad_action(H,v))
    function(cases,columns=NULL) H$panel(cases,value,columns)
  }
  H$panel <- function(cases,frozen=NULL,columns=NULL) {
    if (any(f==.Machine$double.eps)) stop("IV density is on its numerical floor")
    J <- if (is.null(columns)) .np_iv_ad_columns(H,cases) else columns
    w <- stats::dnorm(outer(at,z[cases],"-")/h)/(h*den)
    w[f<.Machine$double.eps,] <- 1/n
    if (!same) {
      D <- .np_iv_ad_rows(n,m,function(i)(kernel(i,list())-Fz[i])/den[i])
      extra <- .np_iv_ad_columns(D,cases)
    }
    function(v,value=if (is.null(frozen)) drop(.np_iv_ad_action(H,v)) else frozen) {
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
  # Both targets use the same selected ridge and Taylor operators. Build
  # the score closure around the requested target without projecting twice.
  target <- function(g) {
    force(g)
    H <- if (g) G else L
    if (!g && identical(x,at)) {
      H$terms <- p+1L
      H$bank <- function(V) {
        ops <- list(L)
        if (p) ops <- c(ops,list(G))
        if (p>=2L) ops <- c(ops,higher)
        .np_iv_ad_taylor_bank(V,x,ops,positive)
      }
      if (p<=1L) H$contract <- function(left,inputs) {
        if (!is.null(positive())) return(NULL)
        .np_iv_ad_contract(L,if (p) G else NULL,x,left,inputs)
      }
    }
    # The same target and RHS are revisited once per donor block. Only
    # freeze the polynomial products, never the case or ridge response.
    H$bind <- function(v) {
      level <- drop(.np_iv_ad_action(L,v))
      slope <- if (p || g) drop(.np_iv_ad_action(G,v))
      jets <- if (p>=2L) lapply(higher,function(h) drop(.np_iv_ad_action(h,v)))
      function(cases,columns=NULL) H$panel(cases,level,slope,columns,jets)
    }
    H$panel <- function(cases,level=NULL,gradient=NULL,columns=NULL,jets=NULL) {
      if (!is.null(columns) && g)
        stop("Streamed level columns cannot replace IV gradient rows",call.=FALSE)
      if (!g || !p || is.null(level))
        a <- if (is.null(columns)) .np_iv_ad_columns(L,cases) else columns
      if (g) b <- .np_iv_ad_columns(G,cases)
      if (p) diff <- outer(at,x[cases],function(u,v) v-u)
      ridge <- positive()
      function(v) {
        residual <- rep(v[cases],each=m)-
          (if (is.null(level)) drop(.np_iv_ad_action(L,v)) else level)
        if (p || g) slope <- if (is.null(gradient)) drop(.np_iv_ad_action(G,v)) else gradient
        if (p) residual <- residual-diff*slope
        if (p>=2L) {
          term <- diff
          for (k in 2:p) {
            term <- term*diff/k
            product <- if (is.null(jets)) drop(.np_iv_ad_action(higher[[k-1L]],v)) else jets[[k-1L]]
            residual <- residual-term*product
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
  result <- target(g)
  if (!g && p && identical(x,at)) result$first <- function() target(1L)
  result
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

# The native direct affine projection uses raw coordinates for the ridge.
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
  # Two structural stages, each with one current target in addition to
  # its training geometry. Never share a cached decision across fits.
  geometry <- new.env(parent=emptyenv())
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
    if (p && !direct && !ranked && !missing(role) && identical(role,"z")) {
      key <- if (identical(h,s$path$bw.E.y.z)) "pilot" else "reverse"
      key <- paste0(key,if (identical(x,at)) ".training" else ".evaluated")
      if (g && !is.null(geometry[[key]])) {
        old <- geometry[[key]]
        if (identical(old$at,at) && identical(old$h,h)) cache <- old$cache
      } else if (!g) {
        cache$derivatives <- TRUE
        geometry[[key]] <- list(at=at,h=h,cache=cache)
      }
    }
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
           (p<=1L || (p>1L && isTRUE(h$bernstein.basis))) &&
           identical(h$type,"fixed") && identical(h$ckertype,"gaussian") &&
           isTRUE(h$ckerorder==2L) && identical(h$ckerbound,"none"))
      # A frozen affine level already owns the training inverse.
      # Defer the slope until requested. Selection and SE need full scores.
      if (action && !direct && !ranked && !missing(role) && identical(role,"z") &&
          is.null(s$controls[["starting.values"]]) && identical(x,at)) {
        L <- .np_iv_ad_scalar(x[[1L]],at[[1L]],p,g,make,positive,TRUE)
        L$first <- function() .np_iv_ad_scalar(x[[1L]],at[[1L]],p,1L,make,positive,TRUE)
        return(L)
      }
      return(.np_iv_ad_scalar(x[[1L]],at[[1L]],p,g,make,positive,action))
    }
    H <- if (!nc && !g) .np_iv_ad_profiles(n,at,make(g))
    # The small-stage owner already caches both the complete response
    # map and all score blocks. Only replace streamed row construction.
    sites <- if (nc && !direct && !ranked && n*as.double(m)>32768)
      .np_iv_site_map(at,n)
    if (!direct && p) {
      if (ranked) {
        key <- paste0("rank.",if (missing(role)) "design" else role,if (identical(h,s$path$bw.E.y.z)) ".initial" else ".residual")
        saved <- geometry[[key]]
        if (is.null(saved) || !identical(saved$x,x) || !identical(saved$at,at) || !identical(saved$h,h))
          saved <- list(x=x,at=at,h=h,data=new.env(parent=emptyenv()))
        geometry[[key]] <- saved
        map <- .np_iv_rank_map(x,at,h,p,g,owner,saved$data)
      } else {
        cache$polynomial <- TRUE
        cache$designs <- geometry
        cache$role <- if (missing(role)) "design" else paste0("design.",role)
        key <- if (identical(x,at)) "training.inverse" else "external.inverse"
        if (g && is.null(cache[[key]])) make(0L)
        make(g)
        map <- cache$map
      }
      if (!is.null(map)) {
        H <- if (!is.null(sites)) .np_iv_site_rows(n,sites,map$rows) else
          .np_iv_ad_rows(n,m,map$rows)
        if (actions.only) return(H)
        return(.np_iv_glp_scores(H,map,sites,g,identical(x,at)))
      }
    }
    if (!is.null(sites)) H <- .np_iv_site_rows(n,sites,make(g))
    if (is.null(H)) H <- .np_iv_ad_rows(n,m,make(g))
    if (!p) {
      if (!g && !is.null(sites) && is.null(H$tiles))
        H$geometry <- function() list(level=H$rows(sites$first))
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
    if (!is.null(H$tiles)) {
      H$panel <- function(cases) {
        force(cases)
        function(v) {
          a <- matrix(0,length(sites$first),length(cases))
          for (i in H$tiles) {
            b <- build(sites$first[i])
            a[i,] <- b$score(v,g,cases)
          }
          a[sites$index,,drop=FALSE]
        }
      }
      return(H)
    }
    if (!is.null(sites)) {
      geometry <- function() {
        if (is.null(saved)) saved <<- build(sites$first)
        saved
      }
      if (!g) H$geometry <- geometry
      H$panel <- function(cases) {
        force(cases)
        function(v) geometry()$score(v,g,cases)[sites$index,,drop=FALSE]
      }
      return(H)
    }
    if (ranked && !g && identical(x,at)) {
      H$terms <- p+1L
      H$bank <- function(V) {
        if (is.null(saved) && n*as.double(m)<=32768) saved <<- lapply(groups,build)
        .np_iv_ad_rank_bank(V,groups,function(k)
          if (is.null(saved)) build(groups[[k]]) else saved[[k]])
      }
    }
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
.np_iv_ad_action <- function(H, v, transpose=FALSE) {
  if (!transpose && !is.null(H$sites) && (is.null(H$L) || H$error>1e-14*H$size)) {
    b <- .np_iv_rhs(as.matrix(v),H$n)
    if (is.null(H$tiles)) y <- H$rows(H$sites$first)%*%b else {
      y <- matrix(0,length(H$sites$first),ncol(b))
      for (i in H$tiles) y[i,] <- H$rows(H$sites$first[i])%*%b
    }
    return(y[H$sites$index,,drop=FALSE])
  }
  .np_iv_mf_apply(H, as.matrix(v), transpose)
}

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

# Exact rows of A J for the training integral. With distinct coordinates
# each group is a singleton. Apply the same reverse cumulative sums to a
# bounded block, omitting repeated grouping, sorting and centering calls.
# Ties retain the established first-ordinate and consistency conventions.
.np_iv_ad_integrated_rows <- function(A,J,z) {
  if (length(z)<3L || anyDuplicated(z))
    return(function(i) t(J(t(A$rows(i)),TRUE)))
  g <- .np_quadrature_prepare(z)
  tail <- rev(g$order[-1L])
  backward <- rev(seq_along(tail))
  function(i) {
    rhs <- t(A$rows(i))
    v <- rhs - .np_iv_repeat_mean(rhs)
    totals <- vapply(seq_len(ncol(v)),function(j) cumsum(v[tail,j]),
                     numeric(length(tail)))
    edge <- totals[backward,,drop=FALSE]*g$dx/2
    out <- rbind(edge,0)+rbind(0,edge)
    t(out[g$inverse,,drop=FALSE])
  }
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
  AJ <- if (d) .np_iv_ad_project(list(n=n,m=n,rows=.np_iv_ad_integrated_rows(A,J,z[[1L]]))) else A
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
# Each direction has its own Arnoldi process. Only the expensive exact
# row construction is shared. Keep products one column wide so switching
# BLAS from GEMV to GEMM cannot move a stopping decision.
.np_iv_ad_krylov <- function(sys,b,target,transpose) {
  n <- nrow(b)
  width <- min(n,40L)
  a <- sys$alpha
  blocks <- .np_iv_chunks(seq_len(n),.np_iv_mf_width(n))
  action <- function(H,B) {
    Y <- matrix(0,n,ncol(B))
    for (i in blocks) {
      M <- H$rows(i)
      if (transpose) {
        for (j in seq_len(ncol(B)))
          Y[,j] <- Y[,j]+crossprod(M,B[i,j,drop=FALSE])
      } else {
        for (j in seq_len(ncol(B))) Y[i,j] <- M%*%B[,j,drop=FALSE]
      }
    }
    Y
  }
  exact <- if (transpose)
    function(x) a*x+action(sys$right,action(sys$left,x)) else
    function(x) a*x+action(sys$left,action(sys$right,x))
  x <- matrix(0,n,ncol(b))
  ids <- seq_len(ncol(b))
  for (cycle in seq_len(8L)) {
    R <- b[,ids,drop=FALSE]-exact(x[,ids,drop=FALSE])
    beta <- vapply(seq_along(ids),function(h) sqrt(sum(R[,h]*R[,h])),0)
    if (anyNA(beta)) stop("missing value where TRUE/FALSE needed")
    keep <- which(beta>target[ids])
    if (!length(keep)) return(x)
    ids <- ids[keep]
    beta <- beta[keep]
    V <- vector("list",length(ids))
    H <- vector("list",length(ids))
    active <- seq_along(ids)
    for (k in active) {
      V[[k]] <- matrix(0,n,width+1L)
      V[[k]][,1L] <- R[,keep[k]]/beta[k]
      H[[k]] <- matrix(0,width+1L,width)
    }
    for (j in seq_len(width)) {
      idx <- seq_len(j)
      rows <- seq_len(j+1L)
      work <- exact(vapply(active,function(k)V[[k]][,j],numeric(n)))
      more <- logical(length(active))
      for (h in seq_along(active)) {
        k <- active[h]
        i <- ids[k]
        space <- V[[k]][,idx,drop=FALSE]
        v <- work[,h]
        coeff <- drop(crossprod(space,v))
        v <- v-drop(space%*%coeff)
        extra <- drop(crossprod(space,v))
        v <- v-drop(space%*%extra)
        H[[k]][idx,j] <- coeff+extra
        H[[k]][j+1L,j] <- sqrt(sum(v*v))
        small <- qr(H[[k]][rows,idx,drop=FALSE],tol=64*.Machine$double.eps)
        if (small$rank<j) next
        rhs <- c(beta[k],numeric(j))
        coef <- qr.coef(small,rhs)
        if (j==width || H[[k]][j+1L,j]<.Machine$double.eps ||
            sqrt(sum(qr.resid(small,rhs)^2))<=target[i]) {
          x[,i] <- x[,i]+drop(space%*%coef)
        } else {
          V[[k]][,j+1L] <- v/H[[k]][j+1L,j]
          more[h] <- TRUE
        }
      }
      active <- active[more]
      if (!length(active)) break
    }
  }
  residual <- b[,ids,drop=FALSE]-exact(x[,ids,drop=FALSE])
  for (k in seq_along(ids)) {
    r <- sqrt(sum(residual[,k]^2))
    i <- ids[k]
    if (!is.finite(r) || r>target[i])
      stop(sprintf(paste0("matrix-free Tikhonov did not converge at alpha=%.17g ",
                          "(relative residual %.3g after %d cycles)"),
                   a,r/sqrt(sum(b[,i]^2)),8L),call.=FALSE)
  }
  x
}

.np_iv_ad_filter <- function(o,tk,param,step) {
  force(param)
  force(step)
  if (tk) {
    sys <- .np_iv_mf_system(o$AJ,o$C,param,product=o$joint)
    if (o$d) sys$stream.columns <- TRUE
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
.np_iv_ad_panel <- function(o,path,cases,output=NULL,terminal=FALSE) {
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
  if (is.null(output) && !is.null(path$fast)) return(path$fast(da,dc,dm,cases))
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
    # An external-only output consumes du, not the training differential.
    # The caller supplies the single selected state and its original RHS.
    if (terminal) return(du)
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
  if (length(donors) && !is.null(o$P$bind) && is.null(o$fixed))
    o$P$panel <- o$P$bind(drop(path$inputs$parent))
  if (!is.null(path$plan)) path$fast <- .np_iv_ad_plan(path$plan,o,path,donors)
  if (length(donors) && is.null(path$fast) && !is.null(o$C$sites))
    path$fast <- .np_iv_site_plan(o,path)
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
  scale <- if (!is.null(s[["conditional"]])) s$conditional$support$scale else
    if (!is.null(s[["finite"]])) s$finite$scale else if (d)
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

# The same fixed-input derivative is needed on every donor panel.
# Retain coefficients, never a full donor-by-site table. The scalar
# owner computes Taylor coefficients from its own derivative rows.
.np_iv_ad_taylor_bank <- function(V, x, operators, positive) {
  n <- NROW(V)
  order <- length(operators)-1L
  B <- lapply(operators,function(h)
    vapply(seq_len(ncol(V)),function(j) drop(.np_iv_ad_action(h,V[,j])),numeric(n)))
  ridge <- positive()
  function(cases) {
    a <- .np_iv_ad_columns(operators[[1L]],cases)
    terms <- list()
    if (order) {
      dx <- outer(x,x[cases],function(u,v) v-u)
      if (!is.double(dx)) storage.mode(dx) <- "double"
      terms[[1L]] <- dx
      if (order>1L)
        for (j in 2:order) terms[[j]] <- terms[[j-1L]]*dx/j
    }
    function(i) {
      ans <- .Call(C_np_iv_taylor_scores, a, V, as.integer(cases),
                   as.integer(i), B, terms)
      if (!is.null(ridge)) ans[ridge$i,] <- ridge$score(V[,i],0L,cases)
      ans
    }
  }
}

.np_iv_ad_coefficients <- function(V,b) {
  X <- b$X
  m <- ncol(b$K)
  l <- ncol(X)
  N <- ncol(V)
  mu <- matrix(0,m,N)
  if (!all(b$prepared)) {
    out <- .Call(C_np_iv_case_qr,X,b$K,V,b$prepared)
    .np_iv_hat_pulse()
  } else out <- matrix(0,l*m,N)
  for (j in b$refine) {
    cell <- b$local(j)
    rows <- (j-1L)*l+seq_len(l)
    for (i in seq_len(N)) {
      response <- cell$sw*V[,i]
      out[rows,i] <- cell$inv %*% crossprod(cell$B,response)
    }
    if (j%%16L==0L) .np_iv_hat_pulse()
  }
  for (j in which(b$r>0)) {
    a <- b$stage[[j]]
    w <- b$K[,j]
    rows <- (j-1L)*l+seq_len(l)
    for (i in seq_len(N)) {
      rhs <- crossprod(X,w*V[,i])
      mu[j,i] <- rhs[1L]/a$mass
      rhs[1L] <- rhs[1L]+b$r[j]*mu[j,i]
      out[rows,i] <- a$inv%*%rhs
    }
    if (j%%16L==0L) .np_iv_hat_pulse()
  }
  list(B=out,mu=mu)
}

# No retained local factorizations across target blocks. Expand only
# donor columns in the current panel, restoring ties in the caller.
.np_iv_ad_rank_bank <- function(V,groups,build) {
  n <- nrow(V)
  N <- ncol(V)
  for (k in seq_along(groups)) {
    i <- groups[[k]]
    b <- build(k)$parts()
    if (k==1L) {
      X <- b$X
      l <- ncol(X)
      if (as.double(n)*(l+1L)*max(N,32L)>2097152) return(NULL)
      B <- matrix(0,n*l,N)
      mu <- matrix(0,n,N)
      refine <- ridge <- logical(n)
    }
    z <- .np_iv_ad_coefficients(V,b)
    slots <- function(i) as.vector(outer(seq_len(l),(i-1L)*l,"+"))
    B[slots(i),] <- z$B[slots(b$group),,drop=FALSE]
    mu[i,] <- z$mu[b$group,,drop=FALSE]
    refine[i] <- b$group%in%b$refine
    ridge[i] <- b$r[b$group]>0
  }
  rm(b,z)
  ref <- which(refine)
  pen <- which(ridge)
  function(cases) {
    m <- length(cases)
    U <- X[cases,,drop=FALSE]
    H <- matrix(0,n,m)
    if (length(ref)) {
      sw <- dual <- matrix(0,length(ref),m)
      # A fixed donor block and all step coefficients for that pivot.
      # Cap the slab independently of n and of the iteration count.
      batched <- N>1L && as.double(length(ref))*m*N<=1048576
      if (batched) fitted <- array(0,c(length(ref),m,N)) else {
        basis <- matrix(0,length(ref)*l,m)
        span <- matrix(seq_len(length(ref)*l),l)
      }
    }
    if (length(pen)) {
      w <- dl <- matrix(0,length(pen),m)
      dual.pen <- matrix(0,l,length(pen))
      mass <- shift <- numeric(length(pen))
    }
    for (k in seq_along(groups)) {
      i <- groups[[k]]
      stage <- build(k)
      H[i,] <- stage$rows(0L)[,cases,drop=FALSE]
      if (!any(refine[i]|ridge[i])) next
      b <- stage$parts()
      for (j in b$refine) {
        cell <- b$local(j)
        for (r in match(i[b$group==j],ref)) {
          sw[r,] <- cell$sw[cases]
          dual[r,] <- cell$dual[cases,1L]
          rows <- cell$B[cases,,drop=FALSE]
          if (batched)
            fitted[r,,] <- rows%*%B[slots(ref[r]),,drop=FALSE]
          else basis[span[,r],] <- t(rows)
        }
      }
      if (any(b$r>0)) {
        E <- b$eval()
        for (j in which(b$r>0)) {
          a <- b$stage[[j]]
          v <- drop(a$inv%*%E[j,])
          for (r in match(i[b$group==j],pen)) {
            dual.pen[,r] <- v
            w[r,] <- b$K[cases,j]
            H[pen[r],] <- w[r,]*drop(U%*%v)
            dl[r,] <- a$fraction*w[r,]*U[,a$column]^2
            mass[r] <- a$mass
            shift[r] <- b$r[j]*v[1L]
          }
        }
      }
    }
    if (exists("b",inherits=FALSE)) rm(b)
    rm(stage)
    function(j) {
      coef <- matrix(B[,j],nrow=l)
      out <- H*(rep(V[cases,j],each=n)-t(coef)%*%t(U))
      if (length(ref) && batched) {
        out[ref,] <- dual*(sw*rep(V[cases,j],each=length(ref))-fitted[,,j])
      } else for (r in seq_along(ref)) {
        fitted.r <- drop(crossprod(basis[span[,r],,drop=FALSE],coef[,ref[r]]))
        out[ref[r],] <- dual[r,]*(sw[r,]*V[cases,j]-fitted.r)
      }
      if (length(pen)) {
        avg <- mu[pen,j]
        dmu <- w*(rep(V[cases,j],each=length(pen))-avg)/mass
        term <- vapply(seq_along(pen),function(r)
            sum(dual.pen[,r]*coef[,pen[r]]),0)
        out[pen,] <- out[pen,,drop=FALSE]+shift*dmu+dl*(dual.pen[1L,]*avg-term)
      }
      out
    }
  }
}

# Assemble a left-projected stage derivative from any exact score bank.
# The scalar LC and LL contraction is an algebraic shortcut for this map.
.np_iv_ad_left <- function(H,T,V) {
  if (!is.null(H$contract)) {
    compact <- H$contract(T,V)
    if (!is.null(compact)) return(compact)
  }
  if (is.null(H$bank)) return(NULL)
  if (!is.null(H$project.scores)) {
    prepared <- H$project.scores(H,T,V)
    if (!is.null(prepared)) return(prepared)
  }
  bank <- H$bank(V)
  if (is.null(bank)) return(NULL)
  function(cases) {
    score <- bank(cases)
    m <- ncol(T)*length(cases)
    matrix(vapply(seq_len(ncol(V)),function(j)
      as.vector(crossprod(T,score(j))),numeric(m)),nrow=m)
  }
}

# Propagate the derivative in the coordinates read by the next LF step.
# J is the identity for levels and the recorded integral for direct fits.
.np_iv_ad_coords <- function(o,path,incumbent=FALSE) {
  A <- o$A
  C <- o$C
  if (path$tk || !is.null(o$joint) || is.null(A$L) || is.null(C$L) ||
      !isTRUE(A$error<=1e-14*A$size && C$error<=1e-14*C$size)) return(NULL)
  ra <- ncol(A$L)
  rc <- ncol(C$L)
  last <- as.double(max(path$param))
  if (!ra || !rc || 2*(ra+rc+1)>=last ||
      32*max(ra,rc)*(last+ra+rc)>2097152 ||
      2*as.double(o$n)*(ra+rc+as.integer(!incumbent))>4194304 ||
      2*as.double(ra)*rc*(ra+rc+1)>2097152) return(NULL)
  step <- path$step
  Tca <- crossprod(C$Q,A$L)
  Jc <- o$J(C$L)
  Tac <- crossprod(A$Q,Jc)
  K <- Tca%*%Tac
  v <- drop(path$inputs$y-o$J(path$inputs$m))
  if (o$d) v <- v-mean(path$inputs$y)
  start <- crossprod(A$Q,v)
  alpha <- matrix(0,ra,last)
  beta <- matrix(0,rc,last)
  a <- start*0
  for (i in seq_len(last)) {
    b <- Tca%*%a
    alpha[,i] <- a
    beta[,i] <- b
    a <- a+step*(start-Tac%*%b)
  }
  V <- cbind(v,Jc)
  if (incumbent && (is.null(A$contract) || is.null(C$contract))) return(NULL)
  L <- if (incumbent) A$contract(C$Q,V) else .np_iv_ad_left(A,C$Q,V)
  if (is.null(L)) return(NULL)
  if (o$d) {
    # J is centered in the empirical measure. Include the change in
    # its centering and in the level anchor at every step.
    anchor <- drop(Tca%*%colSums(A$Q))/o$n
    JT <- o$J(A$Q,TRUE)
    R <- function(cases,dc) {
      m <- ra*length(cases)
      matrix(vapply(seq_len(ra),function(j)
        as.vector(crossprod(JT,dc(A$L[,j]))),numeric(m)),nrow=m)
    }
  } else {
    R <- if (incumbent) C$contract(A$Q,A$L) else .np_iv_ad_left(C,A$Q,A$L)
    if (is.null(R)) return(NULL)
  }
  terminal <- if (isTRUE(C$polynomial))
    C$bank(do.call(cbind,lapply(path$states,function(z) drop(z$u))))
  function(da,dc,dm,cases) {
    last <- if (!is.null(terminal)) terminal(cases)
    columns <- ncol(dm)
    dz <- L(cases)
    if (o$d)
      dz <- dz-rep(anchor,columns)*V[rep(cases,each=rc),,drop=FALSE]
    initial <- matrix(dz[,1L],rc,columns)-Tca%*%crossprod(A$Q,o$J(dm))
    left <- dz[,-1L,drop=FALSE]
    right <- if (o$d) R(cases,dc) else R(cases)
    dim(right) <- c(ra,columns*ra)
    right <- Tca%*%right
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
      fit <- path$states[[j]]
      d <- if (o$d) dc(drop(fit$u),drop(fit$q-path$inputs$m)) else
        if (!is.null(last)) last(j) else dc(drop(fit$u))
      out[[j]] <- dm+d+C$L%*%state
    }
    out
  }
}

# Unprojected propagation. Build the exact sequence of primal stage
# inputs once on this rank. TK still solves and checks every donor RHS.
.np_iv_ad_sequence <- function(o,path,terminal=FALSE) {
  n <- o$n
  inp <- path$inputs
  tk <- path$tk
  N <- if (tk) length(path$param) else max(path$param)
  width <- o$A$terms+if (o$d) 0L else o$C$terms
  if (as.double(n)*N*(width+3)>4194304) return(NULL)
  y <- drop(inp$y)
  anchor <- if (o$d) mean(y) else 0
  x <- v <- matrix(0,n,N)
  if (o$d && !tk) reverse <- matrix(0,n,N)
  u <- inp$m*0
  joint <- !is.null(o$joint)
  act <- .np_iv_ad_action
  if (!tk && joint) {
    innovation <- act(o$C,inp$r)
    cq <- u
  }
  for (i in seq_len(N)) {
    if (tk) {
      fit <- path$states[[i]]
      u <- fit$u
      q <- fit$q
    } else {
      if (!joint) cq <- act(o$C,u)
      q <- inp$m+cq
      if (o$d) reverse[,i] <- cq
    }
    x[,i] <- u
    v[,i] <- y-(drop(o$J(q))+anchor)
    if (!tk) {
      if (joint)
        cq <- cq+path$step*(innovation-o$joint$CL%*%crossprod(o$AJ$Q,cq))
      u <- u+path$step*(inp$r-.np_iv_ad_product(o,u))
      if (joint && i%in%path$param &&
          !isTRUE(max(abs(inp$m+cq-path$states[[match(i,path$param)]]$q))<=
                   1e-8*(1+max(abs(path$states[[match(i,path$param)]]$q)))))
        stop("Projected LF updates disagree with the selected path")
      if (i%%16L==0L) .np_iv_hat_pulse()
    }
  }
  A <- o$A$bank(v)
  if (is.null(A)) return(NULL)
  anchored <- if (o$d) attr(o$J, "anchored", exact=TRUE)
  if (!o$d) {
    C <- o$C$bank(x)
    if (is.null(C)) return(NULL)
  }
  function(da,dc,dm,cases) {
    a <- A(cases)
    if (!o$d) cscore <- C(cases)
    du <- matrix(0,n,length(cases))
    out <- vector("list",length(path$param))
    j <- 1L
    for (i in seq_len(N)) {
      d <- if (!o$d) cscore(i) else if (tk)
        dc(x[,i],drop(path$states[[i]]$q-inp$m)) else dc(x[,i],reverse[,i])
      d0 <- dm+d
      if (!is.null(anchored) && is.double(d0) && is.null(dimnames(d0)) &&
          ncol(d0) <= 512L) {
        level <- anchored(d0,v[cases,i]/n)
      } else {
        level <- o$J(d0)
        if (o$d) level <- sweep(level,2L,v[cases,i]/n,"+")
      }
      rhs <- a(i)-act(o$A,level)
      if (tk) du <- path$states[[i]]$filter(rhs) else {
        du <- du+path$step*(rhs-.np_iv_ad_product(o,du))
        if (i%%16L==0L) .np_iv_hat_pulse()
        if (i!=path$param[j]) next
        if (isTRUE(terminal)) return(du)
        fit <- path$states[[j]]
        d0 <- dm+if (o$d) dc(drop(fit$u),drop(fit$q-inp$m)) else dc(drop(fit$u))
      }
      out[[j]] <- d0+act(o$C,du)
      if (identical(terminal,"both")) return(list(value=out[[j]],du=du))
      j <- j+1L
    }
    out
  }
}

# Training integration of a panel of score derivatives. Preserve
# trapezoid order and cumsum's accumulator, including the final centering.
.np_iv_ad_steps <- function(z,original) {
  force(original)
  g <- .np_quadrature_prepare(z)
  knots <- g$order[g$keep]
  m <- length(knots)
  if (m<3L) return(original)
  lower <- knots[-m]
  upper <- knots[-1L]
  scatter <- g$map[g$inverse]
  if (m<g$n) first <- match(z,z)
  # Use the full ordered sample for centering. Consecutive copies of
  # a knot have zero integration width and the same first ordinate.
  dx <- numeric(g$n-1L)
  dx[g$keep[-1L]] <- g$dx
  if (m<g$n) {
    repeated <- which(first!=seq_len(g$n))
    originals <- first[repeated]
  }
  integral <- function(rhs, shift) {
    if (m<g$n) {
      ref <- rhs[originals,,drop=FALSE]
      if (any(abs(rhs[repeated,,drop=FALSE]-ref)>1e-8*(1+abs(ref))))
        stop("The fitted IV slope is inconsistent at repeated structural coordinates")
      # A zero-width edge must not add overflowing duplicate ordinates.
      if (any(abs(ref)>.Machine$double.xmax/2))
        return(sweep(original(rhs),2L,shift,"+"))
      rhs[repeated,] <- ref
    }
    .Call(C_np_iv_integrate,rhs,g$order,dx,shift)
  }
  step <- function(rhs,transpose=FALSE) {
    if (transpose || ncol(rhs)==1L || !is.numeric(rhs) || nrow(rhs)!=g$n)
      return(original(rhs,transpose))
    if (is.double(rhs) && is.null(dimnames(rhs)) && ncol(rhs)<=512L)
      return(integral(rhs,numeric(ncol(rhs))))
    # The original integral verifies repeated ordinates, then reads
    # the first occurrence. Center after restoring all multiplicities.
    if (m<g$n) {
      canonical <- rhs[first,,drop=FALSE]
      if (any(abs(rhs-canonical)>1e-8*(1+abs(canonical))))
        stop("The fitted IV slope is inconsistent at repeated structural coordinates")
    }
    edge <- g$dx*(rhs[lower,,drop=FALSE]+rhs[upper,,drop=FALSE])/2
    totals <- vapply(seq_len(ncol(edge)),function(j)cumsum(edge[,j]),
                     numeric(length(lower)))
    v <- rbind(0,totals)[scatter,,drop=FALSE]
    v-.np_iv_repeat_mean(v)
  }
  attr(step, "anchored") <- integral
  step
}

# Count doubles. The tied display reserves this same maximum.
.np_iv_ad_bank_limit <- function() 300000

# A single LF state. Bank the fixed primal right sides only. For an
# evaluated output the whole instrument differential must be retained
# for that block, not the coordinates sufficient for selection.
.np_iv_ad_single_bank <- function(o,path,donors,terminal=FALSE) {
  if (length(donors)<=32L || path$tk || length(path$param)!=1L ||
      !o$matched || !is.null(o$fixed) || !is.null(o$S) ||
      is.null(o$A$bank) || (!o$d && is.null(o$C$bank)) ||
      !is.null(o$A$sites) || !is.null(o$C$sites))
    return(NULL)
  width <- o$A$terms+if (o$d) 0L else o$C$terms
  if (as.double(o$n)*path$param*(width+3)>.np_iv_ad_bank_limit()) return(NULL)
  if (o$d) o$J <- .np_iv_ad_steps(o$z[[1L]],o$J)
  .np_iv_ad_sequence(o,path,terminal)
}

.np_iv_ad_plan <- function(s,o,path,donors) {
  if (!length(donors) || !o$matched || is.null(o$A$bank) ||
      (!o$d && is.null(o$C$bank)) || !is.null(s[["regression.stages"]]) ||
      !is.null(s[["stage.bounds"]]) ||
      length(setdiff(names(s$dots),c("bernstein.basis","basis")))) return(NULL)
  if (o$d) {
    previous <- o$J
    o$J <- .np_iv_ad_steps(o$z[[1L]],previous)
  }
  if (!o$d && !path$tk && is.null(o$joint) && o$A$terms>1L && o$C$terms>1L) {
    plan <- .np_iv_ad_level_coords(o,path)
    if (!is.null(plan)) return(plan)
  }
  # The public LL alias has already resolved to LP of degree one.
  # Dispatch on certified polynomial actions, independent of its label.
  compact <- !o$d && !is.null(o$A$contract) && !is.null(o$C$contract) &&
    o$A$terms>1L && o$C$terms>1L
  fast <- .np_iv_ad_coords(o,path,incumbent=compact)
  if (!is.null(fast)) return(fast)
  if (compact || length(donors)<=32L) return(NULL)
  .np_iv_ad_sequence(o,path)
}

.np_iv_ad_select <- function(s,o,grid,retain=FALSE) {
  tk <- grid$method=="tikhonov"
  x <- grid$grid
  k <- length(x)
  path <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_ad_path(o,s$response,tk,x,grid$step))
  choice <- 1L
  if (k>1L) {
    path$plan <- s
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
  if (retain) {
    # Only this call's winner, never a penalty filter or a closure over
    # losing paths. The full sequence has already passed the case check.
    selected <- if (!tk) list(inputs=path$inputs,states=path$states[choice],
      tk=FALSE,step=grid$step,param=grid$value)
    return(list(selection=grid,selected=selected))
  }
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
  # Only the two frozen training stages supply this action. The hat
  # interface may change a scalar column name. Preserve condition order.
  if (training && is.null(indices) && !o$d && g==1L && is.null(o$fixed) &&
      !is.null(o$P[["first"]]) && !is.null(o$C[["first"]]) &&
      (identical(at,o$z) || (ncol(at)==1L &&
        identical(stats::setNames(at,names(o$z)),o$z)))) {
    P <- o$P$first()
    C <- o$C$first()
    return(list(integral=FALSE,training=FALSE,C=C,P=P,b=NULL))
  }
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

# Bind only the output actions at a single realized solution. The
# training recurrence has changing inputs and retains its own panels.
.np_iv_ad_bind_output <- function(e,path) {
  if (isTRUE(e$training) || isTRUE(e$integral)) return(e)
  if (!is.null(e$C$bind)) e$C$panel <- e$C$bind(drop(path$states[[1L]]$u))
  if (!is.null(e$P$bind)) e$P$panel <- e$P$bind(drop(path$inputs$parent))
  e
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

# Resolve a single selected LF action once for these donors. The last
# instrument differential suffices at external sites. Training and its
# integral need the full training differential instead.
.np_iv_ad_blocks <- function(o,path,targets,donors) {
  literal <- function(j) .np_iv_ad_panel(o,path,j,targets)
  if (length(donors)<=32L || o$nested || !is.null(o$fixed) || path$tk ||
      length(path$param)!=1L) return(literal)
  # A selected LF state supplies the same training and instrument
  # differentials to every output, including all physical partials.
  training <- vapply(targets,function(e)
    isTRUE(e$training) || isTRUE(e$integral),logical(1))
  both <- any(training) && !all(training)
  terminal <- if (both) "both" else !any(training)
  if (!o$d && o$matched && is.null(o$joint) && !is.null(o$A$bank) &&
      !is.null(o$C$bank) && o$A$terms>1L && o$C$terms>1L)
    path$fast <- .np_iv_ad_level_coords(o,path,terminal)
  if (is.null(path$fast)) path$fast <- .np_iv_ad_single_bank(o,path,donors,terminal)
  if (is.null(path$fast)) return(literal)
  parent <- drop(path$inputs$parent)
  if (!is.null(o$P$bind)) o$P$panel <- o$P$bind(parent)
  if (length(targets)==1L && isTRUE(targets[[1L]]$training))
    return(function(j) stats::setNames(.np_iv_ad_panel(o,path,j),names(targets)))
  u <- drop(path$states[[1L]]$u)
  y <- drop(path$inputs$y)
  if (o$d) level <- drop(o$J(path$states[[1L]]$q))+mean(y)
  targets <- lapply(targets,.np_iv_ad_bind_output,path=path)
  function(j) {
    block <- .np_iv_ad_panel(o,path,j)
    if (both) {
      z <- block$value
      du <- block$du
    } else if (terminal) du <- block else z <- block[[1L]]
    lapply(targets,function(e) {
      if (e$integral) return(sweep(e$integrate(z),2L,(y-level)[j]/o$n,"+"))
      if (e$training) return(z)
      d <- e$C$panel(j)(u)+.np_iv_ad_action(e$C,du)
      d+e$P$panel(j)(parent)
    })
  }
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
    blocks <- .np_iv_ad_blocks(o,path,list(e),seq_len(o$n))
    D <- matrix(0,length(value),o$n)
    for (cases in .np_iv_chunks(seq_len(o$n),32L)) {
      block <- blocks(cases)[[1L]]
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
  blocks <- .np_iv_ad_blocks(o,path,targets,cases)
  completed <- 0L
  for (i in .np_iv_chunks(cases,32L)) {
    block <- blocks(i)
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
  if (!is.null(s[["conditional"]]))
    return(.np_iv_x_fit(s,call,flags,ptm,o,cases))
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
  path <- o[["selected"]]
  if (is.null(path)) {
    path <- .np_iv_ad_selected(s,o)
  } else if (!identical(path$param,s$selection$value) ||
             !identical(path$step,s$selection$step)) {
    stop("Retained IV path disagrees with the selected regularization",call.=FALSE)
  }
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
  if (d && is.null(record[["conditional"]]) && is.null(record[["finite"]]) &&
      is.null(record[["regression.stages"]]) &&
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
  selection <- identical(dots[[".iv.selection"]],.np_iv_tuning)
  if (selection) {
    dots[[".iv.selection"]] <- NULL
    cl[[".iv.selection"]] <- NULL
  }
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
      any(vapply(as.data.frame(args[["x"]]),is.factor,logical(1L))))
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
  if (!is.null(s[["conditional"]])) {
    o <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_x_build(s))
    s$conditional$support <- .np_iv_x_support(s,o)
  }
  if (!is.null(s[["finite"]])) {
    o <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_fd_build(s))
    s$finite$scale <- o$L
  }
  grid <- .np_iv_ad_grid(s,solver,rule,args[["constant"]],args[["iterate.max"]],args[["alpha"]])
  s$controls$constant <- grid$step
  .np_iv_hat_run("IV regularization",{
    if (!is.null(s[["conditional"]])) {
      s$selection <- .np_iv_x_select(s,o,grid)
    } else if (!is.null(s[["finite"]])) {
      s$selection <- .np_iv_fd_select(s,o,grid)
    } else {
      o <- .np_iv_ad_checked(.np_iv_ad_comm(),.np_iv_ad_build(s))
      selection <- selection && !length(flags) && is.null(s$grid$zeval) &&
        is.null(s$grid$xeval) && is.null(s$design$x) &&
        NCOL(s$design$z)==1L && NCOL(s$design$w)==1L &&
        is.numeric(as.data.frame(s$design$z)[[1L]]) &&
        is.numeric(as.data.frame(s$design$w)[[1L]]) &&
        is.null(s[["regression.stages"]]) && is.null(s[["stage.bounds"]])
      if (selection) s$selection <- .np_iv_ad_select(s,o,grid) else {
        result <- .np_iv_ad_select(s,o,grid,retain=TRUE)
        s$selection <- result$selection
        o$selected <- result$selected
      }
    }
    s$regularization <- s$selection$rule
    if (selection && is.null(s[["conditional"]]) && is.null(s[["finite"]])) {
      # Formula processing adds the same omission and role metadata before
      # extraction. No state, derivative row or evaluated curve is requested.
      structure(list(iv.record=unclass(s),method=s$method,
                     smoothing.spec=s$smoothing.spec),class=family)
    } else .np_iv_ad_replay(s,cl,args[flags],start,o)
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

.np_iv_ad_batch_direct <- function(s,counts,integrate,adjoint,residual,initial,slope,valid,
                                   z,y,at,gradient,ev) {
  level <- integrate(z,slope)
  r <- if (s$controls$smooth.residuals) residual(y-level) else initial-residual(level)
  mu <- colSums(counts*y)/colSums(counts)
  B <- function(v) {
    centered <- sweep(integrate(z,adjoint(v)),2L,mu,"-")
    s$selection$value*v+residual(centered)
  }
  # Resolve the corrected response in the original case metric.
  solution <- .np_iv_plot_batch_solve(B,r,counts,valid,accuracy=32*.Machine$double.eps)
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
  blocks <- .np_iv_ad_blocks(o,path,list(e),donors)
  D <- matrix(0,length(at),length(donors))
  for (j in .np_iv_chunks(seq_along(donors),32L))
    D[,j] <- blocks(donors[j])[[1L]]
  list(value=value,scores=D)
}

# Transport a zero-ridge response map into an orthogonal coordinate
# system spanning exactly the requested design. Ridge decisions are
# already made using the original moments. Never transform a penalty.
.np_iv_glp_frame <- function(X, scalar=FALSE) {
  f <- qr(X,LAPACK=TRUE)
  R <- qr.R(f)
  if (!isTRUE(rcond(R)>.Machine$double.eps*max(dim(X)))) {
    if (scalar) return(list(X=X,local=TRUE))
    .np_iv_unresolved("Unresolved IV polynomial basis")
  }
  list(X=qr.Q(f),evaluate=function(E)
    t(forwardsolve(t(R),t(E[,f$pivot,drop=FALSE]))))
}

# Retain only the local pivots, scales and small solves. In particular
# a precision request at every site must not retain n-by-n kernel rows.
.np_iv_glp_map <- function(x,at,p,g,X,C,kernel,symmetric,refine,ranked=FALSE,
                           ridge=NULL,prepared=NULL,weighted=NULL,
                           kernel.width=NULL) {
  force(C); force(kernel); force(X); force(symmetric); force(ridge); force(prepared)
  n <- nrow(X)
  m <- nrow(C)
  order <- if (g<0L) 2L else as.integer(g)
  q <- ncol(X)
  if (as.double(n)*m<=32768) {
    # The cache bounds total entries. Its provider may have a smaller
    # column budget for one native request, including on a training grid.
    if (is.null(kernel.width) || m<=kernel.width) {
      block <- kernel(seq_len(m))
    } else {
      block <- matrix(0,n,m)
      for (i in .np_iv_chunks(seq_len(m),kernel.width))
        block[,i] <- kernel(i)
    }
    kernel <- function(i) block[,i,drop=FALSE]
  }
  pen <- ridge$i
  extra <- weighted$i
  if (is.null(prepared) && length(refine)) {
    shift <- scale <- matrix(0,m,q)
    coef <- array(0,c(m,q,3L))
    inv <- vector("list",m)
    for (i in .np_iv_chunks(refine,.np_iv_mf_width(n))) {
      K <- kernel(i)
      for (j in seq_along(i)) {
        z <- .np_iv_rank_local(x[[1L]],at[[1L]][i[j]],K[,j],p,compact=TRUE)
        shift[i[j],] <- z$shift
        scale[i[j],] <- z$scale
        coef[i[j],,] <- z$coeff
        inv[[i[j]]] <- z$inv
      }
      .np_iv_hat_pulse()
    }
    prepared <- list(shift=shift,scale=scale,coef=coef,inv=inv)
  }
  if (length(refine)) {
    shift <- prepared$shift
    scale <- prepared$scale
    coeff <- matrix(prepared$coef[,,order+1L],m,q)
  }
  product <- function(D,T,K) {
    if (!ranked) return(tcrossprod(T,D)*t(K))
    attr(T,".np.fit.accepted") <- TRUE
    .Call(C_np_plot_projection_apply,D,T,K)
  }
  # K is in query-by-donor order, even for a transposed kernel query.
  apply <- function(i,cases,K,score=FALSE) {
    r <- which(i%in%refine)
    out <- matrix(0,length(i),length(cases))
    ordinary <- which(!i%in%c(refine,pen,extra))
    if (length(ordinary)) {
      D <- X[cases,,drop=FALSE]
      T <- .np_plot_projection_slice(C,i[ordinary])
      out[ordinary,] <- product(D,T,t(K[ordinary,,drop=FALSE]))
    }
    if (length(extra)) {
      R <- which(i%in%extra)
      if (length(R)) out[R,] <- weighted$rows(i[R],cases)
    }
    if (length(pen)) {
      R <- which(i%in%pen)
      if (length(R)) out[R,] <- ridge$rows(match(i[R],pen),cases,K[R,,drop=FALSE])
    }
    if (length(r)) {
      rows <- i[r]
      sw <- sqrt(K[r,,drop=FALSE])
      u <- sw
      value <- 0
      if (score) basis <- vector("list",q)
      for (k in seq_len(q)) {
        u <- u/scale[rows,k]
        value <- value+u*coeff[rows,k]
        if (score) basis[[k]] <- u
        if (k<q) u <- u*outer(shift[rows,k],x[[1L]][cases],function(z,v) v-z)
      }
      out[r,] <- sw*value
    }
    if (!score) return(out)
    list(H=out,local=if (length(r)) list(basis=basis,sw=sw,dual=value))
  }
  rows <- function(i) apply(i,seq_len(n),t(kernel(i)))
  columns <- function(cases) {
    if (symmetric) K <- kernel(cases)
    else {
      K <- matrix(0,m,length(cases))
      for (i in .np_iv_chunks(seq_len(m),.np_iv_mf_width(n)))
        K[i,] <- t(kernel(i)[cases,,drop=FALSE])
    }
    apply(seq_len(m),cases,K,TRUE)
  }
  list(X=X,z=x[[1L]],rows=rows,columns=columns,kernel=kernel,refine=refine,order=order,
       prepared=prepared,ridge=ridge,qr=extra)
}

# The native fit supplies the accepted projections in sorted training
# order. Capture once for this geometry, restore the donor order and
# query only a bounded kernel tile at a time.
.np_iv_rank_map <- function(x,at,h,p,g,owner,cache) {
  item <- owner$layout(x,h)
  bw <- item$bw
  n <- nrow(x)
  order <- if (g<0L) 2L else as.integer(g)
  cap <- .np_plot_lsq_gradient_projection(bw,item$x,numeric(n),at,
    gradient.order=if (g) order else 1L,capture.gradient=TRUE,
    capture.mean.only=!g,training=FALSE)
  if (isTRUE(cap$fit.projection[[3L]])) {
    # The IV operator uses literal Gaussian weights even where the
    # ordinary regression selector certifies a pooled mean.
    X <- cap$fit.projection[[1L]]
    if (!is.null(item$inverse)) X <- X[item$inverse,,drop=FALSE]
    E <- W.lp(xdat=x,exdat=at,degree=p,gradient.vec=if (g) order)
    kernel <- function(i) stats::dnorm(outer(x[[1L]],at[[1L]][i],"-")/h)/h
    out <- .np_iv_glp_dual(x,at,p,g,X,E,kernel,.np_iv_glp_frame(X),
                           identical(x,at),new.env(),NULL)
    for (i in .np_iv_chunks(seq_len(nrow(at)),.np_iv_mf_width(n))) {
      a <- owner$get(x,at[i,,drop=FALSE],h,order)
      if (any(a$ridge>0)) return(NULL)
      if (!.np_iv_if_match(out$rows(i),a$H))
        stop("IV uncertainty could not reproduce the fitted polynomial response weights")
    }
    return(out)
  }
  X <- cap$fit.projection[[1L]]
  C <- cap$fit.projection[[2L]]
  policy <- attr(C,".np.fit.precision",exact=TRUE)
  refine <- if (!is.null(policy)) which(policy[,2L]>0 & cap$ridge==0) else integer()
  if (g) C <- .np_plot_projection_slice(cap$gradient.projection,
                                       seq_len(nrow(at)),seq_len(ncol(X)))
  # Precision rows use the Newton solve above. Never replay a factor
  # from a subset of donors.
  if (!is.null(policy)) {
    policy[,2L] <- 0
    attr(C,".np.fit.precision") <- policy
  }
  # Reserve the original linear geometry plus a bounded kernel tile.
  # No training-by-evaluation product is part of this allowance.
  kernel.width <- 128L
  budget <- 128*(as.double(n)+nrow(at))+64*kernel.width*as.double(n)
  geo <- .np_plot_lsq_gate_geometry(bw,item$x,at,max.bytes=budget)
  attr(geo,".np.fit.gate") <- cap$gate
  inverse <- item$inverse
  if (!is.null(inverse)) X <- X[inverse,,drop=FALSE]
  kernel <- function(i) {
    K <- .np_plot_lsq_gate_weights(bw,geo,i,training=FALSE,max.bytes=budget)
    if (is.null(inverse)) K else K[inverse,,drop=FALSE]
  }
  pen <- which(cap$ridge>0)
  ridge <- if (length(pen)) {
    .np_iv_rank_penalties(x,at,h,p,g,owner,pen,cap$ridge[pen])
  }
  if (!identical(cache$ref,refine)) cache$prepared <- NULL
  map <- .np_iv_glp_map(x,at,p,g,X,C,kernel,identical(x,at),refine,TRUE,ridge,
                        prepared=cache$prepared,kernel.width=kernel.width)
  map$check <- X
  map$target <- if (!g && identical(x,at)) X else
    W.lp(xdat=x,exdat=at,degree=p,gradient.vec=if (g) order)
  cache$ref <- refine
  cache$prepared <- map$prepared
  map
}

# Bank the fitted polynomial coefficients for all fixed right sides
# together. A donor panel then needs only its own columns and residuals.
.np_iv_glp_scores <- function(H, info, sites, g, training) {
  force(H); force(info); force(g)
  X <- info$X
  n <- nrow(X)
  m <- H$m
  q <- ncol(X)
  index <- if (is.null(sites)) seq_len(m) else sites$first
  tile <- .np_iv_chunks(index, .np_iv_mf_width(n))
  restore <- function(x) if (is.null(sites)) x else x[sites$index,,drop=FALSE]
  ref <- info$refine
  pen <- info$ridge$i
  checked <- FALSE
  coefficients <- function(v) {
    width <- ncol(v)
    B <- array(0,c(m,q,width))
    for (i in tile) {
      K <- info$kernel(i)
      if (any(!is.finite(K)) ||
          any(!i%in%pen & colSums(K)<=.Machine$double.eps*colSums(abs(K))))
        stop("IV inference cannot resolve the local kernel mass",call.=FALSE)
      # Check the actual shared row against every requested polynomial
      # term once. A penalised row uses its recorded equation instead.
      if (!checked) {
        id <- i[!i%in%pen]
        if (length(id) && !.np_iv_if_match(H$rows(id)%*%info$check,
                                            info$target[id,,drop=FALSE]))
          stop("IV uncertainty could not reproduce the fitted polynomial response weights",
               call.=FALSE)
      }
      use <- !i%in%c(ref,pen)
      if (any(use)) {
        # Select the arithmetic per site. A signed neighbour in the
        # same tile must not change another site's projection.
        unsigned <- use
        if (any(K<0)) unsigned <- use & colSums(K<0)==0L
        if (any(unsigned)) {
          if (q<=101L) {
            b <- .Call(C_np_iv_case_qr,X,K[,unsigned,drop=FALSE],v,rep(FALSE,sum(unsigned)))
            B[i[unsigned],,] <- aperm(array(b,c(q,sum(unsigned),width)),c(2L,1L,3L))
          } else {
            # The native scalar workspace has 101 columns. A product
            # space of any width uses the same pivoted weighted QR.
            for (j in which(unsigned)) {
              sw <- sqrt(K[,j])
              f <- qr(X*sw,LAPACK=TRUE)
              if (!isTRUE(rcond(qr.R(f))>nrow(X)*.Machine$double.eps))
                .np_iv_unresolved("IV influence requires a resolved, unregularized local polynomial projection")
              B[i[j],,] <- qr.coef(f,v*sw)
            }
          }
        }
        # Signed weights require the full signed normal equations.
        for (j in which(use & !unsigned)) {
          W <- X*K[,j]
          G <- crossprod(X,W)
          if (!isTRUE(rcond(G)>.Machine$double.eps))
            .np_iv_unresolved("Unresolved IV polynomial score")
          B[i[j],,] <- chol2inv(chol(G))%*%crossprod(W,v)
        }
      }
      for (j in which(i%in%ref)) {
        a <- i[j]
        sw <- sqrt(K[,j])
        D <- matrix(0,n,q)
        u <- sw
        for (k in seq_len(q)) {
          u <- u/info$prepared$scale[a,k]
          D[,k] <- u
          if (k<q) u <- u*(info$z-info$prepared$shift[a,k])
        }
        B[a,,] <- info$prepared$inv[[a]]%*%crossprod(D,sw*v)
      }
      .np_iv_hat_pulse()
    }
    checked <<- TRUE
    B
  }
  prepare <- function(V) {
    V <- as.matrix(V)
    storage.mode(V) <- "double"
    B <- coefficients(V)
    function(cases) {
      part <- info$columns(cases)
      a <- part$H
      D <- X[cases,,drop=FALSE]
      function(t) {
        if (length(ref)+length(pen)==m) {
          out <- matrix(0,length(index),length(cases))
        } else {
          fit <- tcrossprod(matrix(B[index,,t],length(index),q),D)
          out <- a[index,,drop=FALSE]*(rep(V[cases,t],each=length(index))-fit)
        }
        if (length(ref)) {
          j <- which(index%in%ref)
          loc <- part$local
          fitted <- 0
          ix <- match(index[j],ref)
          for (k in seq_len(q))
            fitted <- fitted+loc$basis[[k]][ix,,drop=FALSE]*B[index[j],k,t]
          out[j,] <- loc$dual[ix,,drop=FALSE]*(loc$sw[ix,,drop=FALSE]*
            rep(V[cases,t],each=length(j))-fitted)
        }
        if (length(pen)) {
          j <- which(index%in%pen)
          out[j,] <- info$ridge$score(V[,t],g,cases)[match(index[j],pen),,drop=FALSE]
        }
        restore(out)
      }
    }
  }
  H$panel <- function(cases) {
    force(cases)
    function(v) prepare(v)(cases)(1L)
  }
  H$bind <- function(v) {
    bank <- prepare(v)
    function(cases) {
      one <- bank(cases)
      function(v) one(1L)
    }
  }
  if (!g && !is.null(sites) && is.null(H$tiles) &&
      !length(ref) && !length(pen) && !length(info$qr)) {
    H$geometry <- function() {
      weights <- t(info$kernel(index))
      list(level=H$rows(index),X=X,weights=weights,
        inverse=lapply(seq_along(index),function(i)
          chol2inv(chol(crossprod(X,weights[i,]*X)))))
    }
  }
  H$polynomial <- TRUE
  if (!g && training) {
    H$terms <- q
    if (!length(ref) && !length(pen)) H$project.scores <- function(stage,test,V) {
      if (!isTRUE(stage$error<=1e-14*stage$size)) return(NULL)
      if (as.double(q)*ncol(V)*max(n,ncol(test)*ncol(stage$Q))>2097152)
        return(NULL)
      B <- coefficients(V)
      if (!is.null(sites))
        B <- B[index[sites$index],,,drop=FALSE]
      .np_iv_glp_contract(stage,test,V,X,B)
    }
    H$bank <- function(V) {
      if (as.double(m)*q*NCOL(V)>2097152) return(NULL)
      prepare(V)
    }
  }
  H
}

.np_iv_glp_dual <- function(x,e,p,g,W,E,kernel,frame,symmetric,cache,original) {
  X <- frame$X
  local <- isTRUE(frame$local)
  if (!local) T <- if (!g && identical(x,e)) X else frame$evaluate(E)
  C <- matrix(0,nrow(e),ncol(X))
  ref <- needs.qr <- logical(nrow(e))
  pen <- cache$level.ridge$i
  ridge <- if (length(pen)) {
    response <- function(i,cases,K)
      tcrossprod(original[pen[i],,drop=FALSE],W[cases,,drop=FALSE])*K
    list(i=pen,rows=response,score=.np_iv_ad_level_ridge(cache$level.ridge)$score)
  }
  scalar <- ncol(x)==1L && is.numeric(x[[1L]])
  for (i in .np_iv_chunks(seq_len(nrow(e)),.np_iv_mf_width(nrow(x)))) {
    K <- kernel(i)
    for (j in seq_along(i)) {
      if (i[j]%in%pen) next
      k <- K[,j]
      if (local) {
        if (!scalar || any(k<0)) .np_iv_unresolved("Unresolved IV polynomial basis")
        ref[i[j]] <- TRUE
        next
      }
      G <- crossprod(X,k*X)
      if (all(k>=0) && (isTRUE(cache$condition[i[j]]) ||
          rcond(G)<sqrt(.Machine$double.eps))) {
        if (scalar) ref[i[j]] <- TRUE else needs.qr[i[j]] <- TRUE
      } else {
        if (!isTRUE(rcond(G)>.Machine$double.eps))
          .np_iv_unresolved("IV influence requires a resolved, unregularized local polynomial projection")
        C[i[j],] <- chol2inv(chol(G))%*%T[i[j],]
      }
    }
    .np_iv_hat_pulse()
  }
  weighted <- if (any(needs.qr)) {
    idx <- which(needs.qr)
    one <- function(j) {
      sw <- sqrt(drop(kernel(j)))
      f <- qr(X*sw,LAPACK=TRUE)
      R <- qr.R(f)
      if (!isTRUE(rcond(R)>nrow(X)*.Machine$double.eps))
        .np_iv_unresolved("IV influence requires a resolved, unregularized local polynomial projection")
      sw*drop(qr.Q(f)%*%forwardsolve(t(R),T[j,f$pivot]))
    }
    saved <- if (length(idx)*as.double(nrow(X))<=262144) lapply(idx,one)
    rows <- function(i,cases) {
      out <- matrix(0,length(i),length(cases))
      for (j in seq_along(i)) {
        a <- if (is.null(saved)) one(i[j]) else saved[[match(i[j],idx)]]
        out[j,] <- a[cases]
      }
      out
    }
    list(i=idx,rows=rows)
  }
  map <- .np_iv_glp_map(x,e,p,g,X,C,kernel,symmetric,which(ref),ridge=ridge,
                        prepared=cache$prepared,weighted=weighted)
  map$check <- W
  map$target <- E
  cache$prepared <- map$prepared
  map
}

# Contract the response derivative before splitting donor columns.
# For every basis column k, T' diag(beta[k]) L is reused by every block.
# Nothing in the calculation depends on a particular polynomial degree.
.np_iv_glp_contract <- function(H,test,V,X,B) {
  u <- ncol(V)
  q <- ncol(X)
  r <- ncol(test)
  z <- ncol(H$L)
  left <- crossprod(test,H$L)
  weights <- matrix(0,r*u,q*z)
  for (j in seq_len(u)) {
    rows <- (j-1L)*r+seq_len(r)
    for (k in seq_len(q)) {
      cols <- (k-1L)*z+seq_len(z)
      weights[rows,cols] <- crossprod(test,H$L*B[,k,j])
    }
  }
  function(cases) {
    b <- H$Q[cases,,drop=FALSE]
    raw <- tcrossprod(left,b)
    factors <- matrix(0,length(cases),q*z)
    for (k in seq_len(q))
      factors[,(k-1L)*z+seq_len(z)] <- b*X[cases,k]
    fitted <- tcrossprod(weights,factors)
    out <- matrix(0,r*length(cases),u)
    for (j in seq_len(u)) {
      rows <- (j-1L)*r+seq_len(r)
      out[,j] <- as.vector(raw*rep(V[cases,j],each=r)-fitted[rows,,drop=FALSE])
    }
    out
  }
}

# Write the level iteration as u = A [v, L] a, with C = L Q'.
# Only Q' du reaches the next iteration. Contract the two score maps
# once in these coordinates, irrespective of degree and instrument rank.
.np_iv_ad_level_coords <- function(o,path,output=FALSE) {
  A <- o$A
  C <- o$C
  n <- o$n
  r <- ncol(C$L)
  steps <- as.double(max(path$param))
  if ((!identical(output,FALSE) && (is.null(A$bind) || is.null(C$bind))) ||
      !r || !isTRUE(C$error<=1e-14*C$size) ||
      32*r*(steps+r+1)>2097152 ||
      4*as.double(n)*(r+1)>4194304) return(NULL)
  V <- cbind(drop(path$inputs$y-path$inputs$m),C$L)
  U <- .np_iv_ad_action(A,V)
  T <- .np_iv_ad_action(A,C$Q,TRUE)
  M <- crossprod(C$Q,U)
  K <- M[,-1L,drop=FALSE]
  step <- path$step
  alpha <- matrix(0,r+1L,steps)
  beta <- matrix(0,r,steps)
  a <- numeric(r+1L)
  b <- numeric(r)
  next.state <- 1L
  for (i in seq_len(steps)) {
    alpha[,i] <- a
    beta[,i] <- b
    a <- a+step*c(1,-b)
    b <- b+step*(M[,1L]-drop(K%*%b))
    if (i==path$param[next.state]) {
      selected <- path$states[[next.state]]
      u <- drop(U%*%a)
      q0 <- drop(path$inputs$m)+drop(C$L%*%b)
      if (!isTRUE(max(abs(u-drop(selected$u)))<=1e-8*(1+max(abs(selected$u))) &&
                  max(abs(q0-drop(selected$q)))<=1e-8*(1+max(abs(selected$q)))))
        stop("Projected LF updates disagree with the selected path",call.=FALSE)
      next.state <- next.state+1L
    }
  }
  # The trajectory generally spans fewer directions than the smoother.
  # Factor only the small coordinate matrices, checking every column.
  split <- function(B) {
    f <- qr(B,LAPACK=TRUE)
    d <- abs(diag(qr.R(f)))
    k <- max(1L,sum(d>max(d)*4*.Machine$double.eps))
    if (k<nrow(B)) {
      Q <- qr.Q(f)[,seq_len(k),drop=FALSE]
      Z <- crossprod(Q,B)
      if (all(colSums((B-Q%*%Z)^2)<=1e-28*colSums(B^2)))
        return(list(map=Q,coef=Z))
    }
    list(map=diag(nrow(B)),coef=B)
  }
  l <- split(beta)
  h <- split(alpha)
  left <- .np_iv_ad_left(A,C$Q,cbind(V[,1L],C$L%*%l$map))
  if (is.null(left)) return(NULL)
  right <- .np_iv_ad_left(C,T,U%*%h$map)
  if (is.null(right)) return(NULL)
  # External-only output consumes du, never the terminal training
  # derivative. Avoid preparing and applying that score bank.
  training <- !isTRUE(output)
  if (training) {
    terminal <- C$bank(do.call(cbind,lapply(path$states,function(z) drop(z$u))))
    if (is.null(terminal)) return(NULL)
  }
  if (!identical(output,FALSE)) {
    # The derivative of the final instrument vector is the sum of
    # the increments. Linearity permits one cumulative RHS per stage.
    vbar <- steps*V[,1L]-drop(C$L%*%rowSums(beta))
    ubar <- drop(U%*%rowSums(alpha))
    dv <- A$bind(vbar)
    dx <- C$bind(ubar)
  }
  function(da,dc,dm,cases) {
    d <- left(cases)
    start <- matrix(d[,1L],r,length(cases))-crossprod(T,dm)
    terms <- d[,-1L,drop=FALSE]%*%l$coef+right(cases)%*%h$coef
    if (training) last <- terminal(cases)
    state <- accumulated <- start*0
    begin <- 0L
    out <- vector("list",length(path$param))
    for (j in seq_along(path$param)) {
      for (i in seq_len(path$param[j]-begin)) {
        if (!identical(output,FALSE)) accumulated <- accumulated+state
        state <- state+step*(start-terms[,begin+i]-K%*%state)
        if (i%%16L==0L) .np_iv_hat_pulse()
      }
      begin <- path$param[j]
      if (training) out[[j]] <- dm+last(j)+C$L%*%state
    }
    if (!identical(output,FALSE)) {
      du <- step*(dv(cases)(vbar)-.np_iv_ad_action(A,
        steps*dm+dx(cases)(ubar)+C$L%*%accumulated))
      if (isTRUE(output)) return(du)
      return(list(value=out[[1L]],du=du))
    }
    out
  }
}

# Keep one equation per distinct penalised target. The fitted owner
# supplies both the native row and the derivative of its ridge rule.
# A large exceptional set must not allocate all targets by all donors.
.np_iv_rank_penalties <- function(x,at,h,p,g,owner,pen,lambda) {
  force(lambda); force(g)
  target <- at[pen,,drop=FALSE]
  first <- which(!duplicated(target[[1L]]))
  index <- match(target[[1L]],target[[1L]][first])
  if (!identical(as.numeric(lambda),as.numeric(lambda[first[index]])))
    stop("IV inference cannot reproduce the selected local ridge",call.=FALSE)
  n <- nrow(x)
  get <- function(k) {
    b <- .np_iv_rank_score_stage(x,target[first[k],,drop=FALSE],h,p,owner)
    if (!identical(as.numeric(b$parts()$r),as.numeric(lambda[first[k]])))
      stop("IV inference cannot reproduce the selected local ridge",call.=FALSE)
    b
  }
  ids <- seq_along(first)
  cached <- if (as.double(n)*length(ids)<=131072) get(ids)
  rows <- function(i,cases,K) {
    k <- index[i]
    if (!is.null(cached)) return(cached$rows(g)[k,cases,drop=FALSE])
    u <- unique(k)
    values <- matrix(0,length(u),length(cases))
    for (j in .np_iv_chunks(seq_along(u),.np_iv_mf_width(n)))
      values[j,] <- get(u[j])$rows(g)[,cases,drop=FALSE]
    values[match(k,u),,drop=FALSE]
  }
  score <- function(v,g,cases) {
    if (!is.null(cached))
      return(cached$score(v,g,cases)[index,,drop=FALSE])
    out <- matrix(0,length(ids),length(cases))
    for (j in .np_iv_chunks(ids,.np_iv_mf_width(n)))
      out[j,] <- get(j)$score(v,g,cases)
    out[index,,drop=FALSE]
  }
  list(i=pen,rows=rows,score=score)
}
