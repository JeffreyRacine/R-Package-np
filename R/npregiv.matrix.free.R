# The regularized equation is a product of two smoothers. They need
# neither be symmetric nor adjoints. Never form an observation-space Gram.
# Count square cells in double precision to avoid integer overflow.
# Repeated penalty trials amortize projection earlier than a single
# fixed solve. Keep direct workspace bounded in both paths.
.np_iv_mf_needed <- function(n, searching=FALSE, degree=1L, categorical=FALSE) {
  # A higher-order pilot solve feeds back into bandwidth selection.
  # Tiny numerical perturbations can redirect that search. Preserve
  # the direct order up to a hard ceiling of 32 MiB per square array.
  # Nearly pooled categories can give a flat penalty objective.
  # Keep direct arithmetic within the fixed-solve budget in that case.
  cells <- if (searching && degree > 1L) 32 * 131072 else
    if (searching && !categorical) 131072 else 8 * 131072
  as.double(n) * n > cells
}

.np_iv_mf_selected <- function(s)
  identical(s$method, "Tikhonov") && .np_iv_mf_needed(length(s$response))

.np_iv_mf_width <- function(n)
  max(1L, min(128L, n %/% 2L, floor(131072 / n)))

.np_iv_mf_stage <- function(mydata.train, mydata.eval=NULL, bws, p,
                            deriv=0L, deriv.index=1L, ..., .iv.owner=NULL) {
  x <- as.data.frame(mydata.train)
  e <- if (is.null(mydata.eval)) x else as.data.frame(mydata.eval)
  args <- c(list(mydata.train=x, bws=bws, p=if (length(p)) p[1L] else 0L,
                 deriv=deriv, deriv.index=deriv.index), list(...))
  # Projection visits rows out of order and correction may revisit
  # them. Report each training ridge once, in the original row order.
  project <- !deriv && is.null(mydata.eval)
  if (project) {
    pending <- new.env(hash=TRUE, parent=emptyenv())
    args$.iv.report <- function(row, ridge, immediate) {
      if (!is.null(pending)) pending[[as.character(row)]] <- list(row, ridge, immediate)
    }
  }
  project.rows <- if (is.null(.iv.owner)) .np_iv_tikh_rows else .iv.owner$rows
  rows <- function(i) {
    a <- do.call(project.rows, c(args, list(mydata.eval=e[i,,drop=FALSE],.iv.row.index=i)))
    if (!is.matrix(a) || any(!is.finite(a)))
      stop("matrix-free Tikhonov encountered unresolved smoothing rows", call.=FALSE)
    a
  }
  stage <- list(n=nrow(x),m=nrow(e),rows=rows)
  if (!project) return(stage)
  on.exit({
    for (i in sort(as.integer(ls(pending))))
      do.call(.np_iv_tikh_warning,pending[[as.character(i)]])
    pending <- NULL
  })
  .np_iv_mf_project(stage,x,bws)
}

# Deterministic sample for constructing a basis only. Measure the residual
# of the approximation H = L Q' + E on ALL rows, including unsampled ones.
.np_iv_mf_project <- function(stage,x=NULL,h=NULL) {
  n <- stage$n
  k <- min(96L, max(1L, n %/% 2L))
  # Spread univariate sites across the support, including thin tails.
  if (!is.null(x) && ncol(x)==1L && is.numeric(x[[1L]])) {
    o <- order(x[[1L]])
    v <- x[[1L]][o]
    if (length(h)==1L && is.finite(h) && h>0)
      k <- min(k, 24L + ceiling(4*diff(range(v))/h))
    sample <- o[unique(pmax(1L,findInterval(seq(v[1L],v[n],length.out=k),v)))]
    k <- length(sample)
  } else sample <- as.integer(round(seq(1,n,length.out=k)))
  B <- stage$rows(sample)
  F <- qr(t(B), LAPACK=TRUE)
  d <- abs(diag(qr.R(F)))
  rank <- min(k, 3L + sum(d > max(d)*8*.Machine$double.eps))
  Q <- qr.Q(F)[,seq_len(rank),drop=FALSE]
  budget <- min(96L,max(1L,n %/% 2L))
  L <- matrix(0,n,budget)
  size <- error <- 0
  rest <- seq_len(n)[-sample]
  for (i in c(list(sample), .np_iv_chunks(rest,.np_iv_mf_width(n)))) {
    if (!length(i)) next
    H <- if (identical(i,sample)) B else stage$rows(i)
    C <- H %*% Q
    E <- H - tcrossprod(C,Q)
    # A sparse tail or an unsampled category can add directions. Extend
    # only with significant residuals, reorthogonalizing against Q. Earlier
    # rows retain their measured errors and zero new coefficients.
    if (rank < budget && sum(E^2) > 1e-28*sum(H^2)) {
      R <- t(E) - Q %*% crossprod(Q,t(E))
      F <- qr(R,LAPACK=TRUE)
      cut <- 16*.Machine$double.eps*max(sqrt(rowSums(H^2)))
      add <- min(budget-rank,sum(abs(diag(qr.R(F)))>cut))
      if (add) {
        extra <- qr.Q(F)[,seq_len(add),drop=FALSE]
        extra <- qr.Q(qr(extra - Q %*% crossprod(Q,extra),LAPACK=TRUE))
        Q <- cbind(Q,extra)
        rank <- rank + add
        C <- H %*% Q
        E <- H - tcrossprod(C,Q)
      }
    }
    L[i,seq_len(rank)] <- C
    size <- size + sum(H^2)
    error <- error + sum(E^2)
  }
  stage$L <- L[,seq_len(rank),drop=FALSE]
  stage$Q <- Q
  stage$size <- sqrt(size)
  stage$error <- sqrt(error)
  stage
}

.np_iv_mf_apply <- function(H, b, transpose=FALSE, exact=FALSE) {
  b <- .np_iv_rhs(b, if (transpose) H$m else H$n)
  if (!exact && !is.null(H$L) && H$error <= 1e-14 * H$size) {
    if (transpose) return(H$Q %*% crossprod(H$L,b))
    return(H$L %*% crossprod(H$Q,b))
  }
  out <- matrix(0, if (transpose) H$n else H$m, ncol(b))
  for (i in .np_iv_chunks(seq_len(H$m),.np_iv_mf_width(H$n))) {
    rows <- H$rows(i)
    if (transpose) out <- out + crossprod(rows,b[i,,drop=FALSE])
    else out[i,] <- rows %*% b
  }
  out
}

# Projected product U Q'. The discarded operator has 2-norm bounded by
# ||E_left||F ||right||F + ||L_left Q_left'||F ||E_right||F.
# Woodbury gives a reusable initial inverse (I - K Q')/alpha.
.np_iv_mf_system <- function(left, right, alpha, product=NULL) {
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0)
    stop("matrix-free Tikhonov requires a positive finite alpha",call.=FALSE)
  scale <- alpha + left$size*right$size
  unresolved <- function()
    stop("matrix-free Tikhonov conditioning screen failed at alpha=",
         format(alpha,digits=17), ". The selected system is numerically unresolved.",
         call.=FALSE)
  if (!is.finite(scale) || alpha <= sqrt(.Machine$double.eps)*scale)
    unresolved()
  error <- left$error*right$size + (left$size+left$error)*right$error
  if (!is.null(product)) error <- product$error
  sys <- list(left=left,right=right,alpha=alpha,error=error)
  U <- if (is.null(product)) left$L %*% crossprod(left$Q,right$L) else product$U
  Q <- if (is.null(product)) right$Q else product$Q
  D <- crossprod(Q,U)
  diag(D) <- diag(D)+alpha
  if (is.finite(error) && error < alpha/10 && rcond(D) > .Machine$double.eps) {
    sys$K <- t(solve(t(D),t(U)))
    # Bound the sensitivity to discarded rows, including weak shifts
    # where a small backward error need not imply a small solution error.
    # Q has orthonormal columns. Use ||K||F >= ||K||2. This is a
    # conservative scale screen, not a dense condition estimate.
    growth <- 1 + norm(sys$K,"F")
    if (!is.finite(growth) || alpha <= sqrt(.Machine$double.eps)*scale*growth)
      unresolved()
    sys$loss <- error*growth/alpha
    sys$Q <- Q
    sys$U <- U
  } else if (is.finite(error) && error >= alpha/10 && error <= 32*alpha &&
             rcond(D) >= 1e-10) {
    # Only a candidate accelerator. A weak or unusable factor leaves the
    # original full solver in charge. No shift or ridge is modified.
    K <- tryCatch(t(solve(t(D),t(U))), error=function(e) NULL)
    if (!is.null(K) && all(is.finite(K)) &&
        alpha > sqrt(.Machine$double.eps)*scale*(1 + norm(K,"F")))
      sys$warm <- list(K=K, Q=Q)
  }
  sys
}

.np_iv_mf_norm <- function(x) sqrt(colSums(x*x))

# The discarded directions can be too large to certify a projected
# solution yet small enough for a useful preconditioner. Always test
# the original equation. Accept columns separately, with at most one
# previous correction and residual per active direction.
.np_iv_mf_correct <- function(sys, b, transpose, full) {
  warm <- sys$warm
  step <- if (transpose)
    function(v) (v - warm$Q %*% crossprod(warm$K, v)) / sys$alpha else
    function(v) (v - warm$K %*% crossprod(warm$Q, v)) / sys$alpha
  norm.b <- .np_iv_mf_norm(b)
  active <- which(norm.b > 0)
  answer <- matrix(0, nrow(b), ncol(b))
  accepted <- norm.b == 0
  if (length(active)) {
    x <- step(b[,active,drop=FALSE])
    last <- rep(Inf, length(active))
    size <- sys$alpha + sys$left$size * sys$right$size
    for (i in 0:12) {
      if (any(!is.finite(x))) break
      r <- b[,active,drop=FALSE] - full(x)
      relative <- .np_iv_mf_norm(r) / norm.b[active]
      done <- is.finite(relative) & relative <= 1e-13 &
        size * .np_iv_mf_norm(x) * .Machine$double.eps <= 1e-6 * norm.b[active]
      if (any(done)) {
        answer[,active[done]] <- x[,done,drop=FALSE]
        accepted[active[done]] <- TRUE
      }
      # A stagnant or nonfinite direction returns to ordinary GMRES.
      keep <- which(is.finite(relative) & relative > 1e-13 & relative < .8 * last)
      if (i == 12L || !length(keep)) break
      if (length(keep) < length(active)) {
        active <- active[keep]
        r <- r[,keep,drop=FALSE]
        x <- x[,keep,drop=FALSE]
        if (i) {
          previous <- previous[,keep,drop=FALSE]
          old <- old[,keep,drop=FALSE]
        }
      }
      last <- relative[keep]
      next.x <- x + step(r)
      if (i) {
        d <- r - previous
        mixing <- colSums(r*d) / pmax(.Machine$double.xmin, colSums(d*d))
        mixing <- pmin(1, pmax(-1, mixing))
        x <- next.x - t(t(next.x - old) * mixing)
      } else x <- next.x
      previous <- r
      old <- next.x
    }
  }
  list(x=answer, accepted=accepted)
}

.np_iv_mf_solve <- function(sys, rhs, transpose=FALSE) {
  a <- sys$alpha
  b <- .np_iv_rhs(rhs,sys$left$n)
  # Scale each column before testing convergence, including tiny RHS.
  scale <- apply(abs(b),2L,max)
  scale[scale==0] <- 1
  b <- t(t(b)/scale)
  limit <- 1e-11*.np_iv_mf_norm(b)
  full <- function(v) {
    if (transpose)
      a*v + .np_iv_mf_apply(sys$right,.np_iv_mf_apply(sys$left,v,TRUE,TRUE),TRUE,TRUE)
    else a*v + .np_iv_mf_apply(sys$left,.np_iv_mf_apply(sys$right,v,FALSE,TRUE),FALSE,TRUE)
  }
  x <- matrix(0,nrow(b),ncol(b))
  check <- seq_len(ncol(b))
  if (!is.null(sys$K)) {
    times <- function(L,v) {
      if (transpose) sys$Q %*% crossprod(L,v) else L %*% crossprod(sys$Q,v)
    }
    refine <- function(v) (v - times(sys$K,v))/a
    x <- refine(b)
    r <- b - (a*x + times(sys$U,x))
    x <- x + refine(r)
    r <- b - (a*x + times(sys$U,x))
    bound <- .np_iv_mf_norm(r) + sys$error*.np_iv_mf_norm(x)
    sensitive <- sys$loss > 1e-8
    check <- which(!is.finite(bound) | bound > limit/2 | sensitive)
    if (length(check)) {
      z <- x[,check,drop=FALSE]
      r <- b[,check,drop=FALSE] - full(z)
      need <- sensitive | .np_iv_mf_norm(r) > limit[check]/2
      check <- check[need]
      if (length(check)) {
        z <- z[,need,drop=FALSE] + refine(r[,need,drop=FALSE])
        x[,check] <- z
        r <- b[,check,drop=FALSE] - full(z)
        check <- check[.np_iv_mf_norm(r)>limit[check]]
      }
    }
  } else if (!is.null(sys$warm)) {
    accepted <- logical(ncol(b))
    for (j in .np_iv_chunks(check, .np_iv_mf_width(nrow(b)))) {
      result <- .np_iv_mf_correct(sys, b[,j,drop=FALSE], transpose, full)
      x[,j] <- result$x
      accepted[j] <- result$accepted
    }
    check <- which(!accepted)
  }
  # For unresolved directions iterate on the original, unprojected rows.
  if (length(check)>1L && isTRUE(sys[["stream.columns"]])) {
    # Bound the additional Krylov workspaces to 2^20 basis elements.
    batch <- min(16L,floor(1048576/(41*as.double(nrow(b)))))
    if (batch>=2L) {
      positive <- check[limit[check]>0]
      if (length(positive)>=2L) {
        for (i in .np_iv_chunks(positive,batch))
          x[,i] <- .np_iv_ad_krylov(sys,b[,i,drop=FALSE],limit[i]/4,transpose)
        check <- integer()
      }
    }
  }
  for (j in check) {
    if (!limit[j]) next
    x[,j] <- .np_iv_plot_solve(function(v) drop(full(v)), b[,j],
                                target=limit[j]/4, cycles=8L, shift=a)
  }
  # Reject excessive observed amplification. This directional screen
  # cannot estimate the condition of components unexcited by the RHS.
  size <- a + sys$left$size * sys$right$size
  if (any(size*.np_iv_mf_norm(x)*.Machine$double.eps > 1e-6*.np_iv_mf_norm(b)))
    stop("matrix-free Tikhonov has excessive solution amplification at alpha=",
         format(a,digits=17),call.=FALSE)
  out <- t(t(x)*scale)
  if (any(!is.finite(out)) || any(limit>0 & colSums(abs(out))==0))
    stop("matrix-free Tikhonov solution is outside numeric range",call.=FALSE)
  out
}

.np_iv_mf_objective <- function(alpha, CZ, CY, Cr.r, r, cholesky=FALSE) {
  system <- .np_iv_mf_system(CY,CZ,alpha)
  x <- .np_iv_mf_solve(system,Cr.r)
  y <- .np_iv_mf_solve(system,x)
  sum((.np_iv_mf_apply(CZ,x+alpha*y) - r)^2)/alpha
}

.np_iv_mf_weights <- function(target, system, initial) {
  out <- matrix(0,target$m,target$n)
  for (i in .np_iv_chunks(seq_len(target$m),.np_iv_mf_width(target$n))) {
    z <- .np_iv_mf_solve(system,t(target$rows(i)),TRUE)
    out[i,] <- t(initial(z,TRUE))
  }
  out
}

.np_iv_mf_operator <- function(s,z,w,e,order,variable) {
  path <- s$path
  p <- s$smoothing$degree
  owner <- if (.np_iv_ranked(s)) .np_iv_rank_owner(p)
  stage <- function(x,h,at=NULL,g=0L)
    do.call(.np_iv_mf_stage,c(list(mydata.train=x,mydata.eval=at,bws=h,
                                  p=p,deriv=g,deriv.index=variable,.iv.owner=owner),s$dots))
  system <- .np_iv_mf_system(stage(w,path$bw.E.phi.w),
                              stage(z,path$bw.E.E.phi.w.z),path$alpha.iter)
  target <- stage(z,path$bw.E.E.phi.w.z,e,order)
  initial <- if (!is.null(owner)) owner$stage(w,w,path$bw.E.y.w,0L,list(remaining=0L)) else
    .np_iv_glp_stage(w,w,path$bw.E.y.w,p,0L,1L,s$dots,list(remaining=0L))
  apply.block <- function(b,reverse) {
    if (!reverse) return(.np_iv_mf_apply(target,.np_iv_mf_solve(system,initial(b))))
    initial(.np_iv_mf_solve(system,.np_iv_mf_apply(target,b,TRUE),TRUE),TRUE)
  }
  run <- function(rhs,reverse) {
    b <- .np_iv_rhs(rhs,if (reverse) target$m else target$n)
    if (ncol(b)<=128L) {
      out <- apply.block(b,reverse)
    } else {
      out <- matrix(0,if (reverse) target$n else target$m,ncol(b))
      for (i in .np_iv_chunks(seq_len(ncol(b)),128L))
        out[,i] <- apply.block(b[,i,drop=FALSE],reverse)
    }
    out
  }
  list(apply=function(rhs) run(rhs,FALSE),transpose=function(rhs) run(rhs,TRUE))
}

# Differentiate the fixed system (alpha I + W Z) a = S y. As in the QR
# implementation, training inference partitions donors and plot inference
# partitions sites. Only the compact primal is shared with workers.
.np_iv_mf_primal <- function(s,train,system=NULL) {
  h <- s$path
  owner <- if (.np_iv_ranked(s)) .np_iv_rank_owner(s$smoothing$degree)
  stage <- function(x,bw)
    do.call(.np_iv_mf_stage,c(list(mydata.train=x,bws=bw,p=s$smoothing$degree,.iv.owner=owner),s$dots))
  w <- .np_iv_plot_columns(s$design$w,s$design$x)
  z <- .np_iv_plot_columns(s$design$z,s$design$x)
  if (is.null(system))
    system <- .np_iv_mf_system(stage(w,h$bw.E.phi.w),stage(z,h$bw.E.E.phi.w.z),h$alpha.iter)
  r <- train("w",h$bw.E.y.w)(as.numeric(s$response))[[1L]]
  a <- drop(.np_iv_mf_solve(system,r))
  list(system=system,a=a,phi=drop(.np_iv_mf_apply(system$right,a)))
}

.np_iv_mf_variance <- function(state,initial,W,Z,ops,y,cases,target) {
  total <- NULL
  # Donor columns reuse score stages. Keep their budget independent of
  # the kernel row panels to avoid extra complete passes over the sample.
  width <- max(1L, min(256L, length(y) %/% 2L))
  # Repeated-site operators reuse their score panel across donor blocks.
  # Spend less memory on simultaneous right hand sides in this case.
  if (isTRUE(attr(W,"repeated.sites",exact=TRUE)) &&
      isTRUE(attr(Z,"repeated.sites",exact=TRUE))) width <- min(width,64L)
  for (owned in .np_iv_chunks(cases,width)) {
    Jw <- initial(y,cases=owned)[[2L]]
    dZ <- Z(state$a,cases=owned)[[2L]]
    rhs <- Jw - W(state$phi,cases=owned,J=dZ)[[2L]]
    da <- .np_iv_mf_solve(state$system,rhs)
    part <- lapply(seq_along(ops),function(j)
      lapply(target[[j]],function(g) {
        pair <- ops[[j]](state$a,g,owned,da)
        list(value=pair[[1L]],variance=rowSums(pair[[2L]]^2))
      }))
    if (!is.null(total))
      for (j in seq_along(part)) for (k in seq_along(part[[j]]))
        part[[j]][[k]]$variance <- total[[j]][[k]]$variance + part[[j]][[k]]$variance
    total <- part
  }
  total
}

.np_iv_mf_evaluator <- function(s, train, eval, shared) {
  h <- s$path
  y <- as.numeric(s$response)
  if (is.null(shared)) shared <- .np_iv_mf_primal(s,train)
  initial <- train("w",h$bw.E.y.w)
  W <- train("w",h$bw.E.phi.w)
  Z <- train("z",h$bw.E.E.phi.w.z)
  evaluate <- function(at,gradient,training=FALSE,left=NULL,training.rows=NULL) {
    G <- .np_iv_pull(eval(at,h$bw.E.E.phi.w.z),shared$a,gradient,NROW(at),left)
    adj <- t(.np_iv_mf_solve(shared$system,t(G[[1L]]),TRUE))
    w <- W(shared$phi,left=adj)
    scores <- G[[2L]] + initial(y,left=adj)[[2L]] - w[[2L]] -
      Z(shared$a,left=w[[1L]])[[2L]]
    list(value=drop(G[[1L]] %*% shared$a),scores=scores)
  }
  attr(evaluate,"shared") <- shared
  attr(evaluate,"training") <- shared$phi
  evaluate
}
