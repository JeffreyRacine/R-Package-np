# Use the regression profile loss only where deleting one case leaves
# positive self-cell mass, and where the response moments resolve the
# residual. The within-cell sum of squares bounds both residual sums from
# below. For CVLS every residual is multiplied by B/(B-L) in [1,2].
.np_iv_profile_cv <- function(x,y,method,penalty) {
  n <- nrow(x)
  if (n<128L || !npUseCategoricalCompress(0L,ncol(x)) ||
      !all(vapply(x,is.factor,logical(1))) || anyNA(x) ||
      !is.numeric(y) || is.object(y) || length(y)!=n || any(!is.finite(y)))
    return(NULL)
  if (any(vapply(x,nlevels,integer(1))<2L)) return(NULL)
  group <- .np_plot_exact_row_groups(x)$index
  count <- tabulate(group)
  if (any(count<2L)) return(NULL)
  y <- as.numeric(y)
  size <- max(abs(y))
  if (size<=sqrt(.Machine$double.xmin) ||
      size>=sqrt(.Machine$double.xmax)/(as.double(n)^2)) return(NULL)
  # Screen for cancellation in the grouped second-moment formula.
  # Allow for n additions and reserve half the available digits.
  scaled <- y/size
  means <- drop(rowsum(scaled,group,reorder=FALSE))/count
  within <- sum((scaled-means[group])^2)
  if (!isTRUE(within > n*sqrt(.Machine$double.eps)*sum(scaled^2))) return(NULL)

  # Keep the bandwidth metadata with this one response and criterion.
  template <- NULL
  function(h) {
    if (any(h<=0)) return(penalty)
    if (is.null(template))
      template <<- npregbw(xdat=x,ydat=y,bws=h,regtype="lc",
                           bwmethod=method,bandwidth.compute=FALSE,
                           ukertype="liracine",okertype="liracine")
    bw <- template
    bw$bw[] <- h
    loss <- .np_iv_kernel_activity(n,
        .npregbw_eval_only(x,y,bw,invalid.penalty="dbmax",
                           localize=!isTRUE(.npRmpi_autodispatch_called_from_bcast()))$objective[1L])
    if (is.finite(loss) && loss<penalty) unname(loss) else penalty
  }
}

# Group only observed tuples. Keep each factor's levels and ordering for
# kernel evaluation, and keep individual donors for the response and SE.
.np_iv_joint_profiles <- function(w,z,p,dots) {
  if (p!=0L || !all(vapply(c(w,z),is.factor,logical(1))) ||
      !npUseCategoricalCompress(ncon=0L,ncat=ncol(w)+ncol(z)) ||
      !identical(sort(names(dots)),c("okertype","ukertype")) ||
      !identical(dots[["ukertype"]],"liracine") ||
      !identical(dots[["okertype"]],"liracine")) return(NULL)
  profiles <- function(x) {
    if (anyNA(x)) return(NULL)
    rows <- .np_plot_exact_row_groups(x)
    k <- length(rows$first)
    if (k<2L || k>32L || (k>3L && 2L*k>nrow(x))) return(NULL)
    list(index=rows$first,group=rows$index,count=tabulate(rows$index,k))
  }
  a <- profiles(w)
  if (is.null(a)) return(NULL)
  b <- profiles(z)
  if (is.null(b)) return(NULL)
  list(index=a$index,group=a$group,size=max(a$count),count=a$count,structural=b)
}

# Both normalized products preserve constants. Their one-norm is at
# least one and their inverse correction has norm at least 1/(1+alpha).
# Even the best triangle bound cannot certify alpha/(2+alpha) below
# the existing threshold. Avoid building profiles in that case.
.np_iv_joint_penalty <- function(alpha) {
  length(alpha)==1L && is.finite(alpha) && alpha>0 &&
    alpha/(2+alpha) >= .Machine$double.eps^0.25
}

# Exact repeated instrument rows. W = U V, with U the (implicit)
# observation-by-level membership matrix. Only the fixed path enters here.
.np_iv_profiles <- function(w, z, p, dots) {
  if (ncol(w)>1L || ncol(z)>1L) return(.np_iv_joint_profiles(w,z,p,dots))
  if (ncol(w)!=1L || ncol(z)!=1L || !p %in% 0:1) return(NULL)
  x <- w[[1L]]
  groups <- NULL
  if (!is.numeric(z[[1L]])) {
    zz <- z[[1L]]
    if (p!=0L || !is.factor(zz) || !is.factor(x) ||
        nlevels(zz)<2L || nlevels(zz)>32L) return(NULL)
    index <- match(seq_len(nlevels(zz)),as.integer(zz))
    if (anyNA(index) || anyNA(zz)) return(NULL)
    groups <- list(index=index,group=as.integer(zz),
                   count=tabulate(zz,nlevels(zz)))
  }
  if (is.factor(x)) {
    if (!npUseCategoricalCompress(ncon=0L,ncat=1L)) return(NULL)
    if (length(dots)) {
      if (!is.null(groups)) {
        if (!identical(dots,list(ukertype="liracine")) &&
            !identical(dots,list(ukertype="liracine",okertype="liracine")))
          return(NULL)
      } else if (is.ordered(x)) {
        if (!identical(dots,list(okertype="liracine"))) return(NULL)
      } else if (!identical(dots,list(ukertype="liracine")) &&
                 !identical(dots,list(ukertype="aitchisonaitken"))) return(NULL)
    }
    k <- nlevels(x)
    g <- as.integer(x)
  } else {
    # Never bin distinct observations. Only exact ties in a scalar
    # local-constant Gaussian design can take this path.
    if (p!=0L || length(dots) || !is.numeric(x) || is.object(x) ||
        !anyDuplicated(x) || any(!is.finite(x))) return(NULL)
    levels <- unique(x)
    k <- length(levels)
    g <- match(x,levels)
  }
  if (k<2L || k>32L || (k>3L && k*2L>length(g))) return(NULL)
  index <- match(seq_len(k),g)
  if (anyNA(index) || anyNA(g)) return(NULL)
  list(group=g, index=index, size=max(tabulate(g,k)),structural=groups)
}

.np_iv_collapse <- function(B, profiles) {
  unname(t(rowsum(t(B),profiles$group,reorder=TRUE)))
}

# Bound both full-space inverse norms, including directions outside span(U).
# (alpha I + UVZ)^-1 = (I - U D^-1 V Z)/alpha, D = alpha I + V Z U.
# Reversing the two smoothers replaces U by ZU and VZ by V.
.np_iv_profile_system <- function(profiles, V, R, norm.z, alpha) {
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0) return(NULL)
  D <- V %*% R
  diag(D) <- diag(D)+alpha
  if (any(!is.finite(D))) return(NULL)
  threshold <- .Machine$double.eps^0.25
  if (!isTRUE(rcond(D) >= threshold)) return(NULL)
  if (!is.null(profiles[["count"]])) {
    # For either product A B use column masses of A = U or ZU.
    # Bound ||A B||_1 and ||A D^-1 B||_1 separately. B is VZ
    # in the first case and V in the second. No full matrix is formed.
    column <- rbind(profiles[["count"]],colSums(abs(R)))
    factor <- c(norm.z,1)
    mass <- function(weights) factor * apply(weights %*% abs(V),1L,max)
    direct <- mass(column)
    correction <- mass(column %*% abs(solve(D)))
    reciprocal <- min(alpha / ((alpha + direct) * (1 + correction)))
  } else {
    bound <- profiles$size * norm(V,"1") * norm.z
    reciprocal <- alpha / ((alpha + bound) * (1 + bound * norm(solve(D),"1")))
  }
  if (!is.finite(reciprocal) || reciprocal < threshold) return(NULL)
  D
}

.np_iv_profile_rows <- function(z, at, h, p, dots, profiles, derivative=0L,
                                measure=FALSE) {
  g <- profiles$structural
  if (!is.null(g) && identical(at,z)) {
    B <- do.call(.np_iv_tikh_rows,c(list(mydata.train=z,
      mydata.eval=z[g$index,,drop=FALSE],bws=h,p=0L),dots))
    R <- .np_iv_collapse(B,profiles)[g$group,,drop=FALSE]
    if (measure) return(list(R=R,norm=max(colSums(abs(B)*g$count))))
    return(R)
  }
  R <- matrix(0,nrow(at),length(profiles$index))
  if (measure) mass <- numeric(nrow(z))
  for (i in .np_iv_chunks(seq_len(nrow(at)),128L)) {
    B <- do.call(.np_iv_tikh_rows,c(list(mydata.train=z,mydata.eval=at[i,,drop=FALSE],
                                         bws=h,p=p,deriv=derivative),dots))
    R[i,] <- .np_iv_collapse(B,profiles)
    if (measure) mass <- mass + colSums(abs(B))
  }
  if (measure) list(R=R,norm=max(mass)) else R
}

.np_iv_profile_pair <- function(w,z,p,dots,profiles,hw,hz,alpha) {
  if (length(hw)!=ncol(w) || length(hz)!=ncol(z) ||
      !isTRUE(all(hw>0 & hw<1)) || !isTRUE(all(hz>0))) return(NULL)
  V <- do.call(.np_iv_tikh_rows,c(list(mydata.train=w,
    mydata.eval=w[profiles$index,,drop=FALSE],bws=hw,p=0L),dots))
  Z <- .np_iv_profile_rows(z,z,hz,p,dots,profiles,measure=TRUE)
  D <- .np_iv_profile_system(profiles,V,Z$R,Z$norm,alpha)
  if (!is.null(D)) list(V=V,R=Z$R,D=D)
}

.np_iv_profile_fit <- function(w,z,p,dots,h,iterate) {
  cycles <- h[["cycles"]]
  cycle <- if (is.null(cycles)) h else cycles[[1L]]
  if ((ncol(w)>1L || ncol(z)>1L) &&
      (!.np_iv_joint_penalty(h$alpha) ||
       (iterate && !.np_iv_joint_penalty(cycle$alpha.iter)))) return(NULL)
  profiles <- .np_iv_profiles(w,z,p,dots)
  if (is.null(profiles)) return(NULL)
  # The stored final system is reusable only for identical cycles.
  if (length(cycles)>1L && !all(vapply(cycles,identical,logical(1),cycle)))
    return(NULL)
  first <- .np_iv_profile_pair(w,z,p,dots,profiles,h$bw.E.y.w,h$bw.E.E.y.w.z,h$alpha)
  if (is.null(first)) return(NULL)
  last <- .np_iv_profile_pair(w,z,p,dots,profiles,cycle$bw.E.phi.w,
    cycle$bw.E.E.phi.w.z,if (iterate) cycle$alpha.iter else h$alpha)
  if (is.null(last)) return(NULL)
  list(profiles=profiles,first=first,last=last)
}

.np_iv_profile_operator <- function(s,z,w,e,order,cache) {
  path <- s$path
  p <- s$smoothing$degree
  if ((ncol(w)>1L || ncol(z)>1L) &&
      !.np_iv_joint_penalty(path$alpha.iter)) return(NULL)
  profiles <- .np_iv_profiles(w,z,p,s$dots)
  if (is.null(profiles)) return(NULL)
  pair <- .np_iv_profile_pair(w,z,p,s$dots,profiles,path$bw.E.phi.w,
                              path$bw.E.E.phi.w.z,path$alpha.iter)
  if (is.null(pair)) return(NULL)
  target <- .np_iv_profile_rows(z,e,path$bw.E.E.phi.w.z,p,s$dots,profiles,order)
  T <- t(solve(t(pair$D),t(target)))
  initial <- .np_iv_glp_stage(w,w[profiles$index,,drop=FALSE],path$bw.E.y.w,
                              p,0L,1L,s$dots,cache)
  n <- nrow(w)
  m <- nrow(e)
  rm(pair,target)
  list(apply=function(rhs) T %*% initial(.np_iv_rhs(rhs,n)),
       transpose=function(rhs) initial(unname(crossprod(T,.np_iv_rhs(rhs,m))),TRUE))
}

.np_iv_profile_stage <- function(s,x,at,h) {
  p <- s$smoothing$degree
  if (!length(s$dots) && is.numeric(x[[1L]]))
    return(.np_iv_if_stage(x[[1L]],at[[1L]],h,p))
  .np_iv_if_poly_stage(x,at,h,p,s$dots)
}

# Compact primal for both inference owners. A packet contains plain numeric
# data, so MPI can send one factorization without shipping stage closures.
.np_iv_profile_primal <- function(s) {
  if (!is.null(s$design$x) && (s$smoothing$degree!=0L ||
      !.np_iv_joint_penalty(s$path$alpha.iter))) return(NULL)
  w <- .np_iv_plot_columns(s$design$w,s$design$x)
  z <- .np_iv_plot_columns(s$design$z,s$design$x)
  h <- s$path
  p <- s$smoothing$degree
  a <- .np_iv_profiles(w,z,p,s$dots)
  if (is.null(a) || (!is.null(a[["count"]]) &&
                    !.np_iv_joint_penalty(h$alpha.iter))) return(NULL)
  # Match the unsimplified inference kernel, including its failure mode.
  if (is.factor(w[[1L]]) && !is.ordered(w[[1L]]) && !length(s$dots))
    return(NULL)
  wk <- w[a$index,,drop=FALSE]
  V <- .np_iv_profile_stage(s,w,wk,h$bw.E.phi.w)$level
  S <- .np_iv_profile_stage(s,w,wk,h$bw.E.y.w)$level
  R <- matrix(0,nrow(z),length(a$index))
  mass <- numeric(nrow(z))
  g <- a$structural
  # A local-constant row B contributes B[j,i] * (r[i] - R[j,] theta).
  # Accumulate V B and V diag(R[,b]) B while B is resident. With at
  # most four groups this packet contains at most 20 rows per observation.
  # Each case owner contracts only its own columns after solving for theta.
  k <- nrow(V)
  moments <- if (p==0L && is.null(g) && k<=4L &&
                 !identical(getOption("matprod"),"internal"))
    matrix(0,k*(k+1L),nrow(z))
  if (!is.null(g)) {
    B <- .np_iv_profile_stage(s,z,z[g$index,,drop=FALSE],h$bw.E.E.phi.w.z)$level
    R <- .np_iv_collapse(B,a)[g$group,,drop=FALSE]
    mass <- colSums(abs(B)*g$count)
  } else for (i in .np_iv_chunks(seq_len(nrow(z)),128L)) {
    B <- .np_iv_profile_stage(s,z,z[i,,drop=FALSE],h$bw.E.E.phi.w.z)$level
    R[i,] <- .np_iv_collapse(B,a)
    if (!is.null(moments)) {
      block <- V[,i,drop=FALSE]
      coeff <- rbind(block,do.call(rbind,lapply(seq_len(k),function(b)
        sweep(block,2L,R[i,b],"*",check.margin=FALSE))))
      moments <- moments + coeff %*% B
    }
    mass <- mass + colSums(abs(B))
  }
  D <- .np_iv_profile_system(a,V,R,max(mass),h$alpha.iter)
  if (is.null(D)) return(NULL)
  theta <- drop(solve(D,S %*% as.numeric(s$response)))
  list(profiles=a,V=V,S=S,D=D,theta=theta,phi=drop(R %*% theta),moments=moments)
}

# Differentiate D theta = S y. Donor columns remain individual cases even
# though the fitted instrument rows agree within each profile.
.np_iv_profile_influence <- function(s, shared, cases, fit=NULL) {
  z <- .np_iv_plot_columns(s$design$z,s$design$x)
  n <- nrow(z)
  a <- shared$profiles
  theta <- shared$theta
  r <- theta[a$group]
  stage <- function(at) .np_iv_profile_stage(s,z,at,s$path$bw.E.E.phi.w.z)
  if (is.null(shared$dtheta)) {
    instrument <- function(B, v)
      B[,cases,drop=FALSE] * (rep(v[cases],each=nrow(B)) - drop(B %*% v))
    rhs <- instrument(shared$S,as.numeric(s$response)) - instrument(shared$V,shared$phi)
    if (!is.null(shared$moments)) {
      k <- length(theta)
      rows <- seq_len(k)
      change <- shared$moments[rows,cases,drop=FALSE] * rep(r[cases],each=k)
      for (b in rows)
        change <- change - theta[b] * shared$moments[b*k+rows,cases,drop=FALSE]
      rhs <- rhs - change
    } else if (!is.null(a$structural)) {
      op <- stage(z[a$structural$index,,drop=FALSE])
      rhs <- rhs - .np_iv_collapse(shared$V,a$structural) %*% op$score(r,FALSE,cases)
    } else for (i in .np_iv_chunks(seq_len(n),128L)) {
      op <- stage(z[i,,drop=FALSE])
      rhs <- rhs - shared$V[,i,drop=FALSE] %*% op$score(r,FALSE,cases)
    }
    shared$dtheta <- solve(shared$D,rhs)
  }
  project <- function(op,g) {
    target <- .np_iv_collapse(if (g) op$rows(g) else op$level,a)
    list(value=drop(target %*% theta),
         scores=op$score(r,g,cases) + target %*% shared$dtheta)
  }
  if (!is.null(fit)) {
    out <- list()
    grids <- list(phi=z)
    if (!is.null(s$grid$zeval) || !is.null(s$grid$xeval))
      grids$phi.eval <- .np_iv_plot_columns(
        if (is.null(s$grid$zeval)) s$design$z else s$grid$zeval,
        if (is.null(s$grid$xeval)) s$design$x else s$grid$xeval)
    for (field in names(grids)) {
      at <- grids[[field]]
      slope <- if (field=="phi") "phi.deriv.1" else "phi.deriv.eval.1"
      fields <- c(field,if (!is.null(fit[[slope]])) slope)
      values <- variances <- matrix(0,nrow(at),length(fields))
      if (!is.null(a$structural) && field=="phi") {
        item <- project(stage(z[a$structural$index,,drop=FALSE]),0L)
        values[,1L] <- item$value[a$structural$group]
        variances[,1L] <- rowSums(item$scores^2)[a$structural$group]
      } else for (i in .np_iv_chunks(seq_len(nrow(at)),128L)) {
        op <- stage(at[i,,drop=FALSE])
        for (j in seq_along(fields)) {
          item <- project(op,j-1L)
          values[i,j] <- item$value
          variances[i,j] <- rowSums(item$scores^2)
        }
      }
      for (j in seq_along(fields)) {
        ref <- fit[[fields[j]]]
        if (!.np_iv_if_match(values[,j],ref)) {
          if (j>1L) next
          stop("IV influence calculation could not reproduce the fitted level",call.=FALSE)
        }
        v <- variances[,j]
        if (any(!is.finite(v))) stop("IV case contributions are nonfinite",call.=FALSE)
        if (j==1L) attributes(v) <- attributes(ref) else
          v <- matrix(v,ncol=1L,dimnames=dimnames(as.matrix(ref)))
        out[[fields[j]]] <- v
      }
    }
    return(out)
  }
  evaluate <- function(at,gradient,training=FALSE,left=NULL,training.rows=NULL) {
    at <- as.data.frame(at)
    m <- if (is.null(left)) nrow(at) else nrow(left)
    value <- numeric(m)
    scores <- matrix(0,m,n)
    for (i in .np_iv_chunks(seq_len(nrow(at)),128L)) {
      item <- project(stage(at[i,,drop=FALSE]),gradient)
      if (is.null(left)) {
        value[i] <- item$value
        scores[i,] <- item$scores
      } else {
        value <- value + drop(left[,i,drop=FALSE] %*% item$value)
        scores <- scores + left[,i,drop=FALSE] %*% item$scores
      }
    }
    list(value=value,scores=scores)
  }
  attr(evaluate,"shared") <- shared
  attr(evaluate,"training") <- shared$phi
  evaluate
}
