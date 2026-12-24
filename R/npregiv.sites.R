# Keys are local to one typed design. Only codes are combined. In particular
# no printable representation or tolerance is used to compare two doubles.
.np_iv_site_map <- function(at,n) {
  m <- nrow(at)
  if (m<2L || anyNA(at)) return(NULL)
  limit <- m-1L
  if (.np_profile_enabled()) {
    part <- .np_exact_profiles(at, limit)
    if (is.list(part)) return(list(first=part$first, index=part$id))
    if (identical(part, "limit")) return(NULL)
    # Keep the incumbent representation for other supported input classes.
  }
  index <- rep.int(1L,m)
  for (x in at) {
    if (is.factor(x)) x <- as.integer(x)
    if (!is.numeric(x) || is.object(x) || !is.null(dim(x))) return(NULL)
    ix <- match(x,unique(x))
    if (max(ix)>limit) return(NULL)
    # Use radix ordering when a mixed-radix key could lose a bit.
    if (as.double(max(index))*max(ix)>2^53) {
      o <- order(index,ix,method="radix")
      group <- integer(m)
      group[o] <- cumsum(c(TRUE,diff(index[o])!=0L | diff(ix[o])!=0L))
      index <- match(group,unique(group))
      if (max(index)>limit) return(NULL)
      next
    }
    pair <- (as.double(index)-1)*max(ix)+ix
    levels <- unique(pair)
    if (length(levels)>limit) return(NULL)
    index <- match(pair,levels)
  }
  list(first=which(!duplicated(index)),index=index)
}

# Keep the stage owner and its full training-grid normal equations. Cache
# only requested response rows, retaining n columns in their original order.
.np_iv_site_rows <- function(n,map,rows) {
  i <- map$first
  # The storage allowance affects persistence only, never the partition.
  if (as.double(n)*length(i)>1048576) {
    force(rows)
    select <- function(j) {
      g <- map$index[j]
      levels <- unique(g)
      rows(i[levels])[match(g,levels),,drop=FALSE]
    }
    return(list(n=n,m=length(map$index),sites=map,rows=select,
      tiles=.np_iv_chunks(seq_along(i),.np_iv_mf_width(n))))
  }
  b <- matrix(0,length(i),n)
  for (a in .np_iv_chunks(seq_along(i),.np_iv_mf_width(n)))
    b[a,] <- rows(i[a])
  list(n=n,m=length(map$index),sites=map,
       rows=function(j) b[map$index[j],,drop=FALSE])
}

# Compute all local coefficients for the *same* input sequence once per
# rank. The score of donor i still uses its own v_i, design and kernel
# weight. No response or case derivative is averaged within a profile.
.np_iv_site_coefficients <- function(b,v) {
  X <- b$X
  m <- nrow(b$level)
  if (is.null(X)) {
    X <- matrix(1,nrow(v),1L)
    beta <- array(b$level%*%v,c(m,1L,ncol(v)))
  } else {
    beta <- array(0,c(m,ncol(X),ncol(v)))
    for (i in seq_len(m)) {
      beta[i,,] <- b$inverse[[i]] %*% crossprod(X*b$weights[i,],v)
      if (i%%16L==0L) .np_iv_hat_pulse()
    }
  }
  function(cases) {
    H <- b$level[,cases,drop=FALSE]
    D <- X[cases,,drop=FALSE]
    vals <- v[cases,,drop=FALSE]
    function(t) {
      B <- matrix(beta[,,t],m,ncol(X))
      H*(rep(vals[,t],each=m)-tcrossprod(B,D))
    }
  }
}

# A restricted action on an input constant on each source site. Use
# exactly the same certified representation as the original operator.
.np_iv_site_matrix <- function(H,src) {
  i <- H$sites$first
  if (!is.null(H$L) && H$error<=1e-14*H$size)
    return(tcrossprod(H$L[i,,drop=FALSE],rowsum(H$Q,src$index,reorder=FALSE)))
  t(rowsum(t(H$rows(i)),src$index,reorder=FALSE))
}

# LF scores at repeated evaluation sites. Expand the k selected checkpoints
# before the ordinary 32-donor reduction, preserving every target's mass.
.np_iv_site_plan <- function(o,path) {
  z <- o$C$sites
  w <- o$A$sites
  if (o$d || path$tk || is.null(z) || is.null(w) ||
      is.null(o$C$geometry) || is.null(o$A$geometry)) return(NULL)
  n <- o$n
  steps <- max(path$param)
  if ((steps+1)*(2*as.double(n)+length(w$first)+length(z$first))>4194304)
    return(NULL)
  a <- o$A$geometry()
  c0 <- o$C$geometry()
  slots <- function(b) nrow(b$level)*as.double(max(1L,NCOL(b$X)))
  if ((steps+1)*(2*as.double(n)+slots(a)+slots(c0))>4194304) return(NULL)
  inp <- path$inputs
  forward <- .np_iv_site_matrix(o$A,z)
  reverse <- .np_iv_site_matrix(o$C,w)
  B <- o$joint
  joint <- if (!is.null(B) && B$error<=1e-14*o$AJ$size*o$C$size)
    tcrossprod(B$U[w$first,,drop=FALSE],rowsum(B$Q,w$index,reorder=FALSE))
  u <- inp$m*0
  cq <- u
  if (!is.null(B)) innovation <- .np_iv_ad_action(o$C,inp$r)
  U <- matrix(0,n,steps+1L)
  R <- matrix(0,n,steps)
  for (i in seq_len(steps)) {
    if (is.null(B)) cq <- .np_iv_ad_action(o$C,u)
    q <- inp$m+cq
    R[,i] <- if (o$matched) inp$y-q else q
    if (!is.null(B))
      cq <- cq+path$step*(innovation-B$CL%*%crossprod(o$AJ$Q,cq))
    u <- u+path$step*(inp$r-.np_iv_ad_product(o,u))
    U[,i+1L] <- u
    if (!is.null(B) && i %in% path$param &&
        !isTRUE(max(abs(inp$m+cq-path$states[[match(i,path$param)]]$q))<=
                1e-8*(1+max(abs(path$states[[match(i,path$param)]]$q)))))
      stop("Projected LF updates disagree with the selected path")
    if (i%%16L==0L) .np_iv_hat_pulse()
  }
  A <- .np_iv_site_coefficients(a,R)
  C <- .np_iv_site_coefficients(c0,U)
  function(da,dc,dm,cases) {
    dA <- A(cases)
    dC <- C(cases)
    if (!o$matched) ds <- o$S$panel(cases)(drop(inp$y))[w$first,,drop=FALSE]
    pilot <- dm[z$first,,drop=FALSE]
    du <- matrix(0,length(w$first),length(cases))
    out <- vector("list",length(path$param))
    last <- 0L
    for (j in seq_along(path$param)) {
      for (t in seq_len(path$param[j]-last)) {
        i <- last+t
        partial <- if (o$matched) dA(i) else ds-dA(i)
        product <- if (is.null(joint)) forward%*%(reverse%*%du) else joint%*%du
        du <- du+path$step*((partial-forward%*%(pilot+dC(i)))-product)
        if (t%%16L==0L) .np_iv_hat_pulse()
      }
      last <- path$param[j]
      out[[j]] <- (pilot+dC(last+1L)+reverse%*%du)[z$index,,drop=FALSE]
    }
    out
  }
}
