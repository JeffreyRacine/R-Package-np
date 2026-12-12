# D computes a normalized adjacent interpolation error. The projection is
# carried out in weighted difference space, independently for each row.
.np_index_wild_difference <- function(x,y,L) {
 n<-length(x)
 o<-order(x,method="radix");z<-x[o];y<-y[o]
 j<-seq_len(n);i<-j[-c(1L,n)]
 q<-(z[i+1L]-z[i])/(z[i+1L]-z[i-1L]);q[!is.finite(q)]<-.5
 a<-c(0,-q,-1);b<-c(-1,q-1,0)
 c0<-1/sqrt(1+a^2+b^2)
 a<-a*c0;b<-b*c0
 D<-function(y)a*(c(0,y[-n])-y)+b*(c(y[-1],0)-y)
 Dt<-function(y)c0*y+c((a*y)[-1],0)+c(0,(b*y)[-n])
 d<-D(y)
 k<-ceiling(sqrt(n))
 last<-function(j)1L+ifelse(j<1,0L,ifelse(j>=n-k+1L,n,j+k%/%2L))
 hi<-last(j);lo<-last(j-k)
 j1<-j[-n];j2<-j[-c(n-1L,n)]
 lag1<-(c0[j1]*a[j1+1L]+b[j1]*c0[j1+1L])^2
 lag2<-(b[j2]*a[j2+2L])^2
 # Batched version of the projection in the original n by m orientation.
 if (length(L) <= 32768L) {
    l <- t(L[, o, drop = FALSE])
    l2 <- l*l
    v <- rbind(0, matrixStats::colCumsums(l2, useNames = FALSE))
    w <- (v[hi, , drop = FALSE] - v[lo, , drop = FALSE])/k
    tr <- colSums(w)
    stopifnot(all(tr > 0), all(w >= 0))
    tr2 <- colSums(w*w) + 2*(colSums(lag1*w[j1, , drop = FALSE]*w[-1L, , drop = FALSE]) +
                              colSums(lag2*w[j2, , drop = FALSE]*w[-(1:2), , drop = FALSE]))
    diff.rows <- function(v) {
       a*(rbind(0,v[-n, , drop = FALSE])-v) +
         b*(rbind(v[-1L, , drop = FALSE],0)-v)
    }
    scale.cols <- function(v, s) v * rep(s, each = n)
    v <- diff.rows(l)
    norm <- sqrt(colSums(w*v^2))
    norm[norm == 0] <- 1
    e <- v/rep(norm, each = n)
    we <- w*e
    r <- d - scale.cols(e, colSums(we*d))
    g <- c0*we + rbind((a*we)[-1L, , drop = FALSE],0) +
                 rbind(0,(b*we)[-n, , drop = FALSE])
    removed <- colSums(g*g)
    t <- tr - removed
    t2 <- tr2 - 2*colSums(w*diff.rows(g)^2) + removed^2
    if (any(!is.finite(t) | t < 1e-10*tr | t2 < 1e-10*tr2))
      stop("unresolved rank")
    norms <- colSums(l2)
    return(rbind(trace=t, trace2=t2, df=t*t/t2, variance=norms*colSums(w*r*r)/t,
                 reduction=removed/tr, leverage=matrixStats::colMaxs(l2, useNames=FALSE)/norms))
 }
 vapply(seq_len(nrow(L)),function(ix){
   l<-L[ix,o]
   u<-c(0,cumsum(l*l))
   w<-(u[hi]-u[lo])/k
   tr<-sum(w);tr2<-sum(w^2)+2*(sum(lag1*w[j1]*w[j1+1L])+sum(lag2*w[j2]*w[j2+2L]))
   contrast<-D(l)
   norm<-sqrt(sum(w*contrast^2))
   stopifnot(tr>0,all(w>=0))
   if(norm>0){
     e<-contrast/norm
     r<-d-e*sum(w*e*d)
     g<-Dt(w*e)
     drop<-sum(g*g)
     t<-tr-drop
     t2<-tr2-2*sum(w*D(g)^2)+drop^2
   }else{r<-d;t<-tr;t2<-tr2;drop<-0}
   if(!is.finite(t)||t<1e-10*tr||t2<1e-10*tr2)stop("unresolved rank")
   c(trace=t,trace2=t2,df=t^2/t2,variance=sum(l^2)*sum(w*r*r)/t,
     reduction=drop/tr,leverage=max(l^2)/sum(l^2))
 },numeric(6))
}


# Supplied-direction correction. L reproduces extra polynomial moments
# by removing the estimated A-weighted discrepancy at the pilot scale.
.np_index_wild_rows <- function(A, x, at, h, d) {
  n <- length(x)
  b <- h * n^(.2 - 1/(7 + 2*d))
  unit <- min(stats::sd(x), h)
  if (!is.finite(unit) || unit <= 0) return(NULL)
  degree <- 2L + d
  a <- numeric(degree + 1L)
  a[1L + d] <- unit^(-d)
  if (length(A) <= 32768L && length(at) > 0L) {
    # Each column holds one site's weighted moments. Use the unbatched
    # solve below on ambiguous inputs or if the certificate fails.
    X <- outer(x, at, "-")
    u <- X / unit
    U <- u*u
    W <- exp(-.5*(X/b)^2)
    cs <- function(q) .colSums(q,n,length(at))
    w2 <- W*U
    w4 <- w2*U
    p0 <- cs(W)
    m1 <- cs(W*u)
    m2 <- cs(w2)
    m3 <- cs(w2*u)
    m4 <- cs(w4)
    a10 <- m1/p0
    a20 <- m2/p0
    p1 <- m2-a10*m1
    a21 <- (m3-a20*m1)/p1
    p2 <- m4-a20*m2-a21*a21*p1
    c20 <- a21*a10-a20
    tr <- p0+m2+m4
    inv <- 1/p0 + (1+a10*a10)/p1 + (1+a21*a21+c20*c20)/p2
    ok <- p0>0 & p1>0 & p2>0
    if (d == 1L) {
      m5 <- cs(w4*u)
      m6 <- cs(w4*U)
      a30 <- m3/p0
      a31 <- (m4-a30*m1)/p1
      a32 <- (m5-a30*m2-a31*a21*p1)/p2
      p3 <- m6-a30*m3-a31*a31*p1-a32*a32*p2
      tr <- tr + m6
      inv <- inv + (1+a32*a32+(a32*a21-a31)^2+(a31*a10-a30-a32*c20)^2)/p3
      ok <- ok & p3>0
    }
    if (isTRUE(all(ok & is.finite(inv*tr) & inv*tr*(degree+1L) < 1e6))) {
      R <- t(A)
      z0 <- a[1L]-cs(R)
      z1 <- a[2L]-cs(R*u)-a10*z0
      z2 <- -cs(R*U)-a20*z0-a21*z1
      by.site <- function(x) rep(x,each=n)
      if (d == 1L) {
        z3 <- (-cs(R*(u*U))-a30*z0-a31*z1-a32*z2)/p3
        z2 <- z2/p2-a32*z3
        z1 <- z1/p1-a21*z2-a31*z3
        z0 <- z0/p0-a10*z1-a20*z2-a30*z3
        high <- by.site(z2) + u*by.site(z3)
      } else {
        z2 <- z2/p2
        z1 <- z1/p1-a21*z2
        z0 <- z0/p0-a10*z1-a20*z2
        high <- by.site(z2)
      }
      B <- R + W*(by.site(z0) + u*(by.site(z1)+u*high))
      err <- c(cs(B)-a[1L],cs(B*u)-a[2L],cs(B*U),if (d == 1L) cs(B*(u*U)))
      if (isTRUE(max(abs(err)) <= 1e-11 * max(1,abs(a)))) return(t(B))
    }
  }
  for (j in seq_along(at)) {
    u <- (x - at[j])/unit
    V <- cbind(1, u, u*u)
    if (d == 1L) V <- cbind(V, u*u*u)
    W <- exp(-.5 * ((x - at[j])/b)^2)
    moment <- crossprod(V, W*V)
    if (any(!is.finite(moment)) || rcond(moment) <= 1e-10) return(NULL)
    rhs <- a - drop(crossprod(V, A[j, ]))
    A[j, ] <- A[j, ] + W * drop(V %*% solve.default(moment, rhs))
    if (max(abs(drop(crossprod(V, A[j, ])) - a)) > 1e-10*max(1, abs(a)))
      return(NULL)
  }
  A
}

.np_index_wild_limits <- function(score, center, se, df, wild.sd, alpha, band, multiplier) {
  B <- nrow(score)
  m <- ncol(score)
  normal <- identical(band, "pmzsd")
  if (normal) {
    if (B < 2L) stop("An empirical wild SD needs at least two draws.", call. = FALSE)
    relative <- matrixStats::colSds(score, useNames = FALSE, refine = FALSE) / wild.sd
    bound <- pmax(stats::qnorm(alpha/2, lower.tail = FALSE) * relative,
                  stats::qt(alpha/2, df, lower.tail = FALSE))
    if (any(!is.finite(bound))) stop("The corrected wild SD is unresolved.", call. = FALSE)
  } else {
    absolute <- abs(score)
    rank.at <- function(p) as.integer(min(B, max(1L, ceiling(B*p))))
    empirical <- function(p)
      matrixStats::colOrderStats(absolute, which = rank.at(p), useNames = FALSE) / wild.sd
    marginal <- pmax(stats::qnorm(alpha/2, lower.tail = FALSE), empirical(1-alpha))
    if (band %in% c("all", "simultaneous", "bonferroni")) {
      maxima <- numeric(B)
      for (j in seq_len(m))
        maxima <- pmax.int(maxima, absolute[, j] / wild.sd[j])
      i <- rank.at(1-alpha)
      joint <- max(marginal, sort.int(maxima, partial = i)[i])
    }
  }
  calc <- function(scope) {
    if (normal) return(cbind(lower = se * bound, upper = se * bound))
    crit <- switch(scope,
      pointwise = marginal,
      simultaneous = joint,
      bonferroni = pmax(joint, stats::qnorm(alpha/(2*m), lower.tail = FALSE),
                         empirical(1-alpha/m)))
    cutoff <- stats::qt(stats::pnorm(crit, lower.tail = FALSE, log.p = TRUE),
                        df, lower.tail = FALSE, log.p = TRUE)
    half <- se * cutoff
    cbind(lower = half, upper = half)
  }
  all.err <- NULL
  if (band == "all") {
    names0 <- c("pointwise", "simultaneous", "bonferroni")
    all.err <- lapply(names0, calc)
    names(all.err) <- names0
    err <- all.err$pointwise
  } else err <- calc(band)
  critical <- "Absolute wild scores with marginal normal safeguards"
  note <- paste("Independent errors, fixed supplied direction, realized index grid and bandwidth.",
                "The local variance and finite degrees of freedom are approximations.",
                "Substantial smoothing bias or sparse local support can cause undercoverage.")
  if (!normal && alpha*B < if (band %in% c("all", "bonferroni")) m else 1L)
    note <- paste(note, "At least one requested empirical critical value uses the sample maximum.")
  info <- list(construction = "index-polynomial-wild", law = "wild",
      calibration.method = if (normal) "Corrected wild SD with a t lower bound" else
        "Studentized wild scores with a t adjustment",
      draws = B, se = se, correction = "Polynomial pilot on the supplied index",
      studentization = "Orthogonal local differences",
      endpoint.construction = if (normal)
        "Larger of normal times rescaled wild SD and t times orthogonal SD" else paste(critical, "with a site-specific t adjustment"),
      scope = "Displayed sites of the supplied index for each target",
      settings = list(conditioning = note, critical.components = paste(multiplier,
        "multipliers. Effective degrees of freedom", paste(signif(range(df), 4), collapse=" to "))))
  list(boot.err = cbind(err, center), boot.all.err = all.err,
       bxp = list(), bootstrap.se = se, inference = info)
}
