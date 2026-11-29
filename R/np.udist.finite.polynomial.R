# On known finite support, fit F(z)-z in z(1-z) times the space of local
# cubics. Both endpoint identities hold for every realization, including when
# CV selects a bandwidth much larger than the support.
.np_udist_finite_prepare <- function(bws, x, center, method, law, calibration, density = FALSE) {
  if (!identical(center, "bias-corrected") || !method %in% c("bootstrap","asymptotic") ||
      (method == "bootstrap" && (!identical(law,"inid") || !identical(calibration,"pairs-percentile"))) ||
      (method == "asymptotic" && !is.null(calibration)))
    stop("bounded-polynomial requires corrected asymptotic bands or explicit iid percentiles", call. = FALSE)
  bounds <- c(bws[["ckerlb", exact = TRUE]], bws[["ckerub", exact = TRUE]])
  if (!inherits(bws,if (density) "bandwidth" else "dbandwidth") || !identical(bws$type,"fixed") ||
      !isTRUE(bws$ckerorder == 2L) || !bws$ckertype %in% c("gaussian","epanechnikov","uniform") ||
      !identical(bws$ckerbound,"fixed") || length(bounds) != 2L || any(!is.finite(bounds)) ||
      !is.finite(diff(bounds)) || diff(bounds) <= 0 || !is.data.frame(x) || ncol(x) != 1L ||
      !is.numeric(x[[1L]]) || nrow(x) < 4L || any(!is.finite(x[[1L]])) ||
      any(x[[1L]] <= bounds[1L] | x[[1L]] >= bounds[2L]))
    stop("bounded-polynomial requires one continuous sample inside known finite bounds and a fixed second-order radial kernel", call. = FALSE)
  h <- as.double(.np_physical_bandwidth(bws))/diff(bounds)
  unit <- (x[[1L]]-bounds[1L])/diff(bounds)
  if (length(h) != 1L || !is.finite(h) || h <= 0 || any(unit <= 0 | unit >= 1))
    stop("bounded-polynomial support normalization is not representable", call. = FALSE)
  list(x=x, n=nrow(x), unit=unit, support=bounds, h=h, bws=bws, finite.polynomial=TRUE,density=density,
       plot.law=if(method=="bootstrap") "inid" else "gaussian",
       plot.calibration=if(method=="bootstrap") "pairs-percentile" else "symmetric-sd")
}

.np_finite_cdf_rows <- function(x, g, h, kernel, quad = .np_quad_gauss(8L), density = FALSE) {
  donors <- sort(unique(x))
  map <- match(x,donors)
  out <- matrix(0,length(g),length(x))
  for (i in seq_along(g)) {
    t <- g[i]
    if (density && (t <= 0 || t >= 1))
      stop("bounded-polynomial density requires targets strictly inside the finite support", call. = FALSE)
    if (!density && (t <= 0 || t >= 1)) {
      out[i, ] <- as.numeric(t >= 1)
      next
    }
    width <- switch(kernel, gaussian = Inf, uniform = h, epanechnikov = sqrt(5)*h)
    lower <- max(0,t-width); upper <- min(1,t+width)
    # Split at every donor step. Additional knots for the Gaussian resolve
    # concentrated weights while retaining the entire physical support.
    extra <- if (kernel == "gaussian") t+h*c(-36,-24,-16,-12,-8,-5,-3,-1,0,1,3,5,8,12,16,24,36)
    knots <- sort(unique(c(lower,upper,donors[donors>lower & donors<upper],
                           extra[extra>lower & extra<upper])))
    length.bin <- diff(knots)
    mid <- knots[-length(knots)]+length.bin/2
    z <- as.double(outer(quad$x,length.bin/2) + rep(mid,each=length(quad$x)))
    u <- (z-t)/h
    weight <- switch(kernel, gaussian=dnorm(u), epanechnikov=pmax(0,1-u^2/5), uniform=rep.int(1,length(u)))
    weight <- weight*as.double(outer(quad$w,length.bin/2))
    keep <- weight>0
    bin <- rep(seq_along(length.bin),each=length(quad$x))[keep]
    z <- z[keep]; root <- sqrt(weight[keep])
    u <- (z-t)/min(h,1)
    X <- (root*z*(1-z))*cbind(1,u,u^2,u^3)
    scale <- sqrt(colSums(X^2))
    if (!length(bin) || any(!is.finite(scale)) || any(scale<=0))
      stop("bounded-polynomial moments are unresolved", call. = FALSE)
    fit <- qr(sweep(X,2L,scale,"/"), tol=1e-12)
    if (fit$rank != 4L) stop("bounded-polynomial design is rank deficient", call. = FALSE)
    target <- if (density) c(1-2*t,t*(1-t)/min(h,1),0,0) else c(t*(1-t),0,0,0)
    target <- target/scale
    coef <- forwardsolve(t(qr.R(fit)),target[fit$pivot])
    weights <- root*drop(qr.Q(fit) %*% coef)
    sums <- rowsum(weights,bin)
    mass <- numeric(length(length.bin))
    mass[as.integer(rownames(sums))] <- sums[,1L]
    upper.mass <- c(rev(cumsum(rev(mass))),0)
    index <- match(pmax(lower,pmin(upper,donors)),knots)
    out[i, ] <- (if (density) 1 else t)-sum(weights*z)+upper.mass[index[map]]
  }
  if (any(!is.finite(out))) stop("nonfinite bounded-polynomial donor coefficient", call. = FALSE)
  out
}

.np_udist_finite_inference <- function(state, grid, alpha, B, bands, normal) {
  if (ncol(grid)!=1L || !nrow(grid) || !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
      length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid bounded-polynomial grid or confidence level", call. = FALSE)
  B <- .np_plot_gaussian_integer(B,"bounded-polynomial draws")
  if (B<2L) stop("bounded-polynomial requires at least two draws", call. = FALSE)
  n <- as.double(state$n); m <- nrow(grid)
  # Includes a target's quadrature geometry, QR workspaces and the retained
  # donor factors, process draws and their temporary reduction matrices.
  bytes <- 8*(240*(n+20)+10*n*m+6*as.double(m)*B+8*n*min(B,128L))
  if (!is.finite(bytes) || bytes>256*1024^2)
    stop("bounded-polynomial workspace exceeds 256 MiB per process", call. = FALSE)
  value <- grid[[1L]]
  g <- (value-state$support[1L])/diff(state$support)
  edges <- value<=state$support[1L] | value>=state$support[2L]
  if (any(!edges & (g<=0 | g>=1)))
    stop("bounded-polynomial interior target cannot be represented on the unit support", call. = FALSE)
  density <- isTRUE(state$density)
  if (density && any(edges))
    stop("bounded-polynomial density requires targets strictly inside the finite support", call. = FALSE)
  original <- as.numeric(value>=state$support[2L])
  if (any(!edges)) original[!edges] <- .np_plot_density_unconditional(state$bws,state$x,grid[!edges,,drop=FALSE],!density)$estimate
  quad <- .np_quad_gauss(8L)
  # The local derivative on [0,1] is transformed back to physical density units.
  jacobian <- if (density) diff(state$support) else 1
  donor <- function(h) .np_finite_cdf_rows(state$unit,g,h,state$bws$ckertype,quad,density)/jacobian
  rows <- donor(state$h)
  mu <- rowMeans(rows)
  pilot <- if (identical(state$plot.law,"gaussian")) mu else rowMeans(donor(state$h/sqrt(2)))
  centered <- rows-mu; se <- sqrt(rowSums(centered^2)/(n*(n-1)))
  if (any(!is.finite(se)) || any(se[!edges]<=0))
    stop("bounded-polynomial has unresolved corrected variation", call. = FALSE)
  size <- length(unique(g[!edges]))
  gaussian <- identical(state$plot.law,"gaussian")
  cuts <- matrix(rep(mu,each=4L),4L,m); raw <- 0; draws <- 0L
  if (size) {
    prob <- c(alpha/(2*size),alpha/2,1-alpha/2,1-alpha/(2*size))
    if (gaussian) cuts <- t(outer(se,qnorm(prob))+mu)
    if (!normal && (!gaussian || any(bands!="pointwise"))) {
      F <- if (gaussian) centered/sqrt(n*(n-1)) else centered/n
      Z <- .np_bias_process_draws(F,B,state$plot.law,1L)
      draws <- B
      if (!gaussian) cuts <- vapply(seq_len(m),function(i)
        mu[i]+quantile(Z[i, ],prob,type=1L,names=FALSE),numeric(4L))
      raw <- unname(quantile(apply(abs(Z),2L,max),1-alpha,type=1L))
    }
  }
  ints <- .np_marginal_nn_pairs_limits(mu,pilot,cuts,raw,bands,alpha,edges=edges)
  units <- if (density) "density" else "CDF"
  res <- if (!gaussian) .np_marginal_nn_resolution(B,size,alpha,bands,units)
  list(center=mu,original.center=original,se=se,bands=ints,intervals=ints,resolution=res,
    settings=list(construction=if (density) "local density derivative of constrained finite-support polynomial" else "constrained finite-support polynomial CDF",corrected=TRUE,
      calibration=state$plot.calibration,law=state$plot.law,B=B,alpha=alpha,draws=draws,
      critical=raw,critical.units=units,structural.endpoints=which(edges),
      endpoint.construction=if(normal) "pointwise normal corrected standard error" else
        if (gaussian) "normal marginal limits and a symmetric finite-grid raw Gaussian maximum" else
        "signed percentiles, physical-scale sensitivity and a finite-grid raw maximum",
      estimated.numerical.bytes=bytes))
}
