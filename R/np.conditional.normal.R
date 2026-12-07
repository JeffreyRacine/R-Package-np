# Marginal limits need no cross-tile maxima. Replay the identical donor
# stream on each tile and return in caller order, including repeated rows.
.np_conditional_normal_grid <- function(x,y,grid,h,B,alpha,cc,bootstrap) {
  calculate <- function(i) {
    g <- grid[i,,drop=FALSE]
    target <- if (!is.null(cc)) cc[i,,drop=FALSE]
    if (bootstrap) .np_conditional_normal_boot(x,y,g,h,B,alpha,target)
    else .np_conditional_lc_gaussian(x,y,g,h,B,alpha,target,TRUE)
  }
  n <- nrow(grid)
  side <- max(1L,min(50L,floor(2^20/length(x))))
  ix <- match(grid$x,unique(grid$x))
  iy <- match(grid$y,unique(grid$y))
  if (n <= 2500L && max(ix,iy) <= side) return(calculate(seq_len(n)))
  # Group occupied blocks only. Repeated rows can exceed the provider cap.
  block <- paste((ix-1L)%/%side,(iy-1L)%/%side)
  rows <- unname(split(seq_len(n),block))
  rows <- unlist(lapply(rows,function(i) split(i,ceiling(seq_along(i)/2500L))),
                 recursive=FALSE,use.names=FALSE)
  if (bootstrap) {
    scope <- .np_rng_scope_capture()
    start <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
  }
  original <- center <- se <- numeric(n)
  for (j in seq_along(rows)) {
    if (bootstrap && j>1L) .np_rng_scope_state(scope,start)
    i <- rows[[j]]
    part <- calculate(i)
    original[i] <- part$original
    center[i] <- part$center
    se[i] <- part$se
  }
  .np_conditional_normal_result(original,center,se,part$correction,
    part$covariance.provenance,part$B,alpha,grid,h)
}

# Use the native CDF at the same coordinates. Bound temporary donor matrices.
.np_conditional_normal_centers <- function(bws, x, y, ex, ey) {
  size <- max(1L, min(128L, floor(2^20 / nrow(x))))
  groups <- split(seq_len(nrow(ex)), ceiling(seq_len(nrow(ex)) / size))
  do.call(rbind, unname(lapply(groups, function(i)
    .np_conditional_cdf_centers(bws, x, y, ex[i,,drop=FALSE], ey[i,,drop=FALSE]))))
}

.np_conditional_normal_result <- function(original, center, se, correction, method,
                                          B, alpha, grid, h) {
  if (any(!is.finite(c(original, center, se))) || any(se <= 0))
    stop("normal-SD conditional limits require finite centers and positive scales", call. = FALSE)
  radius <- stats::qnorm(1-alpha/2) * se
  list(original=original, center=center, se=se, scale=se,
       bands=list(pmzsd=cbind(lower=center-radius, upper=center+radius)),
       correction=correction, calibration="normal-sd", law="conditional-pilot",
       covariance.provenance=method, B=B, alpha=alpha, grid=grid, physical.bandwidth=h,
       scope="experimental LC conditional pointwise normal-SD")
}

.np_conditional_normal_boot <- function(x, y, grid, h, B, alpha, cc) {
  B <- .np_plot_gaussian_integer(B, "conditional inference draws")
  if (B < 2L) stop("conditional inference requires at least 2 draws", call.=FALSE)
  z <- .np_conditional_den_context(x, y, grid, h, pairs.score=TRUE)
  # Subtracting the pilot expectation translates every replicate by the
  # same vector. It cancels from the sample variance. Retain tail orientation.
  zero <- matrix(0, z$n, z$ny)
  if (!is.null(cc)) {
    original <- cc[,1L]
    center <- cc[,2L]
    z$ref <- as.numeric(z$gy > stats::median(y))
    plan <- list(z=z, A=z$w*z$c, w=z$w, meanG=zero, meanU=zero)
    family <- "cdf"
  } else {
    ctr <- .np_conditional_den_center(z)
    original <- ctr$original
    center <- ctr$corrected
    plan <- list(z=z, mean=cbind(zero, zero))
    family <- "density"
  }
  # Keep 128-draw RNG blocks intact. Combine centered sums of squares across
  # batches so neither the donor draws nor the returned grid grow with B.
  batch <- 128L * max(1L, min(32L, floor(2^22 / (128 * (z$n + z$m)))))
  avg <- ss <- numeric(z$m)
  for (first in seq.int(1L, B, by=batch)) {
    old <- first - 1L
    count <- as.integer(min(batch, B-old))
    tasks <- .np_conditional_tasks(z, count)
    roots <- .np_conditional_dispatch(tasks, plan, family, z$m)
    mu <- rowMeans(roots)
    delta <- mu - avg
    ss <- ss + rowSums((roots-mu)^2) + delta^2 * (old*as.double(count)/(old+count))
    avg <- avg + delta * (count/(old+count))
  }
  .np_conditional_normal_result(original, center, sqrt(ss/(B-1L)), "analytic",
    "sample SD of complete corrected conditional-pilot draws", B, alpha, grid, h)
}

# For each donor the corrected process is a sum of two products of an
# X weight and a response feature. Contract their four covariance terms
# over donors before expanding to the requested grid. Normal limits need
# only the diagonal. Predictor probabilities are always computed in blocks.
.np_conditional_lc_moments <- function(z, cdf, diagonal) {
  ny <- z$ny
  j <- seq_len(ny)
  k <- 2L * ny
  left <- if (diagonal) j else rep(j, ny)
  right <- if (diagonal) j else rep(j, each=ny)
  a <- c(left, left, left+ny, left+ny)
  b <- c(right, right+ny, right, right+ny)
  if (!cdf && diagonal) {
    h <- z$h[2]
    v <- outer(z$y,z$gy,"-")
    mean <- cbind(stats::dnorm(v,sd=sqrt(3)*h), stats::dnorm(v,sd=2*h))
    product <- function(r,t) stats::dnorm(0,sd=sqrt(r+t)*h) *
      stats::dnorm(v,sd=sqrt(2+r*t/(r+t))*h)
    cross <- product(1,2)
    second <- cbind(product(1,1),cross,cross,product(2,2))
  } else if (!cdf) {
    # Reuse the exact product-of-Gaussians moments in small donor blocks.
    mean <- matrix(0, z$n, k)
    second <- matrix(0, z$n, length(a))
    for (i in seq.int(1L, z$n, by=32L)) {
      ii <- i:min(z$n, i+31L)
      mm <- .np_conditional_jack_moments(z$y[ii], z$gy, z$h[2], sqrt(2)*z$h[2])
      mean[ii,] <- mm$mean
      second[ii,] <- mm$second[,a+(b-1L)*k,drop=FALSE]
    }
  } else {
    q <- .np_conditional_local_gh(96L)
    mean <- matrix(0, z$n, k)
    second <- matrix(0, z$n, length(a))
    for (i in seq_len(z$n)) {
      y <- z$y[i] + sqrt(2)*z$h[2]*q$x
      f <- .np_conditional_yfeatures(y,z)[,seq_len(k),drop=FALSE]
      mean[i,] <- colSums(f*q$w)
      second[i,] <- if (diagonal) colSums(f[,a,drop=FALSE]*f[,b,drop=FALSE]*q$w) else
        crossprod(f*sqrt(q$w))[cbind(a,b)]
    }
  }
  cov <- matrix(0, z$n, length(a))
  for (i in seq.int(1L, z$n, by=32L)) {
    ii <- i:min(z$n, i+31L)
    pr <- .np_conditional_den_probabilities(z, ii)
    mu <- pr %*% mean
    cov[ii,] <- pr %*% second - mu[,a,drop=FALSE]*mu[,b,drop=FALSE]
  }
  cov
}

.np_conditional_lc_block <- function(z, cdf, diagonal) {
  w <- if (cdf) list(z$w*z$c, .5*z$w) else list(2*z$w, -z$jw)
  v <- .np_conditional_lc_moments(z, cdf, diagonal)
  if (diagonal) {
    ix <- seq_len(z$nx)
    jx <- ix
    take <- cbind(z$ix, z$iy)
    out <- numeric(z$m)
  } else {
    ix <- rep(seq_len(z$nx), z$nx)
    jx <- rep(seq_len(z$nx), each=z$nx)
    x <- outer(z$ix, (z$ix-1L)*z$nx, "+")
    y <- outer(z$iy, (z$iy-1L)*z$ny, "+")
    out <- matrix(0, z$m, z$m)
  }
  cols <- seq_len(ncol(v)/4L)
  for (l in w) for (r in w) {
    term <- crossprod(l[,ix,drop=FALSE]*r[,jx,drop=FALSE],v[,cols,drop=FALSE])
    if (diagonal) out <- out + term[take]
    else for (j in seq_len(z$m))
      out[,j] <- out[,j] + term[cbind(x[,j],y[,j])]
    cols <- cols + length(cols)
  }
  out
}

.np_conditional_lc_gaussian <- function(x,y,grid,h,B,alpha,cc,normal,coordinate=FALSE) {
  cdf <- !is.null(cc)
  z <- .np_conditional_den_context(x,y,grid,h,pairs.score=TRUE)
  if (cdf) {
    z$ref <- as.numeric(z$gy > stats::median(y))
    original <- cc[,1L]
    center <- cc[,2L]
  } else {
    z <- .np_conditional_jack_context(z)
    original <- .np_conditional_den_center(z)$original
    center <- .np_conditional_jack_center(z)
  }
  correction <- if (cdf) "analytic" else "jackknife"
  provenance <- "complete conditional-pilot moments, including correction cross terms"
  C <- .np_conditional_lc_cov(z,cdf,normal)
  if (normal) return(.np_conditional_normal_result(original,center,sqrt(C),
    correction,provenance,NULL,alpha,grid,h))
  group <- if (cdf && !coordinate) grid$x else seq_len(z$m)
  base <- .np_conditional_gaussian(center,C,group,B,alpha,
    .np_conditional_profile_rows(grid)$first,cdf)
  if (coordinate)
    return(c(base, list(original=original, covariance=C, covariance.provenance=provenance,
                        alpha=alpha, B=B, law="conditional-pilot", correction=correction,
                        physical.bandwidth=h, grid=grid, resolution.limited=FALSE)))
  # Evaluate the marginal score in bounded groups before joint protection.
  groups <- split(seq_len(z$m), ceiling(seq_len(z$m)/max(1L, floor(2^19/z$n))))
  point <- do.call(rbind, unname(lapply(groups, function(i) {
    if (cdf) bounds <- .np_conditional_weighted_range(x,grid[i,,drop=FALSE],h[1L])
    else {
      part <- z
      part$ix <- z$ix[i]
      bounds <- .np_conditional_jack_range(part)
    }
    .np_conditional_range_interval(center[i],bounds,"sharp-score",alpha)
  })))
  if (cdf) out <- .np_conditional_range_envelope(base,group,NULL,"sharp-score",alpha,score=point)
  else out <- .np_conditional_marginal_guard(base,NULL,NULL,alpha,pointscore=point)
  c(out,list(original=original,se=base$se,scale=base$scale,covariance=C,
    covariance.provenance=provenance,alpha=alpha,B=B,law="conditional-pilot",
    correction=correction,calibration="gaussian-score",physical.bandwidth=h,
    grid=grid,scope="experimental LC; one continuous X and Y; fixed Gaussian2; requested finite target family",
    resolution.limited=FALSE))
}

# Bound donor-by-product temporaries independently of sample size. A pair
# of tiles needs only the coordinates appearing in their union. Copy each
# cross block and its transpose once. The output is grid by grid.
.np_conditional_lc_cov <- function(z, cdf, diagonal, tile = NULL) {
  if (diagonal) return(.np_conditional_lc_block(z,cdf,TRUE))
  if (is.null(tile)) tile <- max(1L, floor(sqrt(256*1024^2/(8*20*z$n))/2))
  if (max(z$nx,z$ny) <= 2*tile && z$nx*z$ny <= 2500L)
    return(.np_conditional_lc_block(z,cdf,FALSE))
  tile <- min(tile,25L)
  groups <- split(seq_len(z$m),interaction((z$ix-1L)%/%tile,(z$iy-1L)%/%tile,drop=TRUE))
  out <- matrix(0,z$m,z$m)
  for (i in seq_along(groups)) for (j in seq_len(i)) {
    a <- groups[[i]]
    b <- groups[[j]]
    rows <- union(a,b)
    part <- .np_conditional_den_context(z$x,z$y,z$grid[rows,,drop=FALSE],z$h,pairs.score=TRUE)
    if (cdf) part$ref <- z$ref[match(part$gy,z$gy)]
    else part <- .np_conditional_jack_context(part)
    block <- .np_conditional_lc_block(part,cdf,FALSE)
    out[a,b] <- block[match(a,rows),match(b,rows),drop=FALSE]
    if (i != j) out[b,a] <- t(out[a,b,drop=FALSE])
  }
  out
}
