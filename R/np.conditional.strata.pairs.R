# Within a displayed level of a finite X, the unsmoothed conditional law is
# observable. Paired counts retain the random denominator for each level.
.np_conditional_strata_finite_bounds <- function(bws) {
  limits <- c(bws$cykerlb, bws$cykerub)
  identical(bws$cykerbound, "fixed") && length(limits) == 2L &&
    all(is.finite(limits)) && limits[1L] < limits[2L]
}

.np_conditional_strata_density_profile <- function(bws) {
  mixed <- bws$xndim == 2L && bws$xnord == 1L && bws$xnuno == 1L
  (bws$xndim == 1L || mixed) && bws$xncon == 0L &&
    bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") &&
    (identical(bws$cykerbound, "none") || (mixed && .np_conditional_strata_finite_bounds(bws)))
}

.np_conditional_strata_admit <- function(bws, method, law, calibration, gradients, quantreg, proper, cdf, gaussian = FALSE) {
  beta <- identical(bws$cykertype, "beta")
  bounds <- c(bws$cykerlb,bws$cykerub)
  fixed.bounds <- identical(bws$cykerbound, "fixed")
  fitted.cdf <- isTRUE(cdf) && identical(bws$cykerbound, "range")
  fitted.density <- !cdf && !beta && identical(bws$cykerbound, "range")
  bounded.response <- (fixed.bounds || fitted.cdf || fitted.density) &&
    length(bounds) == 2L && !anyNA(bounds) && bounds[1L] < bounds[2L] &&
    any(is.finite(bounds))
  spec <- npConditionalRegEngineSpec(bws, where="stratified pairs")
  known.bounds <- .np_conditional_strata_finite_bounds(bws)
  whole.line <- identical(bws$cykerbound, "none") &&
    bws$cykertype %in% c("gaussian", "epanechnikov", "uniform")
  mixed.factors <- bws$xnord == 1L && bws$xnuno == 1L
  checked.factors <- (bws$xnord == 2L && identical(bws$oxkertype, "liracine")) ||
    (bws$xnuno == 2L && identical(bws$uxkertype, "aitchisonaitken"))
  joint.profile <- bws$xndim == 2L &&
    (if (cdf) ((mixed.factors || checked.factors) && (known.bounds || whole.line)) ||
                 (mixed.factors && fitted.cdf && bounded.response && all(is.finite(bounds)))
     else .np_conditional_strata_density_profile(bws) ||
       (!gaussian && mixed.factors && !beta && fixed.bounds && bounded.response))
  if (gaussian && (method != "asymptotic" || (!cdf && !.np_conditional_strata_density_profile(bws))))
    stop(if (cdf) "categorical CDF jackknife requires asymptotic inference for a continuous response CDF"
         else "density jackknife requires a supported radial response and categorical predictor profile", call. = FALSE)
  if ((!gaussian && (method != "bootstrap" || !identical(law,"inid"))) || !identical(calibration,"default") ||
      isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
      !identical(spec$reg.engine,"lc") || (bws$xndim != 1L && !joint.profile) || bws$xncon != 0L ||
      bws$yndim != 1L || bws$yncon != 1L || !identical(bws$type,"fixed") ||
      bws$cykerorder != 2L || !bws$cykertype %in% c("gaussian","epanechnikov","uniform","beta") ||
      (if (beta) !(fixed.bounds || fitted.cdf) || length(bounds)!=2L ||
                 any(!is.finite(bounds)) || !is.finite(diff(bounds)) || diff(bounds)<=0
       else any(is.finite(bounds)) && !bounded.response))
    stop(if (gaussian && !cdf) "categorical density jackknife requires Gaussian intervals and fixed second-order local-constant levels"
         else if (gaussian) "categorical CDF jackknife requires Gaussian intervals and fixed second-order local-constant levels"
         else "stratified-pairs requires corrected iid percentile levels, a categorical X, and one continuous fixed second-order response in a local-constant fit", call.=FALSE)
  TRUE
}

.np_conditional_strata_block <- function(task, plan) {
  out <- matrix(0,nrow=task$bsz,ncol=length(plan$ix))
  for (j in seq_along(plan$groups)) {
    rows <- plan$groups[[j]]
    counts <- task$value[rows,,drop=FALSE]
    total <- colSums(counts)
    if (any(total == 0))
      stop("stratified-pairs has an empty displayed group in a bootstrap draw",call.=FALSE)
    at <- which(plan$ix==j)
    val <- sweep(plan$signed[,rows,drop=FALSE] %*% counts,2L,total,"/")
    out[,at] <- t(val[plan$iy[at],,drop=FALSE])
  }
  out
}

.np_conditional_strata_inference <- function(bws, x, y, ex, ey, B, alpha, cdf, gaussian = FALSE, band = "all") {
  two <- ncol(x) == 2L
  if (ncol(x) != ncol(ex) || (two &&
      (!identical(names(x),names(ex)) || !is.factor(x[[2L]]) || !is.factor(ex[[2L]]) ||
       !identical(levels(x[[2L]]),levels(ex[[2L]])) ||
       !identical(is.ordered(x[[2L]]),is.ordered(ex[[2L]])) || anyNA(x[[2L]]))))
    stop("invalid response or categorical target in stratified-pairs", call. = FALSE)
  group <- x[[1L]]
  if (!is.factor(group) || !is.factor(ex[[1L]]) || !identical(levels(group),levels(ex[[1L]])) ||
      !identical(is.ordered(group),is.ordered(ex[[1L]])) || anyNA(group) || anyNA(ex) ||
      nrow(x)!=nrow(y) || nrow(ex)!=nrow(ey) || !nrow(ex) || nrow(x)<4 ||
      !is.numeric(y[[1L]]) || !is.numeric(ey[[1L]]) || any(!is.finite(c(y[[1L]],ey[[1L]]))) ||
      length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid response or categorical target in stratified-pairs",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"stratified-pairs draws")
  if (B<2L) stop("stratified-pairs requires at least two draws",call.=FALSE)
  gx <- unique(ex)
  gy <- unique(ey)
  if (two) {
    # Use both factor codes for equality. Printable labels can collide.
    ids <- .np_conditional_profile_rows(rbind(x,ex))$index
    group <- ids[seq_len(nrow(x))]
    displayed <- ids[nrow(x) + seq_len(nrow(ex))]
    keys <- unique(displayed)
    ix <- match(displayed, keys)
    groups <- lapply(keys, function(key) which(group == key))
    grid <- data.frame(x=ix, y=ey[[1L]])
  } else {
    grid <- data.frame(x=ex[[1L]], y=ey[[1L]])
    ix <- match(grid$x,gx[[1L]])
    groups <- lapply(as.character(gx[[1L]]),function(level) which(group==level))
  }
  iy <- match(grid$y,gy[[1L]])
  totals <- lengths(groups)
  if (any(totals < 2L)) {
    if (any(totals == 0L))
      stop("stratified-pairs requires two observations in every displayed category", call.=FALSE)
    .np_plot_require_profile_variance(x, groups, totals)
  }
  lo <- bws$cykerlb; hi <- bws$cykerub
  beta <- identical(bws$cykertype,"beta")
  if (cdf && identical(bws$cykerbound, "range") && any(grid$y < lo | grid$y > hi))
    stop("stratified CDF targets must lie within the fitted response range", call. = FALSE)
  if (beta && (any(y[[1L]]<=lo | y[[1L]]>=hi) || any(grid$y<lo | grid$y>hi)))
    stop("stratified beta pairs require observations inside declared finite bounds and targets in the support",call.=FALSE)
  bounded.cdf <- isTRUE(cdf) && identical(bws$cykerbound, "fixed")
  fitted.density <- !cdf && !beta && identical(bws$cykerbound,"range")
  bounded.density <- !cdf && !beta && (identical(bws$cykerbound,"fixed") || fitted.density) &&
    any(is.finite(c(lo,hi)))
  if (fitted.density && any(grid$y < lo | grid$y > hi))
    stop("stratified density targets must lie within the fitted response range", call. = FALSE)
  half.line.pairs <- bounded.density && two && !gaussian && !fitted.density &&
    xor(is.finite(lo),is.finite(hi))
  if (bounded.density && any(grid$y < lo | grid$y > hi))
    stop("stratified density targets must lie on the declared response support", call. = FALSE)
  if (bounded.cdf && any(grid$y < lo | grid$y > hi))
    stop("stratified CDF targets must lie on the declared response support", call. = FALSE)
  edges <- if (bounded.cdf) grid$y==lo | grid$y==hi else rep(FALSE,nrow(grid))
  family.size <- nrow(unique(grid[!edges,,drop=FALSE]))
  .np_conditional_grid_admit(nrow(grid),nrow(gy),TRUE)
  joint <- !identical(band, "pointwise")
  space <- if (gaussian) .np_conditional_strata_gaussian_workspace(nrow(x),nrow(grid),nrow(gx),nrow(gy),B,joint) else
    .np_conditional_ann_workspace(nrow(x),nrow(grid),nrow(gx),nrow(gy),B,alpha,max(1L,family.size))
  h <- .npcdhat_physical_bandwidth(bws,"y")
  if (!is.finite(h) || h<=0) stop("invalid stratified-pairs response bandwidth",call.=FALSE)
  # Rebuild all three donors from the same physical bandwidth and fitted
  # support. This also retains scale-factor input and the beta CDF orientation.
  response <- function(scale) {
    copy <- bws
    copy$scaling <- FALSE
    copy$ybw <- h*scale
    kb <- .npcdhat_make_ybw(copy,y)
    .np_conditional_literal_density_matrix(kb,y,gy,if(cdf) "integral" else "normal")
  }
  xweight <- .np_conditional_literal_density_matrix(.npcdhat_make_xkbw(bws,x),x,gx,"normal")
  mass <- rowSums(xweight)
  if (any(!is.finite(mass) | mass<=0)) stop("unresolved fitted categorical mass",call.=FALSE)
  main <- response(1)
  tail.gaussian <- gaussian && cdf && !identical(bws$cykerbound, "range")
  if (tail.gaussian) {
    # Center lower probabilities or negative survival within each group before
    # adding the unit shift. At extreme thresholds the CDF can round to one.
    signed <- fine <- matrix(0, nrow(gy), nrow(y))
    shift <- numeric(length(ix))
    for (j in seq_along(groups)) {
      ids <- groups[[j]]
      data <- y[[1L]][ids]
      upper <- gy[[1L]] > median(data)
      layer <- function(scale)
        .np_udist_block_cdf_layer(data, gy[[1L]], h*scale, bws$cykertype, c(lo,hi), upper)
      fit <- layer(1)
      signed[,ids] <- 2*fit - layer(sqrt(2))
      fine[,ids] <- 2*layer(1/sqrt(2)) - fit
      at.group <- ix == j
      shift[at.group] <- upper[iy[at.group]]
    }
  } else if (bounded.density) {
    target <- gy[[1L]]
    moments <- function(scale) .np_conditional_strata_boundary_moments(bws$cykertype,target,c(lo,hi),h*scale)
    delta <- function(weights,scale,mom) .np_conditional_strata_boundary_delta(
      weights,y[[1L]],target,h*scale,mom,groups,ix,iy)
    central <- moments(1)
    wide <- moments(sqrt(2))
    main.delta <- delta(main,1,central)
    weights <- response(sqrt(2))
    shift <- 2*main.delta-delta(weights,sqrt(2),wide)
    signed <- 2*main-weights
    weights <- response(1/sqrt(2))
    narrow <- moments(1/sqrt(2))
    pilot.shift <- 2*delta(weights,1/sqrt(2),narrow)-main.delta
    fine <- 2*weights-main
    rm(weights)
  } else {
    signed <- 2*main-response(sqrt(2))
    fine <- 2*response(1/sqrt(2))-main
  }
  at <- cbind(ix,iy)
  original <- ((xweight/mass) %*% t(main))[at]
  mean.group <- function(M) vapply(groups,function(i) rowMeans(M[,i,drop=FALSE]),numeric(nrow(gy)))
  mu <- matrix(mean.group(signed),nrow(gy))[cbind(iy,ix)]
  pilot <- matrix(mean.group(fine),nrow(gy))[cbind(iy,ix)]
  if (any(!is.finite(c(original,mu,pilot)))) stop("nonfinite stratified-pairs kernel contribution",call.=FALSE)
  factor.center <- mu
  if (tail.gaussian) {
    mu <- mu + shift
    pilot <- pilot + shift
  }
  if (any(edges)) {
    # All bootstrap draws equal the known endpoint. Exclude their numerical
    # evaluations from the raw maximum and skip resampling an all-edge family.
    mu[edges] <- pilot[edges] <- as.double(grid$y[edges]==hi)
    signed[gy[[1L]]==lo,] <- 0
    signed[gy[[1L]]==hi,] <- if (tail.gaussian) 0 else 1
    if (tail.gaussian) factor.center[edges] <- 0
  }
  plan <- list(x=group, ix=ix, iy=iy, groups=groups, signed=signed, tile.label="Stratified conditional pairs")
  sample <- if (gaussian)
    .np_conditional_strata_gaussian(signed,factor.center,groups,ix,iy,B,joint,space$tile)
  else if (family.size) .np_conditional_ann_sample(plan,mu,B,space,family="stratified-pairs") else
    list(se=numeric(length(mu)),cuts=matrix(rep(mu,each=4L),4L,length(mu)),maxima=0)

  if (tail.gaussian && bws$cykertype %in% c("gaussian","beta")) {
    unresolved <- !edges & sample$se == 0
    if (any(unresolved)) {
      varied <- vapply(groups[unique(ix[unresolved])], function(ids)
        any(y[[1L]][ids] != y[[1L]][ids[1L]]), logical(1))
      if (any(varied))
        stop("Gaussian CDF variation is numerically unresolved at an interior threshold", call. = FALSE)
    }
  }
  level.n <- totals[ix]
  cp <- bf <- NULL
  if (cdf) {
    count <- integer(length(ix))
    cp <- bf <- matrix(0,length(ix),2L)
    for (j in seq_along(groups)) {
      at.group <- which(ix==j)
      count[at.group] <- findInterval(grid$y[at.group],sort(y[[1L]][groups[[j]]]))
      cp[at.group,] <- .np_orthant_count_limits(count[at.group],totals[j],alpha/2)
      bf[at.group,] <- .np_orthant_count_limits(count[at.group],totals[j],alpha/(2*max(1L,family.size)))
    }
  } else {
    peak <- function(h) {
      if (beta) {
        span <- hi-lo; t <- (grid$y-lo)/span; inv <- (span/h)^2
        if (!is.finite(inv)) stop("unrepresentable stratified beta concentration",call.=FALSE)
        dbeta(t,1+t*inv,1+(1-t)*inv)/span
      } else switch(bws$cykertype,gaussian=dnorm(0),epanechnikov=.75/sqrt(5),uniform=.5)/h
    }
    z <- qnorm(1-alpha/2)
    width <- z*sample$se + z^2*(2*peak(h)+peak(h*sqrt(2)))/(3*level.n)
    if (bounded.density) {
      height <- switch(bws$cykertype, gaussian=dnorm(0), epanechnikov=.75/sqrt(5), uniform=.5)
      width <- z*sample$se + z^2*height*(2/central$mass[iy]+1/(sqrt(2)*wide$mass[iy]))/(3*h*level.n)
    }
    if (any(!is.finite(width))) stop("unresolved stratified density range",call.=FALSE)
    cp <- cbind(mu-width,mu+width)
  }
  raw <- unname(quantile(sample$maxima,1-alpha,type=1L))
  if (gaussian) {
    multiplier <- c(pointwise = qnorm(1-alpha/2),
                    simultaneous = max(qnorm(1-alpha/2),raw),
                    bonferroni = max(qnorm(1-alpha/(2*max(1L,family.size))),raw))
    ends <- lapply(multiplier,function(z) {
      width <- z * sample$se
      array(c(pmin(mu,pilot)-width,pmax(mu,pilot)+width), c(length(mu),2L,1L))
    })
    for (scope in names(ends)) {
      if (bounded.density && two && scope != "pointwise") {
        # Calibrate the protected pointwise scale on the same Gaussian process.
        protected <- (multiplier[[scope]] / z) * width
        ends[[scope]][,1L,1L] <- pmin(ends[[scope]][,1L,1L],mu-protected)
        ends[[scope]][,2L,1L] <- pmax(ends[[scope]][,2L,1L],mu+protected)
      } else {
        ends[[scope]][,1L,1L] <- pmin(ends[[scope]][,1L,1L],cp[,1L])
        ends[[scope]][,2L,1L] <- pmax(ends[[scope]][,2L,1L],cp[,2L])
      }
    }
  } else ends <- .np_marginal_nn_pairs_limits(mu,pilot,sample$cuts,
    raw,c("pointwise","simultaneous","bonferroni"),alpha,cp,edges)
  if (bounded.density) {
    lower <- pmin(0,shift,pilot.shift)
    upper <- pmax(0,shift,pilot.shift)
    if (fitted.density) {
      # The whole-line donor is the truncated donor times its retained mass.
      # Compare the same two pilot scales with the linear boundary alternative.
      fitted.main <- matrix(mean.group(main),nrow(gy))[cbind(iy,ix)]
      main.change <- fitted.main*(central$mass[iy]-1)
      whole.shift <- 2*main.change-(2*fitted.main-mu)*(wide$mass[iy]-1)
      whole.pilot <- (fitted.main+pilot)*(narrow$mass[iy]-1)-main.change
      lower <- pmin(lower,whole.shift,whole.pilot)
      upper <- pmax(upper,whole.shift,whole.pilot)
    }
    for (scope in names(ends)) {
      ends[[scope]][,1L,1L] <- ends[[scope]][,1L,1L] + lower
      ends[[scope]][,2L,1L] <- ends[[scope]][,2L,1L] + upper
    }
  }
  if (half.line.pairs) {
    face <- if (is.finite(lo)) lo else hi
    at <- which(grid$y == face)
    if (length(at))
      ends <- .np_conditional_strata_half_line_limits(ends, at, ix, groups, y[[1L]],
                face, is.finite(lo), h/sqrt(2), family.size, alpha)
  }
  if (cdf && family.size) {
    stochastic <- !edges
    ng <- length(unique(ix[stochastic]))
    group.alpha <- -expm1(log1p(-alpha)/ng)
    radius <- sqrt(log(2/group.alpha)/(2*level.n[stochastic]))
    fn <- count[stochastic]/level.n[stochastic]
    for (sc in c("simultaneous","bonferroni")) {
      ends[[sc]][stochastic,1L,1L] <- pmin(ends[[sc]][stochastic,1L,1L],pmax(0,fn-radius))
      ends[[sc]][stochastic,2L,1L] <- pmax(ends[[sc]][stochastic,2L,1L],pmin(1,fn+radius))
    }
    ends$bonferroni[stochastic,1L,1L] <- pmin(ends$bonferroni[stochastic,1L,1L],bf[stochastic,1L])
    ends$bonferroni[stochastic,2L,1L] <- pmax(ends$bonferroni[stochastic,2L,1L],bf[stochastic,2L])
  }
  if (gaussian) {
    ends <- lapply(ends,function(v) {
      width <- pmax(mu-v[,1L,1L],v[,2L,1L]-mu)
      if (tail.gaussian) width[edges] <- 0
      array(c(mu-width,mu+width),c(length(mu),2L,1L))
    })
    if (!joint) ends <- ends["pointwise"]
  }
  counts <- if (two) totals else setNames(totals,as.character(gx[[1L]]))
  result <- list(center=mu,original=original,se=sample$se,bands=lapply(ends,function(v)
    matrix(v[,,1L],nrow=nrow(grid),dimnames=list(NULL,c("lower","upper")))),
    critical=raw,critical.units=if(gaussian)"standard deviations"else if(cdf)"CDF"else"density",
    alpha=alpha,B=B,draws=if(gaussian) sample$draws else if(family.size) B else 0L,grid=grid,
    law=if(gaussian)"gaussian"else"inid",correction=if(gaussian)"within-category jackknife"else"stratified-pairs",
    calibration=if(gaussian)"symmetric-sd"else"pairs-percentile",
    sample.size.by.group=counts,structural.endpoints=which(edges),
    scope="fixed-bandwidth conditional levels at displayed categories",
    endpoint.construction=if(gaussian && bounded.density && two)"within-category Gaussian maximum on the protected pointwise scale with linear boundary sensitivity"
                              else if(gaussian && !cdf)"within-category Gaussian maximum, pilot displacement and finite donor range"
                              else if(gaussian)"within-category Gaussian maximum, pilot displacement and empirical CDF references"
                              else if(cdf)"signed pairs percentiles and conditional empirical CDF reference"
                              else if (half.line.pairs) "signed pairs percentiles with linear boundary sensitivity and an endpoint cell-mass reference"
                              else if (fitted.density) "signed pairs percentiles with linear and whole-line boundary sensitivity"
                              else if (bounded.density) "signed pairs percentiles, truncated donor range and linear boundary sensitivity"
                              else "signed pairs percentiles and finite donor range adjustment",
    resolution.limited=if(gaussian) sample$draws>0L && B*alpha<1 else family.size>0 && B*alpha/(2*max(1L,family.size))<1,
    estimated.numerical.bytes=space$bytes)
  if (two) {
    result$grid <- cbind(ex,ey)
    result$category.profiles <- gx
  }
  result
}

# For a density that is linear into the support, the two equal half-bin
# probabilities p1 and p2 give the boundary density (3*p1 - p2)/width.
# Exact count limits protect this mass contrast. Curvature can still introduce bias.
.np_conditional_strata_half_line_limits <- function(ends, at, ix, groups, y,
                                                     face, lower, width, size, alpha) {
  if (!is.finite(width) || width/2 <= 0)
    stop("unrepresentable half-line density reference width", call. = FALSE)
  shown <- unique(ix[at])
  families <- c(pointwise=1L, simultaneous=length(shown), bonferroni=size)
  for (j in shown) {
    target <- at[ix[at] == j]
    distance <- if (lower) y[groups[[j]]] - face else face - y[groups[[j]]]
    near <- sum(distance >= 0 & distance <= width/2)
    next.bin <- sum(distance > width/2 & distance <= width)
    for (scope in names(ends)) {
      ci <- .np_orthant_count_limits(c(near, next.bin), length(distance),
                                      alpha/(4*families[[scope]]))
      upper <- (3*ci[1L,2L] - ci[2L,1L])/width
      lower.bound <- max(0, (3*ci[1L,1L] - ci[2L,2L])/width)
      if (!is.finite(upper) || !is.finite(lower.bound))
        stop("unrepresentable half-line density reference", call. = FALSE)
      if (upper >= lower.bound) {
        ends[[scope]][target,1L,1L] <- pmin(ends[[scope]][target,1L,1L], lower.bound)
        ends[[scope]][target,2L,1L] <- pmax(ends[[scope]][target,2L,1L], upper)
      }
    }
  }
  ends
}

# Moments of the displayed, truncated order-two response kernel in bandwidth
# units. The chi-square identities retain small Gaussian probability masses.
.np_conditional_strata_boundary_moments <- function(kernel, target, bounds, h) {
  left <- (target - bounds[1L]) / h
  right <- (bounds[2L] - target) / h
  if (anyNA(c(left,right)) || any(left < 0 | right < 0))
    stop("stratified density targets must lie on the declared response support", call. = FALSE)
  if (kernel == "gaussian") {
    mass <- (pchisq(left^2, 1) + pchisq(right^2, 1)) / 2
    second <- (pchisq(left^2, 3) + pchisq(right^2, 3)) / 2
    first <- numeric(length(target))
    use <- left != right
    short <- pmin(left[use], right[use])
    long <- pmax(left[use], right[use])
    first[use] <- sign(right[use]-left[use]) * dnorm(short) *
      (-expm1(-.5*(long-short)*(long+short)))
  } else {
    radius <- if (kernel == "uniform") 1 else sqrt(5)
    left <- pmin(left, radius)
    right <- pmin(right, radius)
    partial <- function(z, degree) {
      power <- degree+1L
      if (kernel == "uniform") return(.5*z^power/power)
      (.75/radius)*z^power*(1/power - (z/radius)^2/(power+2L))
    }
    mass <- partial(right,0L)+partial(left,0L)
    first <- partial(right,1L)-partial(left,1L)
    second <- partial(right,2L)+partial(left,2L)
  }
  location <- first/mass
  variance <- second/mass-location^2
  if (any(!is.finite(c(mass, location, variance))) || any(mass<=0 | variance<=0))
    stop("unresolved stratified density boundary kernel moments", call. = FALSE)
  list(mass=mass, location=location, variance=variance)
}

# The difference from the native query-normalized donor is
# K_bounded * mean_z * (mean_z - z) / var_z. Average over the original
# group, including donors whose compact kernel contribution is zero.
.np_conditional_strata_boundary_delta <- function(weight, data, target, h, moments, groups, ix, iy) {
  delta <- numeric(length(ix))
  for (i in which(moments$location[iy] != 0)) {
    row <- iy[i]
    donors <- groups[[ix[i]]]
    w <- weight[row,donors]
    use <- which(w != 0)
    z <- (data[donors[use]]-target[row])/h
    delta[i] <- sum(w[use]*(moments$location[row]-z)) *
      (moments$location[row]/moments$variance[row])/length(donors)
  }
  if (any(!is.finite(delta)))
    stop("unresolved stratified density boundary adjustment", call. = FALSE)
  delta
}

# Aggregate conditional delete-one variation within each displayed factor
# level. One Gaussian multiplier per training observation is shared across the
# panel. Replay that same draw stream when the memory limit requires tiling.
.np_conditional_strata_gaussian_workspace <- function(n, m, nx, ny, B, joint) {
  resident <- 8 * (14 * as.double(n) * (nx + ny) + 16 * m + 6 * B +
                   if (joint) 6 * as.double(n) * 32 else 0)
  per.target <- 8 * (4 * as.double(n) + if (joint) 7 * as.double(B) else 1)
  tile <- floor(min(128, m, (256 * 1024^2 - resident) / per.target))
  if (!is.finite(tile) || tile < 1)
    stop("stratified Gaussian CDF exceeds the 256 MiB numerical workspace", call. = FALSE)
  list(tile = as.integer(tile), bytes = resident + tile * per.target)
}

.np_conditional_strata_gaussian <- function(signed, center, groups, ix, iy, B, joint, tile) {
  n <- ncol(signed)
  m <- length(center)
  se <- numeric(m)
  maxima <- numeric(if (joint) B else 1L)
  start <- end <- NULL
  for (first in seq.int(1L, m, by = tile)) {
    at <- seq.int(first, min(m, first + tile - 1L))
    if (joint) factors <- matrix(0, length(at), n)
    for (i in seq_along(at)) {
      target <- at[i]
      idx <- groups[[ix[target]]]
      centered <- signed[iy[target], idx] - center[target]
      scale <- max(abs(centered))
      if (!is.finite(scale))
        stop("undefined within-category Gaussian CDF contribution", call. = FALSE)
      if (scale > 0) {
        scaled <- centered / scale
        length.scaled <- sqrt(sum(scaled^2))
        ng <- length(idx)
        se[target] <- scale * (length.scaled / sqrt(as.double(ng) * (ng - 1)))
        if (se[target] == 0)
          stop("within-category Gaussian CDF scale is unrepresentable", call. = FALSE)
        if (joint) factors[i, idx] <- scaled / length.scaled
      }
    }
    if (joint && any(se[at] > 0)) {
      if (is.null(start)) {
        start <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
        .np_bias_replay_check("gaussian", 1L, m > tile, seed = start)
      }
      stream <- .np_bias_stream(start, .np_bias_process_draws(factors, B, "gaussian", 1L))
      if (!is.null(end) && !identical(stream$end, end))
        stop("stratified Gaussian CDF draw stream diverged across tiles", call. = FALSE)
      end <- stream$end
      maxima <- pmax(maxima, apply(abs(stream$value), 2L, max))
    }
  }
  if (!is.null(end)) assign(".Random.seed", end, .GlobalEnv)
  list(se = se, maxima = maxima, draws = if (is.null(end)) 0L else B)
}
