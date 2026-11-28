# Uniform GNN equivalent-density kernel with a strict native support face.
.np_udens_nn_pairs_prepare <- function(bws, x, method, law, center, calibration) {
  ann <- identical(bws[["type", exact=TRUE]], "adaptive_nn")
  beta <- identical(bws[["ckertype",exact=TRUE]], "beta")
  degree <- bws[["ckerorder",exact=TRUE]]
  higher <- isTRUE(bws[["ckertype",exact=TRUE]] %in% c("gaussian","epanechnikov")) &&
    isTRUE(degree %in% c(4L,6L,8L))
  estimated.range <- beta && identical(bws[["ckerbound",exact=TRUE]], "range")
  radial.bounds <- !beta && isTRUE(degree==2L) &&
    isTRUE(bws[["ckerbound",exact=TRUE]] %in% c("fixed","range")) &&
    any(is.finite(c(bws$ckerlb,bws$ckerub)))
  literal <- identical(calibration,"normal-sd") && ann && isTRUE(degree==2L) &&
    identical(bws$ckerbound,"none") && bws$ckertype %in% c("gaussian","uniform")
  paired.sd <- (isTRUE(degree==2L) || higher) && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd"))
  if (!identical(center, "bias-corrected") || !identical(method, "bootstrap") ||
      !identical(law, "inid") || (!identical(calibration, "pairs-percentile") && !paired.sd && !literal) ||
      !inherits(bws, "bandwidth") || !bws$type %in% c("generalized_nn","adaptive_nn") ||
      !bws$ckertype %in% c("gaussian","uniform","beta","epanechnikov") || !(isTRUE(degree == 2L) || higher) ||
      !(radial.bounds || estimated.range || identical(bws$ckerbound,if (beta) "fixed" else "none")) || !is.data.frame(x) || ncol(x) != 1L ||
      !is.numeric(x[[1L]]) || nrow(x) < 4L || any(!is.finite(x[[1L]])) ||
      anyDuplicated(x[[1L]]))
    stop("nearest-pairs density requires corrected iid percentiles or a qualified paired SD envelope, one untied continuous coordinate, and a qualified kernel order, neighbour mode and support", call. = FALSE)
  geometry <- .np_udens_nn_density_geometry(bws,x,ann,beta)
  if (estimated.range && paired.sd && geometry$rank <= 5L)
    stop("sample-range beta pairs SD bands require a fitted neighbour count above five", call. = FALSE)
  result <- list(x = x, order = geometry$order, rank = geometry$rank, n = nrow(x), kernel = bws$ckertype, nn.density = TRUE,
       ann=ann, bounds=geometry$bounds, two.scale=ann || beta, kernel.order=if(higher) degree,
       plot.calibration = calibration, plot.law = "inid")
  if (radial.bounds) {
    bounds <- c(bws$ckerlb,bws$ckerub)
    if(length(bounds)!=2L || anyNA(bounds) || bounds[1L]>=bounds[2L] ||
        any(x[[1L]]<bounds[1L] | x[[1L]]>bounds[2L]))
      stop("invalid fitted support for bounded nearest-neighbour density",call.=FALSE)
    result$bounds <- bounds
    result$two.scale <- TRUE
    result$bounded.radial <- TRUE
    result$empirical.bounds <- identical(bws$ckerbound,"range")
  }
  if (estimated.range) result$estimated.range <- TRUE
  result
}

.np_udens_nn_density_geometry <- function(bws,x,ann,beta) {
  bounds <- if (beta) {
    v <- c(bws[["ckerlb",exact=TRUE]],bws[["ckerub",exact=TRUE]])
    if (length(v)!=2L || !is.finite(diff(v)) || diff(v)<=0 ||
        any(x[[1L]]<=v[1L] | x[[1L]]>=v[2L]))
      stop("beta nearest-pairs density needs observations strictly inside known finite support",call.=FALSE)
    v
  }
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(.np_physical_bandwidth(bws)),
                as.integer(nrow(x)), PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  if (length(rank$lookup) != 1L || rank$extended || rank$distance.scale != 1 ||
      rank$lookup <= 2L || rank$lookup + as.integer(ann) > nrow(x))
    stop("nearest-pairs density requires an unscaled count above two for finite inverse-radius variance", call. = FALSE)
  list(order=order(x[[1L]]),rank=rank$lookup,bounds=bounds)
}

.np_udens_uniform_nn_value <- function(plan, counts, scale = 1, corrected = TRUE) {
  counts <- counts[plan$order]
  x <- plan$sorted[counts > 0L]
  weights <- counts[counts > 0L]
  sorted <- rep.int(x, weights)
  radius <- scale * .np_marginal_nn_radius(sorted, plan$grid, plan$rank)
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("nearest-pairs density has a zero or nonfinite physical radius on the requested grid", call. = FALSE)
  delta <- outer(plan$grid, x, "-")
  inside <- abs(delta) < radius
  if (corrected) {
    # Evaluate the polynomial only inside its support, including when
    # magnitudes outside the window exceed the representable squared ratio.
    k <- delta
    k[] <- 0
    rows <- row(delta)[inside]
    k[inside] <- (9 - 15 * (delta[inside]/radius[rows])^2)/8
  } else k <- .5 * inside
  val <- drop(k %*% weights)/(length(sorted)*radius)
  if (any(!is.finite(val))) stop("nearest-pairs density is not representable", call. = FALSE)
  val
}

.np_udens_nn_pairs_public <- function(state, grid, alpha, B, band) {
  if (!is.data.frame(grid) || ncol(grid) != 1L || !nrow(grid) ||
      !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
      (!is.null(state$bounds) && any(grid[[1L]]<state$bounds[1L] | grid[[1L]]>state$bounds[2L])))
    stop("invalid univariate nearest-pairs density grid", call. = FALSE)
  bands <- if (identical(band, "all")) c("pointwise", "simultaneous", "bonferroni") else band
  literal <- identical(band,"pmzsd") && isTRUE(state$ann) && is.null(state[["kernel.order",exact=TRUE]]) &&
    ((identical(state$plot.calibration,"normal-sd") && identical(state$plot.law,"inid")) ||
     (identical(state$kernel,"uniform") && identical(state$plot.law,"gaussian") &&
       (all(is.infinite(state$bounds)) || identical(state$empirical.bounds,FALSE))))
  if ((!literal && !all(bands %in% c("pointwise", "simultaneous", "bonferroni"))) ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("invalid nearest-pairs density scope or confidence level", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "nearest-pairs density draws")
  if (B < 2L) stop("nearest-pairs density requires at least two draws", call. = FALSE)
  requested <- if (identical(state$plot.law,"gaussian") && (literal || identical(band,"pointwise"))) 1L else B
  workspace <- .np_marginal_nn_workspace(state$n, nrow(grid), requested)
  plan <- list(sorted = state$x[[1L]][state$order], order = state$order, grid = grid[[1L]],
               rank = state$rank, kernel = state$kernel, density = TRUE,
               ann=state$ann, bounds=state$bounds, two.scale=state$two.scale)
  if (literal)
    return(.np_udens_nn_literal_point(plan,state$plot.law,alpha,B,workspace))
  if (identical(state$plot.law,"gaussian"))
    return(.np_udens_nn_plot_result(.np_udens_nn_gaussian_inference(plan,alpha,B,bands,state$empirical.bounds),band))
  if (isTRUE(state[["bounded.radial",exact=TRUE]]))
    return(.np_udens_nn_plot_result(.np_udens_bounded_nn_inference(
      plan,state$empirical.bounds,alpha,B,bands,workspace,state$plot.calibration),band))
  if (!is.null(state[["kernel.order",exact=TRUE]])) {
    plan$kernel.order <- state$kernel.order
    inference <- if (isTRUE(state[["ordered.radial",exact=TRUE]])) {
      ones <- rep.int(1L,state$n)
      center <- .np_udens_signed_nn_value(plan,ones)
      observed <- .np_udens_signed_nn_value(plan,ones,corrected=FALSE)
      .np_udens_ordered_gnn_inference(state,plan,center,observed,observed,observed,workspace,alpha,B,bands)
    } else .np_udens_signed_nn_inference(plan,workspace,alpha,B,bands,state$plot.calibration)
    return(.np_udens_nn_plot_result(inference,band))
  }
  ones <- rep.int(1L, state$n)
  gaussian <- identical(plan$kernel, "gaussian")
  compact <- !isTRUE(plan$two.scale) && identical(plan$kernel,"epanechnikov")
  alternative <- NULL
  two.scale <- isTRUE(state$two.scale)
  if (two.scale) {
    mu <- .np_udens_nn_two_scale(plan,ones)
    obs <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE)
    pilot <- .np_udens_nn_two_scale(plan,ones,scale=1/sqrt(2))
    alternative <- 2*mu-pilot
  } else if (compact) {
    fit <- .np_udens_epa_gnn_moments(plan,ones,observed=TRUE)
    smaller <- .np_udens_epa_gnn_moments(plan,ones,scale=1/sqrt(2),observed=TRUE)
    mu <- fit$center; obs <- fit$original; pilot <- smaller$center
    alternative <- fit$signed
  } else if (gaussian) {
    fit <- .np_udens_gaussian_nn_value(plan, ones, components = TRUE)
    mu <- fit$quadratic
    obs <- fit$original
    alternative <- fit$linear
    pilot <- .np_udens_gaussian_nn_value(plan, ones, scale = 1/sqrt(2))
  } else {
    mu <- .np_udens_uniform_nn_value(plan, ones)
    obs <- .np_udens_uniform_nn_value(plan, ones, corrected = FALSE)
    pilot <- .np_udens_uniform_nn_value(plan, ones, scale = 1/sqrt(2))
  }
  if (isTRUE(state[["ordered.radial",exact=TRUE]])) {
    inference <- .np_udens_ordered_gnn_inference(state, plan, mu, obs, pilot,
      if (is.null(alternative)) mu else alternative, workspace, alpha, B, bands)
    return(.np_udens_nn_plot_result(inference,band))
  }
  m <- length(mu)
  estimated.range <- isTRUE(state[["estimated.range",exact=TRUE]])
  radial.sd <- !two.scale && isTRUE(state$plot.calibration %in% c("symmetric-sd","asymmetric-sd"))
  size <- length(unique(plan$grid))
  spacing <- if (estimated.range) .np_udens_empirical_spacing(plan$sorted, plan$grid, alpha, size)
  paired.sd <- isTRUE(state$plot.calibration %in% c("symmetric-sd","asymmetric-sd"))
  if (paired.sd) {
    draws <- .np_marginal_nn_pairs_draws(plan,B,workspace)
    asymmetric <- identical(state$plot.calibration,"asymmetric-sd")
    if (radial.sd) {
      radius <- .np_marginal_nn_radius(plan$sorted,plan$grid,plan$rank)
      reference <- function(level) {
        if (compact) return(.np_udens_epa_reference(fit,smaller,state$n,plan$rank,level))
        probability <- qbeta(c(level/2,1-level/2),plan$rank,state$n+1L-plan$rank)
        limits <- outer(1/(2*radius),probability)
        if (gaussian) {
          limits[,1L] <- pmin(limits[,1L],alternative)
          limits[,2L] <- pmax(limits[,2L],alternative)
        }
        limits
      }
      local <- reference(alpha)
    } else local <- if (estimated.range) spacing$point else .np_udens_nn_spacing(plan,state$n,alpha)
    sample <- .np_udens_nn_sd_limits(draws,mu,pilot,local,alpha,bands,asymmetric,size)
    widths <- sample$widths
    if (radial.sd && "bonferroni" %in% bands) {
      bounds <- reference(alpha/size)
      gap <- abs(mu-pilot)
      widths$bonferroni[,1L,1L] <- pmin(widths$bonferroni[,1L,1L],bounds[,1L]-gap)
      widths$bonferroni[,2L,1L] <- pmax(widths$bonferroni[,2L,1L],bounds[,2L]+gap)
    }
  } else {
    sample <- .np_marginal_nn_pairs_sample(plan, B, alpha, mu, rep(FALSE, m), workspace,standardized=two.scale,
      partial=estimated.range, family.size=size)
    if (any(!is.finite(sample$se)) || any(sample$se <= 0))
      stop("nearest-pairs density has unresolved bootstrap variation", call. = FALSE)
    joint <- sample$raw
    local.mass <- NULL
    if (two.scale) {
      # At fixed x and fixed count the enclosed probability has a beta order
      # statistic law. Dividing by window length describes a local average.
      local.mass <- if (estimated.range) spacing$point else .np_udens_nn_spacing(plan,state$n,alpha)
      gap <- abs(mu-pilot)
      local.mass <- cbind(local.mass[,1L]-gap,local.mass[,2L]+gap)
      joint <- if (estimated.range) sample$standardized*sqrt(sample$se) else pmax(joint,sample$standardized*sample$se)
    }
    widths <- .np_marginal_nn_pairs_limits(mu, pilot, sample$cuts, joint, bands, alpha, score=local.mass,
                                          alternative = alternative)
  }
  if (estimated.range) {
    gap <- abs(mu-pilot)
    for (scope in intersect(names(widths), c("simultaneous", "bonferroni"))) {
      widths[[scope]][,1L,1L] <- pmin(widths[[scope]][,1L,1L], spacing$joint[,1L]-gap)
      widths[[scope]][,2L,1L] <- pmax(widths[[scope]][,2L,1L], spacing$joint[,2L]+gap)
    }
  }
  if (paired.sd && (radial.sd || estimated.range) && !asymmetric) {
    widths <- lapply(widths,function(v) {
      half <- pmax(mu-v[,1L,1L],v[,2L,1L]-mu)
      v[,1L,1L] <- mu-half
      v[,2L,1L] <- mu+half
      v
    })
  }
  if (compact && !radial.sd) {
    p <- .np_udens_epa_reference(fit,smaller,state$n,plan$rank,alpha)
    for (scope in names(widths)) {
      w <- if (scope=="bonferroni") .np_udens_epa_reference(fit,smaller,state$n,plan$rank,alpha/size) else p
      widths[[scope]][,1L,1L] <- pmin(widths[[scope]][,1L,1L],w[,1L],p[,1L])
      widths[[scope]][,2L,1L] <- pmax(widths[[scope]][,2L,1L],w[,2L],p[,2L])
    }
  }
  resolution <- if (paired.sd)
    .np_band_resolution(B,rep("density",size),alpha,rep(TRUE,size),bands)
  else .np_marginal_nn_resolution(B,size,alpha,bands,"density")
  .np_band_resolution_warn(resolution)
  inference <- list(center = mu, original.center = obs, se = sample$se, bands = widths,
    resolution = resolution, settings = list(construction = paste(state$kernel, if (isTRUE(state$ann)) "adaptive-NN" else "generalized-NN","density pairs percentiles"),
    correction = if (two.scale) "signed two-scale nearest-neighbour density" else if (compact) "Epanechnikov local log-linear density" else if (gaussian) "Gaussian local log-quadratic density" else "fourth-order uniform equivalent density", calibration = "pairs-percentile",
    law = "inid", alpha = alpha, B = B, draws = B, critical = sample$raw,
    critical.units = "density", family = "requested finite univariate density grid",
    endpoint.construction = "signed percentiles with physical-radius sensitivity and a joint raw maximum",
    bandwidth.procedure = list(rule = "fixed fitted count, physical radii recomputed in every draw")))
  if (compact)
    inference$settings$endpoint.construction <- "local exponential tilt, signed equivalent-kernel and spacing references with a finite-grid raw maximum"
  if (two.scale) {
    inference$settings$standardized.critical <- sample$standardized
    inference$settings$endpoint.construction <- "paired signed percentiles, symmetric pilot displacement, local probability per window length, and joint raw and standardized maxima"
  }
  if (estimated.range && !paired.sd) {
    inference$settings$critical <- sample$standardized
    inference$settings$standardized.critical <- NULL
    inference$settings$critical.units <- "square root of density units"
    inference$settings$endpoint.construction <- "paired percentiles, partially standardized panel maximum and sample-range spacing references"
  }
  if (estimated.range)
    inference$settings$bandwidth.procedure$rule <- "fitted count and fitted beta support held fixed; radii recomputed within each complete pairs resample"
  if (paired.sd) {
    inference$settings$construction <- paste(state$kernel, if (state$ann) "adaptive-NN" else "generalized-NN",
                                              "density paired bootstrap SD envelope")
    inference$settings$calibration <- state$plot.calibration
    inference$settings$standardized.critical <- sample$standardized
    inference$settings$endpoint.construction <- "inverted marginal bootstrap errors, raw and scaled finite-grid maxima, pilot and local spacing"
  }
  .np_udens_nn_plot_result(inference,band)
}

.np_udens_nn_literal_point <- function(plan,law,alpha,B,workspace) {
  range <- quantile(plan$sorted,c(.1,.9),names=FALSE)
  if (any(plan$grid<range[1L] | plan$grid>range[2L]))
    stop("adaptive density normal-SD requires targets between the sample deciles; use xtrim=.1",call.=FALSE)
  ones <- rep.int(1L,length(plan$sorted))
  center <- .np_udens_nn_two_scale(plan,ones)
  original <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE)
  deletion <- identical(law,"gaussian")
  if (deletion) {
    factor <- .np_marginal_nn_jackknife(plan,.np_udens_nn_corrected_rows,"density")
    se <- sqrt(rowSums(factor^2))
  } else {
    draws <- .np_marginal_nn_pairs_draws(plan,B,workspace)
    se <- apply(draws,1L,sd)
  }
  if (any(!is.finite(se)) || any(se<=0))
    stop("adaptive density normal-SD has unresolved interior variation",call.=FALSE)
  inference <- list(center=center,original.center=original,se=se,bands=list(),settings=list(
    construction="pointwise normal interval for two-scale adaptive density",
    endpoint.construction=if (deletion) "normal quantile times the complete deletion SD" else
      "normal quantile times the independent pairs SD",
    law=law,calibration="normal-quantile",alpha=alpha,B=if(deletion)0L else B,draws=if(deletion)0L else B,
    bandwidth.procedure=list(rule="fixed fitted count with recomputed physical radii")))
  .np_udens_nn_plot_result(.np_plot_bias_normal(inference,alpha),"pmzsd")
}

.np_udens_nn_plot_result <- function(inference,band) {
  mu <- inference$center
  all <- lapply(inference$bands, function(v) cbind(mu-v[, 1L, 1L], v[, 2L, 1L]-mu))
  list(boot.err = cbind(all[[if (band == "all") "pointwise" else band]], mu),
       boot.all.err = if (band == "all") all, inference = inference, bxp = list())
}


# Under a Gaussian window the local log-quadratic likelihood equations
# match the first two tilted moments. Centering the variance explicitly also
# avoids subtracting nearly equal raw second moments on a sparse tail.
.np_udens_gaussian_nn_value <- function(plan, counts, scale = 1, components = FALSE) {
  multiplicity <- counts[plan$order]
  keep <- multiplicity > 0L
  x <- plan$sorted[keep]
  multiplicity <- multiplicity[keep]
  sample <- rep.int(x, multiplicity)
  radius <- scale*.np_marginal_nn_radius(sample, plan$grid, plan$rank)
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("nearest-pairs density has a zero or nonfinite physical radius on the requested grid", call. = FALSE)
  u <- outer(plan$grid, x, function(g, donor) donor-g)/radius
  weight <- sweep(dnorm(u), 2L, multiplicity, "*")
  mass <- rowSums(weight)
  if (any(!is.finite(mass) | mass <= 0))
    stop("Gaussian local log-density has unresolved tilted mass", call. = FALSE)
  # An underflowed tail contributes zero to both Gaussian moments.
  u[weight == 0] <- 0
  tilt <- rowSums(weight*u)/mass
  variance <- rowSums(weight*(u-tilt)^2)/mass
  if (any(!is.finite(variance) | variance <= 0))
    stop("Gaussian local log-density has unresolved tilted variance", call. = FALSE)
  original <- (mass/length(sample))/radius
  quadratic <- exp(log(original) - .5*log(variance) - .5*(tilt/sqrt(variance))^2)
  if (any(!is.finite(original) | !is.finite(quadratic)))
    stop("Gaussian local log-density is not representable", call. = FALSE)
  if (components) list(quadratic = quadratic, linear = original*exp(-.5*tilt^2), original = original)
  else quadratic
}


# Signed two-scale evaluation uses the same physical neighbour and sample as
# the native second-order fit. Adaptive radii belong to individual donors.
.np_udens_nn_two_scale <- function(plan, counts, scale = 1, corrected = TRUE, donor.rows = FALSE) {
  counts <- counts[plan$order]
  keep <- counts > 0L
  x <- plan$sorted[keep]
  weights <- counts[keep]
  sample <- rep.int(x, weights)
  g <- plan$grid
  radius <- scale*.np_marginal_nn_radius(sample, if (plan$ann) x else g,
                                           plan$rank + as.integer(plan$ann))
  if (any(!is.finite(radius) | radius<=0))
    stop("nearest-pairs density has a zero or nonfinite physical radius",call.=FALSE)
  delta <- outer(g,x,"-")
  layer <- function(h) {
    if (identical(plan$kernel,"beta")) {
      width <- diff(plan$bounds)
      precision <- (width/h)^2
      if (any(!is.finite(precision) | precision<=0))
        stop("beta density concentration is not representable",call.=FALSE)
      values <- matrix(0,length(g),length(x))
      left <- (g-plan$bounds[1L])/width
      right <- (plan$bounds[2L]-g)/width
      donor <- (x-plan$bounds[1L])/width
      for (j in seq_along(g)) {
        p <- if (plan$ann) precision else precision[j]
        values[j,] <- dbeta(donor,1+left[j]*p,1+right[j]*p)/width
      }
      return(values)
    }
    if (!is.null(plan$bounds))
      return(.np_udens_radial_nn_weights(plan,x,delta,h))
    u <- sweep(delta,2L,h,"/")
    k <- switch(plan$kernel,
      gaussian=dnorm(u),
      epanechnikov=.75/sqrt(5)*pmax(0*u,1-(u/sqrt(5))^2),
      uniform=.5*sweep(abs(delta),2L,h,"<"))
    sweep(k,2L,h,"/")
  }
  donor <- layer(radius)
  if (corrected) donor <- 2*donor-layer(sqrt(2)*radius)
  if (donor.rows) {
    # The ordered time-group pilot uses each original observation exactly once.
    if (any(counts != 1L))
      stop("ordered density pilot requires the original sample",call.=FALSE)
    return(donor[,order(plan$order),drop=FALSE])
  }
  val <- drop(donor %*% weights)/length(sample)
  if (any(!is.finite(val))) stop("two-scale neighbour density is not representable",call.=FALSE)
  val
}

# An estimated support determines the fitted beta kernel. The local probability
# reference allows the true support to extend past the observed extremes.
.np_udens_empirical_spacing <- function(x, grid, alpha, size) {
  n <- length(x)
  k <- max(4L, ceiling(sqrt(n)))
  radius <- .np_marginal_nn_radius(x, grid, k)
  extent <- range(x)
  if (any(grid < extent[1L] | grid > extent[2L]))
    stop("sample-range beta density inference requires targets in the observed range", call. = FALSE)
  intersection <- pmin(extent[2L], grid+radius) - pmax(extent[1L], grid-radius)
  if (any(!is.finite(radius) | radius <= 0 | !is.finite(intersection) | intersection <= 0))
    stop("sample-range beta density has unresolved local spacing", call. = FALSE)
  endpoint <- grid == extent[1L] | grid == extent[2L]
  limits <- function(level) {
    mass <- qbeta(c(level/2, 1-level/2), k, n-k+1L)
    lower <- mass[1L]/(2*radius)
    lower[endpoint] <- 0
    cbind(lower, mass[2L]/intersection)
  }
  list(point = limits(alpha), joint = limits(alpha/size))
}
