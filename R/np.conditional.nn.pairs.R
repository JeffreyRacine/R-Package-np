# Adaptive-NN paired observations. Radii belong to donors and exclude one
# occurrence of that donor in the original or repeated training frame.
.np_conditional_bounded_radial_x2 <- function(bws, gaussian, cdf, independent = FALSE) {
  if (!bws$type %in% c("generalized_nn", "adaptive_nn") ||
      !identical(bws$cykertype, "gaussian") ||
      !bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform") ||
      !bws$cxkerbound %in% c("fixed", "range"))
    return(FALSE)
  lower <- bws[["cxkerlb"]]
  upper <- bws[["cxkerub"]]
  if (length(lower) != 2L || length(upper) != 2L || anyNA(c(lower, upper)) ||
      any(lower >= upper))
    return(FALSE)
  finite <- is.finite(lower) & is.finite(upper)
  if (independent && identical(bws$cxkertype, "gaussian") &&
      identical(bws$cxkerbound, "fixed") && sum(finite) == 1L)
    return(TRUE)
  two.sided <- all(finite)
  if (!two.sided && !all(xor(is.finite(lower), is.finite(upper))))
    return(FALSE)
  adaptive <- identical(bws$type, "adaptive_nn")
  switch(bws$cxkertype,
         gaussian = TRUE,
         epanechnikov = gaussian || (!adaptive && !cdf),
         uniform = !cdf && gaussian && (adaptive || two.sided))
}

.np_conditional_nn_bounded_radial_y2 <- function(bws, cdf, gaussian) {
  if (!identical(bws$cxkertype, "gaussian") ||
      !bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") ||
      !bws$cykerbound %in% c("fixed", "range"))
    return(FALSE)
  bounds <- c(bws$cykerlb, bws$cykerub)
  if (length(bounds) != 2L || anyNA(bounds) || bounds[1L] >= bounds[2L] ||
      !any(is.finite(bounds)) ||
      (identical(bws$cykerbound, "range") && !all(is.finite(bounds))))
    return(FALSE)
  xl <- bws[["cxkerlb"]]
  xu <- bws[["cxkerub"]]
  if (!identical(as.double(xl), c(-Inf, -Inf)) || !identical(as.double(xu), c(Inf, Inf))) {
    if (!bws$cxkerbound %in% c("fixed", "range") || length(xl) != 2L || length(xu) != 2L ||
        anyNA(c(xl, xu)) || any(xl >= xu))
      return(FALSE)
    finite <- is.finite(xl) & is.finite(xu)
    if (!all(finite) &&
        !(identical(bws$cxkerbound, "fixed") && all(xor(is.finite(xl), is.finite(xu)))))
      return(FALSE)
    if (gaussian || cdf || identical(bws$type, "generalized_nn")) return(TRUE)
    # In these adaptive-density combinations an iid draw collapsed a fitted
    # radius on the saved cross-validated fits. Other interval laws are independent.
    if (!identical(bws$cxkerbound, "range") &&
        identical(bws$cykerbound, "range") && identical(bws$cykertype, "epanechnikov"))
      return(FALSE)
    if (!all(finite) && all(is.finite(bounds)) && identical(bws$cykertype, "gaussian"))
      return(FALSE)
    return(TRUE)
  }
  # Repeated observations can collapse a fitted donor radius. The saved
  # two-sided density failures occur on a conditioning coordinate.
  gaussian || identical(bws$type, "generalized_nn") || cdf || identical(bws$cykertype, "uniform") ||
    !all(is.finite(bounds))
}

# The fitted beta faces belong to the sample, so their population uncertainty
# remains in the local reference. Pairs have separate eligibility checks.
.np_conditional_fitted_beta_gaussian_y2 <- function(bws, gaussian) {
  bounds <- c(bws[["cykerlb"]], bws[["cykerub"]])
  gaussian && identical(bws[["cykertype"]], "beta") &&
    identical(bws[["cykerbound"]], "range") && length(bounds) == 2L &&
    all(is.finite(bounds)) && is.finite(diff(bounds)) && bounds[1L] < bounds[2L] &&
    identical(bws[["cxkertype"]], "gaussian") &&
    identical(as.double(bws[["cxkerlb"]]), c(-Inf, -Inf)) &&
    identical(as.double(bws[["cxkerub"]]), c(Inf, Inf))
}

# Kernel combinations with qualified pointwise and joint proper CDF surfaces.
.np_conditional_nn_cdf_projection <- function(bws, xb, yb) {
  x <- bws$cxkertype
  y <- bws$cykertype
  whole.x <- identical(bws$cxkerbound, "none") && !any(is.finite(xb))
  whole.y <- identical(bws$cykerbound, "none") && !any(is.finite(yb))
  known.x <- identical(x, "beta") && identical(bws$cxkerbound, "fixed")
  if (identical(y, "beta") && identical(bws$cykerbound, "fixed"))
    return(known.x || (whole.x && x %in% c("gaussian", "epanechnikov", "uniform")))
  if (known.x)
    return(whole.y && y %in% c("gaussian", "epanechnikov", "uniform"))
  if (identical(x, "gaussian") && identical(y, "gaussian") && whole.y &&
      identical(bws$cxkerbound, "fixed") && any(is.finite(xb)))
    return(TRUE)
  if (!whole.x || !whole.y)
    return(FALSE)
  radial <- c("gaussian", "epanechnikov", "uniform")
  x %in% radial && y %in% radial
}

.np_conditional_ann_admit <- function(bws, method, law, calibration, gradients, quantreg, proper, gaussian = FALSE, cdf = FALSE) {
  spec <- npConditionalRegEngineSpec(bws, where = "conditional adaptive-NN pairs")
  if (bws$xndim == 2L) {
    paired.sd <- isTRUE(calibration %in% c("symmetric-sd", "asymmetric-sd"))
    pairs <- !gaussian && identical(method, "bootstrap") && identical(law, "inid") &&
      (identical(calibration, "default") || paired.sd)
    jackknife <- gaussian && identical(method, "asymptotic") && identical(calibration, "default")
    response.bounds <- c(bws$cykerlb, bws$cykerub)
    radial.response <- bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") &&
      !any(is.finite(response.bounds))
    beta.response <- identical(bws$cykertype, "beta") &&
      identical(bws$cykerbound, "fixed") && length(response.bounds) == 2L &&
      all(is.finite(response.bounds)) && is.finite(diff(response.bounds)) && diff(response.bounds) > 0
    known.beta.x <- identical(bws$cxkertype, "beta") && identical(bws$cxkerbound, "fixed") &&
      length(bws$cxkerlb) == 2L && length(bws$cxkerub) == 2L &&
      all(is.finite(bws$cxkerlb)) && all(is.finite(bws$cxkerub)) &&
      all(is.finite(bws$cxkerub - bws$cxkerlb)) && all(bws$cxkerub > bws$cxkerlb)
    unbounded.x <- bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform") &&
      !any(is.finite(c(bws$cxkerlb, bws$cxkerub)))
    adaptive <- identical(bws$type, "adaptive_nn")
    if (known.beta.x) {
      kernel.pair <- beta.response || (radial.response &&
        (!identical(bws$cykertype, "epanechnikov") || gaussian || cdf || !adaptive))
    } else if (.np_conditional_fitted_beta_gaussian_y2(bws, gaussian)) {
      kernel.pair <- TRUE
    } else if (beta.response) {
      # Some compact predictor resamples have no conditioning mass. Only the
      # verified laws and profiles can use these combinations.
      kernel.pair <- unbounded.x && switch(bws$cxkertype,
        gaussian = TRUE,
        epanechnikov = gaussian || adaptive,
        uniform = if (adaptive) cdf || gaussian else !cdf)
    } else {
      kernel.pair <- (radial.response && (unbounded.x ||
        .np_conditional_bounded_radial_x2(bws, gaussian, cdf, independent = TRUE))) ||
        ((pairs || jackknife) && .np_conditional_nn_bounded_radial_y2(bws, cdf, gaussian))
    }
    if ((pairs || jackknife) && !isTRUE(gradients) && !isTRUE(quantreg) &&
        !isTRUE(proper) && bws$type %in% c("adaptive_nn", "generalized_nn") &&
        identical(bws$regtype, "lc") && identical(spec$reg.engine, "lc") &&
        bws$xncon == 2L && bws$yndim == 1L && bws$yncon == 1L &&
        kernel.pair &&
        !(cdf && identical(bws$cxkertype, "uniform") && identical(bws$type, "generalized_nn") &&
          !jackknife) &&
        bws$cxkerorder == 2L && bws$cykerorder == 2L)
      return(TRUE)
    stop("two-predictor conditional neighbour inference requires a documented second-order kernel and support combination, local-constant levels and a qualified Gaussian or independent-pairs interval", call. = FALSE)
  }
  beta <- identical(bws$cykertype, "beta")
  bounds <- c(bws$cykerlb, bws$cykerub)
  xb <- c(bws$cxkerlb, bws$cxkerub)
  bounded.y <- !beta && isTRUE(calibration %in% c("default", "symmetric-sd", "asymmetric-sd")) &&
    bws$cykerbound %in% c("fixed", "range") && length(bounds) == 2L &&
    !anyNA(bounds) && bounds[1L] < bounds[2L] && any(is.finite(bounds))
  unbounded.radial.y <- (identical(bws$cykertype, "gaussian") && !any(is.finite(bounds))) ||
    (bws$cykertype %in% c("epanechnikov", "uniform") && identical(as.double(bounds), c(-Inf, Inf)))
  paired.sd <- identical(method, "bootstrap") && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd"))
  bounded.radial <- (gaussian || paired.sd || (identical(calibration, "default") && (unbounded.radial.y || bounded.y || beta))) &&
    bws$cxkerbound %in% c("fixed", "range") && length(xb) == 2L &&
    !anyNA(xb) && xb[1L] < xb[2L]
  x.allowed <- if (identical(bws$cxkertype, "beta"))
    bws$cxkerbound %in% c("fixed", "range") && length(xb)==2L &&
      all(is.finite(xb)) && is.finite(diff(xb)) && diff(xb)>0
  else bws$cxkertype %in% c("gaussian","epanechnikov","uniform") && (!any(is.finite(xb)) || bounded.radial)
  sample.range <- beta && identical(bws$cykerbound,"range") &&
    bws$cxkertype %in% c("gaussian","epanechnikov","uniform","beta")
  allowed.law <- if (gaussian) identical(method,"asymptotic") && identical(calibration,"default") else
    identical(method,"bootstrap") && identical(law,"inid")
  projection.allowed <- !isTRUE(proper) || (cdf && !gaussian && identical(calibration, "default") &&
    identical(bws$regtype, "lc") && .np_conditional_nn_cdf_projection(bws, xb, bounds))
  if (!allowed.law || !projection.allowed ||
      (!identical(calibration, "default") && !paired.sd) || isTRUE(gradients) || isTRUE(quantreg) ||
      !(bws$type %in% c("adaptive_nn", "generalized_nn")) || !.np_conditional_scalar_level(bws, spec) ||
      bws$xndim != 1L || bws$yndim != 1L || bws$xncon != 1L || bws$yncon != 1L ||
      bws$cxkerorder != 2L || bws$cykerorder != 2L || !x.allowed ||
      !bws$cykertype %in% c("gaussian", "epanechnikov", "uniform", "beta") ||
      (if (beta) (!identical(bws$cykerbound, "fixed") && !sample.range) || length(bounds)!=2L ||
        any(!is.finite(bounds)) || !is.finite(diff(bounds)) || diff(bounds)<=0
       else any(is.finite(bounds)) && !bounded.y))
    stop("conditional nearest-pairs requires adaptive NN or generalized NN, Gaussian2, Epanechnikov2, uniform or finite beta2 X (fitted radial predictor bounds are also supported with a finite beta response), Gaussian2, Epanechnikov2, uniform or finite-support beta2 Y, local-constant levels and qualified independent pairs intervals", call. = FALSE)
  TRUE
}

.np_conditional_ann_donors <- function(plan, counts) {
  keep <- counts > 0L
  radius <- function(v, order, k) {
    ix <- order[keep[order]]
    sorted <- rep.int(v[ix], counts[ix])
    .np_marginal_nn_radius(sorted, v[keep], k + 1L)
  }
  rx <- radius(plan$x, plan$ox, plan$rank[1L])
  if (!is.null(plan$conditioning.distance.scale)) {
    rx <- rx*plan$conditioning.distance.scale
    if (any(!is.finite(sqrt(2)*rx)))
      stop("unrepresentable extended conditioning radius at the ordered pilot bandwidth",call.=FALSE)
  }
  ry <- radius(plan$y, plan$oy, plan$rank[2L])
  if (!is.null(plan[["response.distance.scale"]])) {
    ry <- ry * plan$response.distance.scale
    if (any(!is.finite(sqrt(2) * ry)))
      stop("unrepresentable extended response radius at the ordered pilot bandwidth", call. = FALSE)
  }
  if (any(!is.finite(rx)) || any(rx <= 0) || any(!is.finite(ry)) ||
      any(ry < 0) || (!plan$cdf && any(ry == 0)))
    stop("conditional nearest-pairs encountered an undefined physical density radius", call. = FALSE)
  donors <- list(rx = rx, ry = ry, x = plan$x[keep], y = plan$y[keep], counts = counts[keep])
  if (!is.null(plan[["x2"]])) {
    donors$x2 <- plan$x2[keep]
    donors$rx2 <- radius(plan$x2, plan$ox2, plan$rank2)
    if (!is.null(plan[["second.distance.scale"]])) {
      donors$rx2 <- donors$rx2 * plan$second.distance.scale
      if (any(!is.finite(sqrt(2) * donors$rx2)))
        stop("unrepresentable second conditioning radius at the pilot bandwidth", call. = FALSE)
    }
    if (any(!is.finite(donors$rx2)) || any(donors$rx2 <= 0))
      stop("conditional nearest-pairs encountered an undefined second predictor radius", call. = FALSE)
  }
  donors
}

# Generalized neighbour radii scale columns, adaptive neighbour radii scale rows.
# Uniform support is strict on physical distances, including exact rank ties.
.np_conditional_compact_predictor_values <- function(delta, radius, kernel, query) {
  if (identical(kernel, "uniform")) {
    inside <- if (query) sweep(abs(delta), 2L, radius, "<") else abs(delta) < radius
    return(.5 * inside)
  }
  if (!identical(kernel, "epanechnikov"))
    stop("unsupported compact conditioning kernel", call. = FALSE)
  u <- if (query) sweep(delta, 2L, radius, "/") else delta / radius
  (.75 / sqrt(5)) * pmax(1 - u^2 / 5, 0)
}

.np_conditional_beta_predictor_weights <- function(x, target, radius, adaptive) {
  precision <- (1/radius)^2
  if (any(!is.finite(precision)) || any(precision <= 0)) {
    message <- if (adaptive) "unrepresentable adaptive beta conditioning concentration" else
      "unrepresentable generalized-neighbour beta conditioning concentration"
    stop(message, call. = FALSE)
  }
  if (adaptive) {
    at <- matrix(target, length(x), length(target), byrow = TRUE)
    return(matrix(dbeta(x, 1 + at*precision, 1 + (1-at)*precision), nrow = length(x)))
  }
  t(matrix(dbeta(rep(x, each = length(target)), 1 + target*precision,
                 1 + (1-target)*precision), nrow = length(target)))
}

.np_conditional_ann_layer <- function(plan, donors, scale, weights = FALSE, contributions = FALSE) {
  rx <- donors$rx*scale
  ry <- donors$ry*scale
  if (identical(plan$conditioning.kernel,"beta")) {
    W <- donors$counts * .np_conditional_beta_predictor_weights(donors$x, plan$gx, rx, TRUE)
  } else {
    delta <- outer(donors$x,plan$gx,"-")
    kernel <- if (identical(plan$conditioning.kernel,"uniform")) .5*(abs(delta)<rx)
      else if (identical(plan$conditioning.kernel,"epanechnikov"))
        (.75/sqrt(5))*pmax(1-(delta/rx)^2/5,0)
      else dnorm(delta/rx)
    W <- (donors$counts/rx)*kernel
    if (!is.null(plan$conditioning.bounds)) {
      mass <- .np_nn_radial_support_mass(plan$conditioning.kernel,plan$conditioning.bounds,donors$x,rx)
      if (any(!is.finite(mass)) || any(mass <= 0))
        stop("unresolved adaptive conditioning kernel mass on the fitted support", call. = FALSE)
      W <- W/mass
    }
  }
  if (!is.null(donors[["rx2"]])) {
    r2 <- scale * donors$rx2
    if (any(!is.finite(r2)) || any(r2 <= 0))
      stop("unrepresentable second predictor radius at the requested scale", call. = FALSE)
    if (identical(plan$conditioning.kernel, "gaussian")) {
      W <- W * (dnorm(outer(donors$x2, plan$gx2, "-") / r2) / r2)
    } else if (identical(plan$conditioning.kernel, "beta")) {
      W <- W * .np_conditional_beta_predictor_weights(donors$x2, plan$gx2, r2, TRUE)
    } else {
      delta <- outer(donors$x2, plan$gx2, "-")
      W <- W * (.np_conditional_compact_predictor_values(delta, r2, plan$conditioning.kernel, FALSE) / r2)
    }
    if (!is.null(plan[["second.bounds"]])) {
      mass <- .np_nn_radial_support_mass(plan$conditioning.kernel, plan[["second.bounds"]], donors$x2, r2)
      if (any(!is.finite(mass)) || any(mass <= 0))
        stop("unresolved adaptive conditioning kernel mass on the fitted support", call. = FALSE)
      W <- W / mass
    }
  }
  total <- colSums(W)
  if (any(!is.finite(total)) || any(total <= 0))
    stop("conditional nearest-pairs has unresolved conditioning mass", call. = FALSE)
  if (!contributions) W <- sweep(W, 2L, total, "/")
  distance <- outer(donors$y, plan$gy, function(y, t) t-y)
  zero <- ry == 0
  divisor <- ry
  divisor[zero] <- 1
  u <- distance/divisor
  if (plan$cdf && identical(plan$kernel,"beta") && !is.null(plan$time.pivot)) {
    response <- list(grid=plan$gy,kernel="beta",bounds=c(0,1),ann=TRUE,tail.pivot=plan$time.pivot)
    Y <- t(.np_udist_nn_kernel_rows(response,donors$y,t(distance),divisor,FALSE))
  } else if (!is.null(plan$response.bounds)) {
    response <- list(grid=plan$gy,kernel=plan$kernel,bounds=plan$response.bounds,ann=TRUE)
    if (!is.null(plan$time.pivot)) response$tail.pivot <- plan$time.pivot
    Y <- if (plan$cdf)
      t(.np_udist_nn_bound_cdf(response,donors$y,t(distance),divisor,FALSE))
    else t(.np_udens_radial_nn_weights(response,donors$y,t(distance),divisor))
  } else if (identical(plan$kernel, "beta")) {
    t <- matrix(plan$gy, length(divisor), length(plan$gy), byrow = TRUE)
    concentration <- (1/divisor)^2
    if (any(!is.finite(concentration)))
      stop("conditional beta nearest-pairs concentration is not representable", call. = FALSE)
    if (plan$cdf) {
      Y <- pbeta(t, 1+donors$y*concentration, 1+(1-donors$y)*concentration)
      upper <- which(plan$gy>.5)
      if (length(upper)) Y[,upper] <- pbeta(1-t[,upper,drop=FALSE],
          1+(1-donors$y)*concentration, 1+donors$y*concentration, lower.tail=FALSE)
    } else {
      Y <- matrix(dbeta(donors$y, 1+t*concentration, 1+(1-t)*concentration),
                  length(divisor), length(plan$gy))/plan$physical.span
    }
  } else if (!is.null(plan$survival)) {
    # Evaluate negative survival on upper targets before centering the pairs process.
    Y <- .np_conditional_signed_cdf(u,plan$kernel,plan$survival)
  } else if (identical(plan$kernel, "gaussian")) {
    Y <- if (plan$cdf) pnorm(u) else dnorm(u)/divisor
  } else if (identical(plan$kernel, "uniform")) {
    Y <- if (plan$cdf) pmax(0*u, pmin(1+0*u, .5+.5*u)) else (.5/divisor)*(abs(distance)<divisor)
  } else {
    u <- u/sqrt(5)
    if (plan$cdf) {
      v <- pmax(-1+0*u, pmin(1+0*u, u))
      Y <- .5+.25*v*(3-v^2)
    } else {
      Y <- pmax(0*u, 1-u^2)*(.75/(sqrt(5)*divisor))
    }
  }
  if (any(zero)) {
    z <- distance[zero, , drop = FALSE]
    Y[zero, ] <- (z > 0)+.5*(z == 0)
    if (length(plan$survival)) Y[zero,plan$survival] <- Y[zero,plan$survival,drop=FALSE]-1
  }
  if (contributions) return(list(w=W,y=Y))
  val <- unname(crossprod(W, Y)[plan$index])
  if (any(!is.finite(val)))
    stop("nonfinite conditional nearest-pairs target", call. = FALSE)
  if (weights) list(w = W, val = val) else val
}

.np_conditional_ann_block <- function(task, plan) {
  out <- matrix(0, task$bsz, nrow(plan$index))
  for (j in seq_len(task$bsz)) {
    d <- .np_conditional_ann_donors(plan, task$value[, j])
    out[j, ] <- 2*.np_conditional_ann_layer(plan, d, 1) -
      .np_conditional_ann_layer(plan, d, sqrt(2))
    if (length(plan$edge.index)) out[j,plan$edge.index] <- plan$edge.value
  }
  if (!is.null(plan$indicator))
    return(cbind(out,.np_conditional_indicator_peak(task,plan)))
  out
}

.np_conditional_ann_score <- function(plan, d, main, wide, mu, alpha) {
  result <- cbind(mu, mu)
  # The working bound conditions on the original empirical radii and X
  # weights. Keep its target-by-donor workspace separate from the draw bank.
  ix <- plan$index[, 1L]
  for (start in seq.int(1L, length(mu), by = 64L)) {
    j <- seq.int(start, min(length(mu), start+63L))
    if (identical(plan$kernel, "beta")) {
      low <- -wide[,ix[j],drop=FALSE]
      high <- 2*main[,ix[j],drop=FALSE]
      if (!plan$cdf) {
        t <- matrix(plan$gy[plan$index[j,2L]], nrow(main), length(j), byrow=TRUE)
        peak <- function(scale) {
          v <- (1/(scale*d$ry))^2
          if (isTRUE(plan$gnn)) {
            z <- plan$gy[plan$index[j,2L]]
            pp <- v[plan$index[j,2L]]
            return(matrix(dbeta(z,1+z*pp,1+(1-z)*pp)/plan$physical.span,
                          nrow(main),length(z),byrow=TRUE))
          }
          dbeta(t,1+t*v,1+(1-t)*v)/plan$physical.span
        }
        low <- low*peak(sqrt(2)); high <- high*peak(1)
      }
      width <- high-low; span <- colSums(width)
      if (any(!is.finite(span)) || any(span<=0))
        stop("conditional beta nearest-pairs donor range is unresolved",call.=FALSE)
      q <- sweep(width,2L,span,"/")
      b <- list(lower=colSums(low),span=span,q=q,qmax=apply(q,2L,max))
    } else if (plan$cdf) {
      b <- .np_conditional_pairs_range(list(w = main, jw = wide, ix = ix[j]), plan$kernel)
    } else {
      # A GNN radius is shared by donors at a response target. Apply its
      # positive scale to the resulting support after finding extrema.
      radius <- if (isTRUE(plan$gnn)) 1 else d$ry
      a <- 2*main/radius
      v <- wide/(sqrt(2)*radius)
      uniform <- identical(plan$kernel, "uniform")
      peak <- switch(plan$kernel, uniform = .5, epanechnikov = .75/sqrt(5), gaussian = dnorm(0))
      middle <- (a-v)*peak
      if (identical(plan$kernel, "gaussian")) {
        # Extremum of a*phi(u) - v*phi(u/sqrt(2)); include the origin
        # and the zero limit separately below.
        side <- matrix(0, nrow(a), ncol(a))
        pos <- which(a > 0 & v > 0)
        square <- 4*(log(a[pos])-log(v[pos])+log(2))
        ids <- pos[square > 0]
        z <- sqrt(square[square > 0])
        side[ids] <- a[ids]*dnorm(z) - v[ids]*dnorm(z/sqrt(2))
        only.wide <- which(a == 0 & v > 0)
        side[only.wide] <- -v[only.wide]*peak
      } else {
        side <- -v*if (uniform) peak else peak/2
      }
      low <- pmin(middle, side, 0)
      span <- pmax(middle, side, 0)-low
      total <- colSums(span)
      if (any(!is.finite(total)) || any(total <= 0))
        stop("conditional nearest-pairs donor range is unresolved", call. = FALSE)
      q <- sweep(span, 2L, total, "/")[, ix[j], drop = FALSE]
      divisor <- if (isTRUE(plan$gnn)) d$ry[plan$index[j,2L]] else 1
      b <- list(lower = colSums(low)[ix[j]]/divisor, span = total[ix[j]]/divisor,
                q = q, qmax = apply(q, 2L, max))
    }
    result[j, ] <- .np_conditional_range_interval(mu[j], b, "sharp-score", alpha)
  }
  result
}

# Additional live predictor vectors and kernel matrices for a two-predictor profile.
.np_conditional_second_predictor_bytes <- function(plan) {
  base <- 8 * as.double(length(plan[["x2"]])) * (3 * length(plan$gx) + 4)
  if (is.null(plan[["second.mass.bytes"]])) base else base + plan[["second.mass.bytes"]]
}

.np_conditional_ann_workspace <- function(n, m, nx, ny, B, alpha, size, extra.bytes = 0) {
  positions <- as.integer(quantile(seq_len(B),
    c(alpha/(2*size), alpha/2, 1-alpha/2, 1-alpha/(2*size)), type = 1L, names = FALSE))
  keep <- max(positions[2L], B+1L-positions[3L])
  budget <- 256*1024^2
  base <- extra.bytes + 8*(14*as.double(n)*(nx+ny+min(64L,m)) + 6*as.double(m)*keep + 12*m + B)
  per.draw <- 8*(5*as.double(m)+2*n)
  wave <- floor(min(B, 1024L, (budget-base)/per.draw))
  if (!is.finite(wave) || wave < 1)
    stop("conditional nearest-pairs workspace exceeds 256 MiB per process", call. = FALSE)
  list(positions = positions, keep = keep, wave = as.integer(wave), bytes = base+wave*per.draw)
}

.np_conditional_pairs_wave <- function(plan,n,size,family,columns,draw=NULL,offset=0L,
                                       logical.wave=size) {
  if (is.null(draw)) prob <- rep.int(1/n,n)
  blocks <- function(first,last) {
    lapply(seq.int(first,last,by=24L),function(i) {
      count <- min(24L,last-i+1L)
      value <- if (is.null(draw)) rmultinom(count,n,prob) else draw(offset+i,offset+i+count-1L)
      list(start=i,bsz=count,value=value)
    })
  }
  # Keep the shorter last task of every original logical wave.
  tasks <- if (size <= logical.wave) blocks(1L,size) else
    unlist(lapply(seq.int(1L,size,by=logical.wave),function(first)
      blocks(first,min(size,first+logical.wave-1L))),recursive=FALSE,use.names=FALSE)
  attr(tasks,"rng_final_state") <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  .np_conditional_dispatch(tasks,plan,family,columns)
}

# A draw is inside the signed rectangle when its inclusive rank on every
# coordinate and both tails reaches the common cutoff. Values beyond the
# retained tails cannot affect that cutoff, including ties at their boundary.
.np_conditional_pairs_rectangle <- function(low, high, low.id, high.id, B, alpha, point.rank) {
  keep <- ncol(low)
  rank <- rep.int(keep, B)
  for (i in seq_len(nrow(low))) {
    id <- low.id[i, ]
    rank[id] <- pmin(rank[id], findInterval(low[i, ], low[i, ]))
    id <- high.id[i, ]
    rank[id] <- pmin(rank[id], findInterval(-high[i, ], -high[i, ]))
  }
  content <- min(B, ceiling((B + 1) * (1 - alpha)))
  k <- min(point.rank, sort.int(rank, partial=B-content+1L)[B-content+1L])
  list(lower=low[, k], upper=high[, k], order=k, contained=sum(rank >= k))
}

.np_conditional_ann_sample <- function(plan, mu, B, workspace, family = "nearest-pairs", draw=NULL, rank.alpha=NULL, shape=NULL,
                                       compact.cdf=FALSE) {
  n <- length(plan$x); raw.size <- length(mu); keep <- workspace$keep
  raw.center <- mu
  if (!is.null(shape)) {
    projected <- .np_condist_project_values_with_plan(mu, shape)
    mu <- c(mu, projected)
    projected.max <- numeric(B)
  }
  m <- length(mu)
  low <- matrix(Inf, m, keep); high <- -low
  ranked <- !is.null(rank.alpha)
  if (ranked) low.id <- high.id <- matrix(0L, m, keep)
  avg <- ss <- numeric(m)
  indicator <- identical(family, "generalized-pairs") || !is.null(plan$indicator)
  auxiliary <- if (indicator) numeric(B)
  maxima <- numeric(B)
  for (first in seq.int(1L, B, by = workspace$wave)) {
    size <- min(workspace$wave, B-first+1L)
    Z <- .np_conditional_pairs_wave(plan,n,size,family,raw.size+as.integer(indicator),draw,first-1L)
    if (indicator) {
      auxiliary[first + seq_len(size)-1L] <- Z[raw.size+1L, ]
      Z <- Z[seq_len(raw.size), , drop = FALSE]
    }
    maxima[first + seq_len(size)-1L] <- apply(abs(Z-raw.center), 2L, max)
    if (!is.null(shape)) {
      curves <- t(.np_condist_project_values_with_plan(t(Z), shape))
      projected.max[first + seq_len(size)-1L] <- apply(abs(curves-projected), 2L, max)
      Z <- rbind(Z, curves)
    }
    cur <- rowMeans(Z)
    delta <- cur-avg
    total <- first-1L+size
    ss <- ss + rowSums((Z-cur)^2) + delta^2*((first-1L)*as.double(size)/total)
    avg <- avg + delta*(size/total)
    if (ranked) ids <- first + seq_len(size) - 1L
    for (i in seq_len(m)) {
      ll <- c(low[i, ], Z[i, ]); hh <- c(high[i, ], Z[i, ])
      if (ranked) {
        left <- order(ll, method="radix")[seq_len(keep)]
        right <- order(hh, decreasing=TRUE, method="radix")[seq_len(keep)]
        low.id[i, ] <- c(low.id[i, ], ids)[left]
        high.id[i, ] <- c(high.id[i, ], ids)[right]
        low[i, ] <- ll[left]
        high[i, ] <- hh[right]
      } else {
        low[i, ] <- sort.int(ll, partial = keep)[seq_len(keep)]
        upper <- length(hh)-keep+1L
        high[i, ] <- sort.int(hh, partial = upper)[upper:length(hh)]
      }
    }
  }
  ranks <- workspace$positions
  cuts <- vapply(seq_len(m), function(i) c(sort(low[i, ])[ranks[1:2]],
      sort(high[i, ])[ranks[3:4]-(B-keep)]), numeric(4L))
  constant <- integer()
  if ((identical(family,"nearest-pairs") &&
      (isTRUE(plan$cdf) || (is.null(draw) && !is.null(plan$conditioning.bounds) && is.null(plan$response.bounds))) &&
      identical(plan$kernel,"uniform") && identical(plan$conditioning.kernel,"uniform")) ||
      (any(ss == 0) && compact.cdf)) {
    # A zero sum of squares is not proof of an exactly constant draw law.
    # The retained order statistics include both extrema of every finite row.
    at <- which(ss == 0 & (mu == 0 | (isTRUE(plan$cdf) & mu == 1)))
    constant <- at[vapply(at,function(i) min(low[i,]) == mu[i] &&
                           max(high[i,]) == mu[i], logical(1))]
  }
  result <- list(cuts=cuts, se=sqrt(ss/(B-1)), maxima=maxima, auxiliary=auxiliary,
                 exact.constant=constant)
  if (!is.null(shape)) {
    raw <- seq_len(raw.size)
    projected.rows <- raw.size + raw
    result$shape <- list(center=projected, se=result$se[projected.rows],
      cuts=cuts[,projected.rows,drop=FALSE], maximum=projected.max)
    result$se <- result$se[raw]
    result$cuts <- cuts[,raw,drop=FALSE]
  }
  if (ranked) result$rectangle <- .np_conditional_pairs_rectangle(
    low, high, low.id, high.id, B, rank.alpha, ranks[2L])
  result
}

.np_conditional_ann_inference <- function(bws, x, y, grid, B, alpha, cdf, gaussian=FALSE, band="all", paired.sd=FALSE, asymmetric=FALSE, block.selection=NULL, other.x=NULL, shape=NULL) {
  B <- .np_plot_gaussian_integer(B, "conditional nearest-pairs draws")
  if (B < 2L || !is.finite(alpha) || alpha <= 0 || alpha >= .5 ||
      !is.numeric(x) || !is.numeric(y) || length(x) != length(y) || length(x) < 4L ||
      !nrow(grid) || !all(is.finite(c(x,y,grid$x,grid$y))) || anyDuplicated(x) || anyDuplicated(y))
    stop("conditional nearest-pairs requires a finite untied continuous sample and valid grid", call. = FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws,"x"), .npcdhat_physical_bandwidth(bws,"y"))
  studentized.outer <- FALSE
  outer.density.pairs <- FALSE
  outer.cdf.percentile <- FALSE
  outer.local.targets <- NULL
  if (!is.null(other.x)) {
    if (!is.numeric(other.x) || length(other.x) != length(x) || length(h) != 3L ||
        length(grid$x2) != nrow(grid) || any(!is.finite(c(other.x, grid$x2))) || anyDuplicated(other.x))
      stop("two-predictor conditional nearest-pairs requires a finite untied second predictor and valid targets", call. = FALSE)
    # Complete-deletion bands for the doubly uniform GNN CDF are qualified
    # on the central predictor grid. Inspect the actual displayed coordinates.
    central <- gaussian && cdf && identical(bws$type, "generalized_nn") &&
      identical(bws$cxkertype, "uniform") && identical(bws$cykertype, "uniform")
    central.geom <- !is.null(block.selection) && cdf && identical(bws$type, "generalized_nn") &&
      identical(block.selection$law, "geom") && identical(bws$cxkertype, "epanechnikov") &&
      identical(bws$cykertype, "gaussian")
    central.density <- !is.null(block.selection) && !cdf && identical(bws$type, "adaptive_nn") &&
      identical(block.selection$law, "fixed") && identical(bws$cxkertype, "epanechnikov") &&
      identical(bws$cykertype, "gaussian")
    uniform.blocks <- !is.null(block.selection) && .np_conditional_ordered_uniform_cdf(bws, cdf)
    bounded.profile <- !is.null(block.selection) && .np_conditional_ordered_bounded_x_profile(bws)
    central.radial <- !is.null(block.selection) &&
      (bounded.profile || uniform.blocks || .np_conditional_ordered_bounded_gaussian(bws, cdf) ||
       .np_conditional_central_radial_blocks(bws, cdf, block.selection$law))
    central.beta <- !is.null(block.selection) && .np_conditional_ordered_beta_profile(bws)
    trim <- if (central || central.geom || central.density || central.radial || central.beta) .2 else .1
    inside <- function(v, at, fraction = trim) {
      bounds <- quantile(v, c(fraction, 1-fraction), names = FALSE)
      min(at) >= bounds[1L] && max(at) <= bounds[2L]
    }
    if (central.beta) {
      stochastic <- if (cdf) !grid$y %in% c(bws$cykerlb, bws$cykerub) else rep(TRUE, nrow(grid))
      if (any(grid$y[stochastic] < min(y) | grid$y[stochastic] > max(y)))
        stop("ordered beta-response bands require stochastic targets within the observed response range", call. = FALSE)
    }
    if (central.radial) {
      response.targets <- grid$y
      if (bounded.profile && cdf && identical(bws$cykertype, "beta"))
        response.targets <- response.targets[!response.targets %in% c(bws$cykerlb, bws$cykerub)]
      if (length(response.targets) && !inside(y, response.targets, .05))
        stop("these two-predictor ordered kernel bands require response targets within the central 90 percent; use ytrim=0.05 or interior targets", call. = FALSE)
    }
    if (!inside(x, grid$x) || !inside(other.x, grid$x2)) {
      if (central.radial || central.beta)
        stop("these two-predictor ordered kernel bands require both predictors within the central 60 percent; use xtrim=0.2 or interior targets", call. = FALSE)
      if (central.density)
        stop("Epanechnikov adaptive-neighbour conditional density bands with fixed blocks require both predictors within the central 60 percent; use xtrim=0.2 or interior targets", call. = FALSE)
      if (central.geom)
        stop("Epanechnikov generalized-neighbour conditional CDF bands with geometric blocks require both predictors within the central 60 percent; use xtrim=0.2 or interior targets", call. = FALSE)
      if (central)
        stop("all-uniform generalized-neighbour conditional CDF bands require both predictor coordinates within the central 60 percent; use xtrim=0.2 or interior targets", call. = FALSE)
      whole.gaussian <- is.null(block.selection) && identical(bws$cxkertype, "gaussian") &&
        identical(bws$cykertype, "gaussian") &&
        !any(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub)))
      if (!whole.gaussian)
        stop("two-predictor conditional nearest-pairs requires both predictor coordinates within their sample deciles; use xtrim=0.1 or interior targets", call. = FALSE)
      within.sample <- function(v, at) min(at) >= min(v) && max(at) <= max(v)
      if (!within.sample(x, grid$x) || !within.sample(other.x, grid$x2))
        stop("two-predictor Gaussian-kernel neighbour bands require targets within both observed predictor ranges", call. = FALSE)
      if (gaussian && cdf && identical(bws$type, "generalized_nn") && band %in% c("bonferroni", "all"))
        stop("generalized-neighbour Gaussian CDF Bonferroni bands require central predictor profiles; use xtrim=0.1 or request pointwise or simultaneous bands", call. = FALSE)
      adaptive <- identical(bws$type, "adaptive_nn")
      if (cdf && adaptive && !gaussian && paired.sd && !asymmetric && band != "pointwise") {
        outside.deciles <- function(v, at) {
          bounds <- quantile(v, c(.1,.9), names=FALSE)
          at < bounds[1L] | at > bounds[2L]
        }
        outer.local.targets <- outside.deciles(x, grid$x) | outside.deciles(other.x, grid$x2)
      }
      studentized.outer <- cdf && adaptive && (gaussian || (paired.sd && band != "pointwise"))
      outer.cdf.percentile <- cdf && !gaussian && !paired.sd && band != "pointwise"
      outer.density.pairs <- !cdf && !gaussian && adaptive && !paired.sd && band != "pointwise"
    }
  }
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(h), as.integer(length(x)),
                PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  if (!is.null(other.x)) {
    conditioning.scale <- rank$distance.scale[1:2]
    extended.pair <- any(rank$extended[1:2])
    uniform.density <- !cdf && identical(bws$cxkertype, "uniform") &&
      identical(bws$cykertype, "uniform") && is.null(block.selection) &&
      !any(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub)))
    extended.y <- rank$extended[3L] || rank$distance.scale[3L] != 1
    extended.support <- (extended.pair || extended.y) && is.null(block.selection) &&
      (.np_conditional_nn_bounded_radial_y2(bws, cdf, gaussian) ||
       .np_conditional_fitted_beta_gaussian_y2(bws, gaussian))
    if (extended.pair && !extended.y && sum(rank$extended[1:2]) == 1L &&
        !is.null(block.selection) && !cdf && identical(bws$type, "generalized_nn") &&
        identical(bws$cxkertype, "gaussian") && identical(bws$cykertype, "uniform") &&
        (bounded.profile || .np_conditional_central_radial_blocks(bws, cdf, block.selection$law)))
      extended.support <- TRUE
    if ((!extended.support && (extended.y ||
        (extended.pair && (!uniform.density || sum(rank$extended[1:2]) != 1L)))) ||
        any(rank$lookup < 1L | rank$lookup >= length(x)))
      stop("two-predictor conditional nearest-pairs requires three interior unscaled donor ranks", call. = FALSE)
    if (!cdf && !is.null(block.selection) && identical(bws$type, "adaptive_nn")) {
      # Each fixed circular block contains an original donor at most once.
      # Excluding the donor itself leaves at most ceiling(n / L) - 1 copies.
      if (!identical(block.selection$law, "fixed") ||
          (!identical(block.selection[["block.check"]], "realized") &&
           any(rank$lookup < ceiling(length(x) / block.selection$length))))
        stop("two-predictor adaptive density block bands require fixed-length blocks and all three fitted ranks at least ceiling(n / block length)", call. = FALSE)
    }
    if (cdf && !is.null(block.selection) && identical(block.selection$law, "fixed") &&
        identical(bws$type, "adaptive_nn") &&
        (bounded.profile || (identical(bws$cxkerbound, "range") &&
                             .np_conditional_ordered_bounded_gaussian(bws, cdf))) &&
        !identical(block.selection[["block.check"]], "realized") &&
        any(rank$lookup[1:2] < ceiling(length(x) / block.selection$length))) {
      domain <- if (bounded.profile) "bounded predictor domains" else "fitted predictor ranges"
      stop("ordered adaptive CDF bands on ", domain,
           " require both fitted predictor counts to be at least ceiling(n / block length); specify a longer fixed block",
           call. = FALSE)
    }
    rank2 <- rank$lookup[2L]
    rank$extended <- rank$extended[c(1L, 3L)]
    rank$distance.scale <- rank$distance.scale[c(1L, 3L)]
    # The scalar X and response machinery continues to use its original two indices.
    rank$lookup <- rank$lookup[c(1L, 3L)]
  }
  extended.x <- isTRUE(rank$extended[1L])
  if (is.null(other.x) && (any(rank$extended) || any(rank$distance.scale != 1))) {
    # A pairs draw has the original sample size. The fitted extension
    # multiplies the last available X radius after counting repeated rows.
    radial.response <- bws$cykertype %in% c("gaussian","epanechnikov","uniform")
    bounded.response <- any(is.finite(c(bws$cykerlb,bws$cykerub)))
    gaussian.x <- identical(bws$cxkertype,"gaussian") &&
      !any(is.finite(c(bws$cxkerlb,bws$cxkerub)))
    compact.x <- bws$cxkertype %in% c("epanechnikov","uniform")
    iid.compact <- compact.x && bounded.response
    eligible <- extended.x && !rank$extended[2L] &&
      (!is.null(block.selection) || iid.compact) &&
      !gaussian && radial.response &&
      ((gaussian.x && bounded.response) || compact.x)
    if (!eligible)
      stop("conditional nearest-pairs requires two interior unscaled donor ranks outside qualified ordered conditioning-rank extensions",call.=FALSE)
    if (compact.x && (min(grid$x)<min(x) || max(grid$x)>max(x)))
      stop("extended compact conditioning ranks require targets within the observed conditioning range",call.=FALSE)
  }
  if (any(rank$lookup < 1L) || any(rank$lookup >= length(x)))
    stop("conditional nearest-pairs requires two interior unscaled donor ranks",call.=FALSE)
  if (!cdf && identical(bws$type, "generalized_nn") && rank$lookup[2L] <= 2L)
    stop("generalized-neighbour conditional density requires a response rank above two for inverse-radius variance", call. = FALSE)
  gx <- unique(grid$x); gy <- unique(grid$y)
  axes <- cbind(match(grid$x,gx),match(grid$y,gy))
  if (!is.null(other.x)) {
    targets <- .np_conditional_profile_rows(grid[c("x", "x2")])
    gx <- grid$x[targets$first]
    axes[, 1L] <- targets$index
  }
  # Generalized radial X normalization is common to all donors at a target.
  # The factor cancels in each local-constant ratio, including each resample.
  bounded.x <- !identical(bws$cxkertype, "beta") &&
    any(is.finite(c(bws$cxkerlb, bws$cxkerub)))
  if (!cdf && bounded.x && identical(bws$cykertype,"beta") && is.null(block.selection) &&
      (identical(bws$cykerbound,"range") || (!gaussian && !paired.sd)) && rank$lookup[2L] <= 5L)
    stop("bounded conditioning with beta density bands requires a response count above five",call.=FALSE)
  if (!cdf && is.null(block.selection) && identical(bws$cxkertype,"beta") &&
      identical(bws$cykertype,"beta") && identical(bws$cxkerbound,"range") &&
      rank$lookup[2L] <= 5L)
    stop("fitted beta conditioning support with a beta density response requires a response count above five",call.=FALSE)
  if (bounded.x) {
    outside <- function(observed, targets, axis)
      min(observed, targets) < bws$cxkerlb[axis] || max(observed, targets) > bws$cxkerub[axis]
    if (outside(x, gx, 1L) || (!is.null(other.x) && outside(other.x, grid$x2, 2L)))
      stop("conditional nearest-pairs conditioning data and targets must lie in the fitted support", call. = FALSE)
  }
  if (!is.null(other.x) && identical(bws$cxkertype, "beta")) {
    normalize.axis <- function(observed, at, dimension) {
      lower <- bws$cxkerlb[dimension]
      upper <- bws$cxkerub[dimension]
      width <- upper - lower
      if (!is.finite(width) || width <= 0 || any(observed < lower | observed > upper) ||
          any(at < lower | at > upper))
        stop("beta conditioning observations and targets must lie in their declared support", call. = FALSE)
      unit <- function(values) {
        scaled <- (values - lower) / width
        if (length(unique(scaled)) != length(unique(values)) ||
            any(values > lower & values < upper & (scaled <= 0 | scaled >= 1)))
          stop("conditional beta conditioning support normalization is not representable", call. = FALSE)
        scaled
      }
      list(observed = unit(observed), at = unit(at))
    }
    first.axis <- normalize.axis(x, gx, 1L)
    second.axis <- normalize.axis(other.x, grid$x2[targets$first], 2L)
    x <- first.axis$observed
    gx <- first.axis$at
    other.x <- second.axis$observed
  } else if (identical(bws$cxkertype, "beta")) {
    lo <- bws$cxkerlb; hi <- bws$cxkerub
    if (any(x < lo | x > hi) || any(gx < lo | gx > hi))
      stop("beta conditioning observations and targets must lie in their declared support", call. = FALSE)
    xn <- (x-lo)/(hi-lo); gn <- (gx-lo)/(hi-lo)
    if (anyDuplicated(xn) || anyDuplicated(gn) || any(x > lo & x < hi & (xn <= 0 | xn >= 1)) ||
        any(gx > lo & gx < hi & (gn <= 0 | gn >= 1)))
      stop("conditional beta conditioning support normalization is not representable", call. = FALSE)
    x <- xn; gx <- gn
  }
  sample.range <- identical(bws$cykertype,"beta") && identical(bws$cykerbound,"range")
  bounded.y <- !identical(bws$cykertype,"beta") && any(is.finite(c(bws$cykerlb,bws$cykerub)))
  if (bounded.y && any(c(y,gy)<bws$cykerlb | c(y,gy)>bws$cykerub))
    stop("conditional response data and targets must lie on the fitted support",call.=FALSE)
  if (sample.range) original.response <- y
  span <- 1; edges <- rep(FALSE,nrow(grid))
  if (identical(bws$cykertype,"beta")) {
    lo <- bws$cykerlb; hi <- bws$cykerub; span <- hi-lo
    if (any(y<lo | y>hi) || any(gy<lo | gy>hi))
      stop("conditional beta nearest-pairs requires observations and targets in the declared support",call.=FALSE)
    edges <- cdf & !sample.range & (grid$y==lo | grid$y==hi)
    yn <- (y-lo)/span; gn <- (gy-lo)/span
    if (anyDuplicated(yn) || anyDuplicated(gn) ||
        any(y>lo & y<hi & (yn<=0 | yn>=1)) || any(gy>lo & gy<hi & (gn<=0 | gn>=1)))
      stop("conditional beta nearest-pairs support normalization is not representable",call.=FALSE)
    y <- yn; gy <- gn
  }
  plan <- list(x = x, y = y, ox = order(x), oy = order(y), gx = gx, gy = gy,
               index = axes, rank = rank$lookup, physical.span = span,
               edge.index = which(edges), edge.value = gy[axes[edges,2L]],
               cdf = cdf, kernel = bws$cykertype, tile.label = "Conditional adaptive-NN pairs")
  if (!is.null(other.x) && rank$distance.scale[2L] != 1)
    plan$response.distance.scale <- rank$distance.scale[2L]
  if (extended.x) plan$conditioning.distance.scale <- rank$distance.scale[1L]
  count <- nrow(unique(grid[!edges,,drop=FALSE]))
  gnn <- identical(bws$type, "generalized_nn")
  donor <- .np_conditional_ann_donors
  layer <- .np_conditional_ann_layer
  family <- "nearest-pairs"
  extra <- 0
  if (!is.null(other.x)) {
    plan$x2 <- other.x
    plan$ox2 <- order(other.x)
    plan$gx2 <- if (identical(bws$cxkertype, "beta")) second.axis$at else grid$x2[targets$first]
    plan$rank2 <- rank2
    if (conditioning.scale[2L] != 1) plan$second.distance.scale <- conditioning.scale[2L]
    if (bounded.x && !gnn) {
      plan$second.bounds <- c(bws$cxkerlb[2L], bws$cxkerub[2L])
      # One additional normalized weight matrix and donor-sized kernel CDF temporaries.
      plan$second.mass.bytes <- 8 * as.double(length(x)) * (length(plan$gx) + 8)
    }
    extra <- .np_conditional_second_predictor_bytes(plan)
  }
  # At the largest legal count, deleting a row changes the native rank
  # and the distance scale even when the original fit used no extension.
  if (gaussian && (any(rank$lookup == length(x)-1L) ||
                   (!is.null(other.x) && rank2 == length(x)-1L))) {
    plan$delete.request <- h
    extra <- extra + 8 * 16 * length(x)
  }
  plan$conditioning.kernel <- bws$cxkertype
  if (bounded.x && !gnn) plan$conditioning.bounds <- c(bws$cxkerlb[1L], bws$cxkerub[1L])
  plan$adaptive.delete <- gaussian && !gnn
  if (studentized.outer) plan$studentized.outer <- TRUE
  if (!is.null(outer.local.targets)) plan$outer.local.targets <- outer.local.targets
  local.reference <- outer.cdf.percentile || outer.density.pairs || gaussian || paired.sd || gnn || bounded.x || !identical(plan$conditioning.kernel,"gaussian")
  if (gnn) {
    family <- "generalized-pairs"
    donor <- .np_conditional_gnn_donors
    layer <- .np_conditional_gnn_layer
    plan$response <- list(grid = gy, bounds = if (identical(plan$kernel,"beta")) c(0,1),
                          kernel = plan$kernel, ann = FALSE)
    plan$tile.label <- "Conditional generalized-NN pairs"
  }
  if (bounded.y) {
    plan$response.bounds <- c(bws$cykerlb,bws$cykerub)
    if (gnn && cdf) {
      plan$response$bounded <- TRUE
      plan$response$bounds <- plan$response.bounds
    }
    if (!is.null(block.selection)) plan$empirical.response <- identical(bws$cykerbound,"range")
  }
  if (!is.null(block.selection)) {
    reference.bytes <- 0
    if (!is.null(other.x)) {
      # Joint distances and the local response-window tile coexist with the two-predictor plan.
      columns <- if (cdf) 0L else min(16L, nrow(grid))
      reference.bytes <- extra + 8 * as.double(length(x)) * (10 + 6 * columns)
    }
  }
  if (!cdf && identical(plan$kernel,"beta") && !is.null(block.selection)) {
    # A beta density at a selected support face can grow as the inverse square
    # radius. Allow one coincident observation when requiring a second moment.
    if (rank$lookup[2L] <= 5L)
      stop("ordered beta density requires a fitted response neighbour count above five", call.=FALSE)
    plan$empirical.response <- sample.range
    return(.np_conditional_nn_time_sd(plan,grid,h,B,alpha,band,block.selection,
      donor,layer,family,asymmetric,boundary.bytes=reference.bytes,percentile=!paired.sd))
  }
  if (cdf && identical(plan$kernel,"beta") && !is.null(block.selection)) {
    # The fitted beta rows, survival pivot and local comparison share unit
    # coordinates. Keep the public grid and fitted counts in their original units.
    unit.grid <- grid
    unit.grid$y <- plan$gy[plan$index[,2L]]
    plan$empirical.response <- sample.range
    # The face wrapper restores endpoints after evaluating the reduced grid.
    # Full-grid indices must never overwrite an active resampled coordinate.
    plan$edge.index <- integer()
    plan$edge.value <- numeric()
    z <- .np_conditional_bounded_time_cdf(plan,unit.grid,h,B,alpha,band,block.selection,
      donor,layer,family,paired.sd,asymmetric,response.bounds=c(0,1),reference.bytes=reference.bytes)
    z$grid <- grid
    return(z)
  }
  if (bounded.y && cdf && !is.null(block.selection)) {
    return(.np_conditional_bounded_time_cdf(plan,grid,h,B,alpha,band,block.selection,
      donor,layer,family,paired.sd,asymmetric,reference.bytes=reference.bytes))
  }
  if (!is.null(block.selection)) {
    if (paired.sd)
      return(.np_conditional_nn_time_sd(plan, grid, h, B, alpha, band, block.selection,
        donor, layer, family, asymmetric, boundary.bytes = reference.bytes))
    z <- .np_conditional_nn_time(plan, grid, h, B, alpha, band, block.selection,
      donor, layer, family, boundary.bytes = reference.bytes)
    if (!is.null(other.x) && uniform.blocks)
      z$bands <- z$bands[intersect(names(z$bands), .np_conditional_ordered_uniform_scopes("default"))]
    return(z)
  }
  if (bounded.y) {
    if (gaussian) return(.np_conditional_bounded_gaussian(plan,grid,y,h,B,alpha,band,gnn,
      empirical=identical(bws$cykerbound,"range")))
    return(.np_conditional_range_pairs(plan,grid,y,h,B,alpha,band,gnn,
      empirical=identical(bws$cykerbound,"range"),
      calibration=if(asymmetric) "asymmetric-sd" else if(paired.sd) "symmetric-sd" else "pairs-percentile"))
  }
  if (asymmetric && !paired.sd)
    stop("directional nearest-pairs intervals require paired SD draws",call.=FALSE)
  if (asymmetric && !cdf && identical(plan$kernel,"beta") && rank$lookup[2L]<=5L)
    stop("directional beta density requires a fitted response neighbour count above five",call.=FALSE)
  if (sample.range && gaussian && plan$conditioning.kernel %in% c("gaussian","epanechnikov","uniform","beta")) {
    if (!cdf && rank$lookup[2L]<=5L)
      stop("empirical-range Gaussian beta density requires a response neighbour count above five",call.=FALSE)
    return(.np_conditional_bounded_gaussian(plan,grid,original.response,h,B,alpha,band,
                                            gnn,empirical=TRUE,beta.bounds=c(bws$cykerlb,bws$cykerub)))
  }
  if (sample.range) {
    if (gaussian || !plan$conditioning.kernel %in% c("gaussian","epanechnikov","uniform","beta"))
      stop("unqualified empirical-range beta conditional inference",call.=FALSE)
    if (!cdf && (paired.sd || !identical(plan$conditioning.kernel,"gaussian")) && rank$lookup[2L]<=5L)
      stop("empirical-range beta density requires a fitted response neighbour count above five",call.=FALSE)
    if (cdf || !gnn)
      return(.np_conditional_range_pairs(plan,grid,original.response,h,B,alpha,band,gnn,
        calibration=if (asymmetric) "asymmetric-sd" else if (paired.sd) "symmetric-sd" else "pairs-percentile"))
    # With the same numerical bounds a density has the same rows and no structural CDF faces.
  }
  if (local.reference) {
    # Untied scalar X allows at most one additional donor at the distance boundary.
    k <- if (is.null(other.x)) min(length(x), max(4L, ceiling(plan$rank[1L]^0.8)) + 1L) else length(x)
    # Many distinct predictor pairs can lie on a single cutoff circle.
    extra <- extra + 8 * (8 * as.double(k) * nrow(grid) + 4 * as.double(B))
  }
  if (outer.cdf.percentile) {
    # Two ID tails per target, their working copies, wave order and inclusive ranks.
    tail.size <- 1 + ceiling(B * alpha/2)
    extra <- extra + 16 * as.double(nrow(grid)) * tail.size + 64 * as.double(B)
  }
  # Shape projection streams a second set of rows through the same bounded tail reducer.
  rows <- nrow(grid)
  if (!is.null(shape)) {
    rows <- 2 * as.double(rows)
    extra <- extra + 8*(as.double(B) + 3*rows)
  }
  space <- .np_conditional_ann_workspace(length(x), rows, length(gx), length(gy),
                                         B, alpha, max(1L,count), extra)
  d <- donor(plan, rep.int(1L, length(x)))
  if (gnn) plan$gnn <- TRUE
  if (local.reference && count) {
    reference.radius <- if (!cdf) {
      if (gnn) d$ry else .np_marginal_nn_radius(sort(y),gy,plan$rank[2L])
    }
    predictor.radii <- if (!is.null(other.x)) {
      # Adaptive fit radii belong to donors. The local linear reference
      # measures distance from each target using its two query radii.
      if (gnn) cbind(d$rx, d$rx2) else {
        radii <- cbind(.np_marginal_nn_radius(sort(x), plan$gx, plan$rank[1L]),
                       .np_marginal_nn_radius(sort(other.x), plan$gx2, plan$rank2))
        if (extended.pair) radii <- sweep(radii, 2L, conditioning.scale, "*")
        radii
      }
    }
    plan$indicator <- .np_conditional_indicator_prepare(plan, reference.radius, predictor.radii)
  }
  a <- layer(plan, d, 1, weights = TRUE)
  wide <- layer(plan, d, sqrt(2), weights = TRUE)
  mu <- 2*a$val-wide$val
  pilot <- 2*layer(plan, d, 1/sqrt(2))-a$val
  if (any(edges)) {
    value <- as.double(grid$y[edges]==bws$cykerub)
    a$val[edges] <- mu[edges] <- pilot[edges] <- value
  }
  score <- .np_conditional_ann_score(plan, d, a$w, wide$w, mu, alpha)
  if (paired.sd) {
    bootstrap.center <- mu
    if (asymmetric && cdf && !gnn && !is.null(other.x) &&
        identical(plan$conditioning.kernel, "uniform") && identical(plan$kernel, "epanechnikov")) {
      # Center the bootstrap roots on the same tail scale as the draws.
      # Subtracting probabilities near one can create a spurious directional SD.
      plan$survival <- which(plan$gy > median(plan$y))
      bootstrap.center <- 2 * layer(plan, d, 1) - layer(plan, d, sqrt(2))
    }
    sample <- .np_conditional_pairs_sd_draws(plan,bootstrap.center,B,alpha,max(1L,count),family=family,directional=asymmetric)
    limits <- if (asymmetric) .np_conditional_directional_nn_limits(plan,mu,pilot,score,sample,alpha) else
      .np_conditional_gnn_symmetric_limits(plan,mu,pilot,score,sample$se,
      sample$crit,sample$marginal,sample$adjusted,alpha)
    return(list(center=mu,original=a$val,se=sample$se,bands=limits,
      critical=unname(sample$crit["standard"]),critical.raw=unname(sample$crit["raw"]),
      critical.units=if (asymmetric) "one-sided root scales" else "standard deviations",alpha=alpha,B=sample$used,physical.bandwidth=h,
      grid=grid,law="inid",correction="nearest-pairs",calibration=if (asymmetric) "asymmetric-sd" else "symmetric-sd",
      conditioning=if (sample.range) "fitted empirical response support and selected counts held fixed, physical radii recomputed on each paired resample" else
        "selected counts held fixed, physical radii recomputed on each paired resample",
      endpoint.construction=if (!is.null(outer.local.targets))
        "symmetric paired errors, studentized finite-grid maximum and local HC3 maximum at outer predictor targets" else if (isTRUE(plan[["studentized.outer"]]))
        "directional paired errors, studentized finite-grid maximum, donor score and local reference" else if (asymmetric) "directional paired errors, raw and standardized grid maxima, donor score and local reference" else
        "empirical absolute marginal quantiles, paired raw and studentized maxima, donor score and local reference",
      scope=if (gnn) "experimental generalized-neighbour conditional levels on the returned grid" else
        "experimental adaptive-neighbour conditional levels on the returned grid",
      structural.endpoints=plan$edge.index,resolution.limited=sample$used>0 && B*alpha/max(1L,count)<1,
      estimated.numerical.bytes=sample$bytes))
  }
  if (gaussian)
    return(.np_conditional_gnn_gaussian(plan,d,grid,h,mu,pilot,a$val,score,B,alpha,band))
  used <- if (gnn && !count) 0L else B
  sample <- if (used) .np_conditional_ann_sample(plan, mu, B, space, family,
    rank.alpha=if (outer.cdf.percentile) alpha, shape=shape,
    compact.cdf=cdf && is.null(other.x) && is.null(block.selection) &&
      identical(bws$cxkerbound, "none") && identical(bws$cykerbound, "none") &&
      bws$cxkertype %in% c("epanechnikov", "uniform") && bws$cykertype %in% c("epanechnikov", "uniform")) else
    list(cuts = matrix(rep(mu, each=4L),4L), maxima = 0, se = numeric(length(mu)), auxiliary = 0)
  raw <- unname(quantile(sample$maxima, 1-alpha, type = 1L))
  if (any(edges)) {
    sample$se[edges] <- 0
    sample$cuts[,edges] <- rep(mu[edges],each=4L)
  }
  flat <- which(!edges & sample$se == 0)
  if (any(!is.finite(sample$se)) || any(sample$se < 0) ||
      any(!flat %in% sample$exact.constant) ||
      (length(flat) && any(!is.finite(score[flat,,drop=FALSE]) |
                           (score[flat,2L] <= score[flat,1L]))))
    stop("conditional nearest-pairs has unresolved corrected sampling variation", call. = FALSE)
  ends <- .np_marginal_nn_pairs_limits(mu, pilot, sample$cuts, if (outer.cdf.percentile) 0 else raw,
    c("pointwise","simultaneous","bonferroni"), alpha, score, edges)
  if (local.reference && count) {
    indicator.critical <- unname(quantile(sample$auxiliary, 1-alpha, type=1L))
    if (outer.cdf.percentile) {
      # Retain the existing method-specific marginal intervals exactly.
      if (gnn) ends$pointwise <- .np_conditional_indicator_hull(
        ends["pointwise"], plan, indicator.critical, alpha)$pointwise
      r <- sample$rectangle
      lo <- pmin(ends$pointwise[,1L,1L], pmin(mu,r$lower) + pmin(0,pilot-mu))
      hi <- pmax(ends$pointwise[,2L,1L], pmax(mu,r$upper) + pmax(0,pilot-mu))
      for (scope in c("simultaneous","bonferroni")) {
        ends[[scope]][,1L,1L] <- pmin(ends[[scope]][,1L,1L], lo)
        ends[[scope]][,2L,1L] <- pmax(ends[[scope]][,2L,1L], hi)
      }
      if (!gnn) ends[c("simultaneous","bonferroni")] <- .np_conditional_indicator_hull(
        ends[c("simultaneous","bonferroni")], plan, indicator.critical, alpha, bounded.margin=FALSE)
    } else {
      if (outer.density.pairs) marginal <- ends$pointwise
      ends <- .np_conditional_indicator_hull(ends, plan, indicator.critical, alpha)
      if (outer.density.pairs) ends$pointwise <- marginal
    }
  }
  result <- list(center = mu, original = a$val, se = sample$se, bands = lapply(ends,
       function(v) matrix(v[, , 1L], nrow = length(mu), dimnames = list(NULL,c("lower","upper")))),
       critical = raw, critical.raw = raw, critical.units = if (cdf) "CDF" else "density",
       alpha = alpha, B = used, physical.bandwidth = h, grid = grid, law = "inid",
       correction = "nearest-pairs", calibration = "pairs-percentile",
       conditioning = "fitted donor ranks held fixed, physical radii recomputed on paired observations",
       endpoint.construction = if (local.reference && !cdf) "signed percentiles, local-linear response density and HC3 pairs maxima" else if (local.reference) "signed percentile, local-linear indicator design and pairs maxima" else "signed percentiles, conditional donor score, physical-scale sensitivity and raw maximum",
       scope = if (gnn) "experimental local-constant generalized-NN conditional levels on the requested finite grid" else "experimental local-constant adaptive-NN levels on the requested finite grid",
       structural.endpoints = which(edges),
       resolution.limited = count>0 && B*alpha/(2*max(1L,count))<1, estimated.numerical.bytes = space$bytes)
  if (outer.cdf.percentile) {
    result$critical <- sample$rectangle$order
    result$critical.units <- "signed bootstrap order index"
    result$endpoint.construction <- if (gnn)
      "joint signed percentile rectangle, donor and local pointwise reference" else
      "joint signed percentile rectangle, donor and local HC3 reference"
  }
  if (sample.range)
    result$conditioning <- "fitted empirical response support and ranks held fixed; radii recomputed on paired observations"
  if (bounded.x) {
    result$conditioning <- if (gnn) "fitted conditioning support and ranks held fixed; query-specific normalization cancels in each local-constant ratio"
      else "fitted conditioning support and ranks held fixed; donor radii and support masses recomputed in each resample"
    if (sample.range)
      result$conditioning <- paste(result$conditioning, "with fitted empirical response support held fixed")
  }
  if (bounded.x && !cdf && is.null(other.x)) {
    reference <- .np_conditional_density_spacing(x,y,gx,gy,axes[,1L],axes[,2L],
      c(-Inf,Inf),alpha,count,FALSE,include.ties=TRUE)$point
    # Beta response spacings are calculated on the unit support.
    if (identical(plan$kernel, "beta"))
      reference <- reference / span
    for (scope in names(result$bands)) {
      result$bands[[scope]][,1L] <- pmin(result$bands[[scope]][,1L],reference[,1L])
      result$bands[[scope]][,2L] <- pmax(result$bands[[scope]][,2L],reference[,2L])
    }
    result$endpoint.construction <- paste(result$endpoint.construction,
      "and local conditional response spacing")
  }
  if (length(flat)) result$constant.empirical.rows <- flat
  if (!is.null(shape)) {
    if (any(edges)) shape$response.bounds <- c(bws$cykerlb, bws$cykerub)
    projected <- if (used) sample$shape else
      list(center=mu, se=sample$se, cuts=sample$cuts, maximum=0)
    result$original <- .np_condist_project_values_with_plan(result$original, shape)
    result <- .np_conditional_cdf_shape_bounds(result, shape, projected$center,
      projected$se, projected$cuts, projected$maximum, reference=result$endpoint.construction)
  }
  result
}
