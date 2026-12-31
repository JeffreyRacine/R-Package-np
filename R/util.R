# Sampled quadrature has two distinct contracts: an anchored cumulative
# integral, and a total with the historical uniform-grid endpoint correction.
# Coordinates, not observations, are collapsed. Retain this geometry across
# repeated integrations (notably the IV iteration).
.np_quadrature_prepare <- function(x) {
  if(!is.numeric(x) || any(!is.finite(x)))
    stop("quadrature coordinates must be finite numeric values")
  ord <- order(x)
  xs <- x[ord]
  keep <- !duplicated(xs)
  unique.x <- xs[keep]
  dx <- diff(unique.x)
  uniform <- length(dx) > 0L &&
    all(abs(dx-dx[1L]) <= 64*.Machine$double.eps*max(abs(dx), diff(range(unique.x))))
  list(n=length(x), order=ord, inverse=order(ord), keep=keep,
       map=cumsum(keep), dx=dx, uniform=uniform)
}

.np_quadrature_values <- function(y, geometry) {
  if(!is.numeric(y) || length(y) != geometry$n)
    stop("quadrature ordinates must be numeric and match the coordinates")
  ys <- y[geometry$order]
  if(any(!geometry$keep)) {
    n <- length(ys)
    left <- ys[-n]
    right <- ys[-1L]
    same <- (left == right) | (is.na(left) & is.na(right))
    conflict <- same[!geometry$keep[-1L]]
    if(anyNA(conflict) || any(!conflict))
      stop("conflicting quadrature ordinates at duplicate coordinates")
  }
  ys[geometry$keep]
}

.np_quadrature_cumulative <- function(y, geometry) {
  ys <- .np_quadrature_values(y, geometry)
  n <- length(ys)
  if(n == 0L) return(numeric())
  integral <- if(n == 1L) 0 else
    c(0, cumsum(geometry$dx*(ys[-n]+ys[-1L])/2))
  integral[geometry$map][geometry$inverse]
}

.np_quadrature_total <- function(x, y, geometry=.np_quadrature_prepare(x)) {
  ys <- .np_quadrature_values(y, geometry)
  n <- length(ys)
  if(n < 2L) return(0)
  total <- cumsum(geometry$dx*(ys[-n]+ys[-1L])/2)[n-1L]
  if(geometry$uniform) {
    # This corrects the TOTAL only, never every cumulative ordinate.
    step <- geometry$dx[1L]
    dy <- diff(ys)
    correction <- step^2/12*(dy[n-1L]/step-dy[1L]/step)
    if(is.finite(correction)) total <- total-correction
  }
  total
}

integrate.trapezoidal <- function(x, y) {
  .np_quadrature_cumulative(y, .np_quadrature_prepare(x))
}

# Continuous quadrature is deliberately separate from the sampled-data rule.
# Legendre coefficients give a reusable primitive without resampling the fit
# for each requested CDF point. All state is local to one fitted invocation.
.np_quad_legendre <- function(x, degree) {
  p <- matrix(1, length(x), degree+1L)
  if(degree > 0L) p[,2L] <- x
  if(degree > 1L) for(k in 2:degree)
    p[,k+1L] <- ((2*k-1)*x*p[,k]-(k-1)*p[,k-1L])/k
  p
}

.np_quad_gauss <- function(n) {
  j <- seq_len(n-1L)
  off <- j/sqrt(4*j*j-1)
  a <- matrix(0,n,n)
  a[cbind(j,j+1L)] <- a[cbind(j+1L,j)] <- off
  eig <- eigen(a, symmetric=TRUE)
  ord <- order(eig$values)
  x <- eig$values[ord]
  w <- 2*eig$vectors[1L,ord]^2
  list(x=x, w=w,
       project=t(.np_quad_legendre(x,n-1L)*w)*((2*(0:(n-1L))+1)/2))
}

.np_quad_primitive <- function(x, coef, positive, rule) {
  n <- length(coef)
  if(!positive) {
    p <- .np_quad_legendre(x,n)
    return(drop(coef[1L]*(x+1)+
      (p[,3:(n+1L),drop=FALSE]-p[,1:(n-1L),drop=FALSE]) %*%
        (coef[-1L]/(2*(1:(n-1L))+1))))
  }
  # Squaring a degree-31 root-density polynomial gives degree 62. The
  # 32-point positive Gauss rule integrates it exactly, including partial
  # intervals. This prevents polynomial undershoot from creating negative mass.
  out <- numeric(length(x))
  for(first in seq.int(1L,length(x),by=128L)) {
    ix <- first:min(length(x),first+127L)
    half <- (x[ix]+1)/2
    nodes <- as.vector(outer(rule$x+1,half)-1)
    values <- matrix(drop(.np_quad_legendre(nodes,n-1L) %*% coef)^2,
                     nrow=length(rule$x))
    out[ix] <- half*colSums(values*rule$w)
  }
  out
}

.np_density_integral <- function(fun, y, a, b, sample, scale,
                                 breaks=numeric(), positive=FALSE,
                                 widths=rep(scale,length(sample)),tol=1e-8) {
  if(!is.finite(scale) || scale <= 0 || any(!is.finite(sample)))
    stop("continuous density integration requires finite data and a positive finite scale")
  if(!length(y)) return(list(F=numeric(),total=NA_real_))
  # Geometry seeds resolve separated/narrow modes without using Y as a fit or
  # integration grid. Retain representatives of occupied 4-bandwidth bins.
  ord <- order(sample)
  keep <- !duplicated(sample[ord])
  sx <- sample[ord][keep]
  widths <- widths[ord][keep]
  if(length(widths)!=length(sx) || any(!is.finite(widths) | widths<=0))
    stop("continuous density integration requires positive finite mode widths")
  group <- floor((sx-sx[1L])/(4*scale))
  retained <- unique(c(which(!duplicated(group)),length(sx)))
  centers <- sx[retained]
  radius <- widths[retained]
  # Add mode shoulders only across a genuinely wide gap. Adding every shoulder
  # in dense geometry needlessly partitions an already-resolved smooth region.
  left.gap <- centers-c(a,head(centers,-1L))
  right.gap <- c(tail(centers,-1L),b)-centers
  left <- which(left.gap>8*radius)
  right <- which(right.gap>8*radius)
  seeds <- unique(c(centers,centers[left]-radius[left],
                    centers[left]-8*radius[left],centers[right]+radius[right],
                    centers[right]+8*radius[right],breaks))
  span <- max(scale,diff(range(sx)))
  if(is.finite(a) && is.finite(b)) {
    to.unit <- function(x) (x-a)/(b-a)
    from.unit <- function(t) a+(b-a)*t
    jacobian <- function(t) rep(b-a,length(t))
  } else if(is.finite(a)) {
    to.unit <- function(x) {z <- x-a; ifelse(is.infinite(z),1,z/(span+z))}
    from.unit <- function(t) a+span*t/(1-t)
    jacobian <- function(t) span/(1-t)^2
  } else if(is.finite(b)) {
    to.unit <- function(x) {z <- b-x; ifelse(is.infinite(z),0,span/(span+z))}
    from.unit <- function(t) b-span*(1-t)/t
    jacobian <- function(t) span/t^2
  } else {
    center <- median(sx)
    to.unit <- function(x) atan((x-center)/span)/pi+.5
    from.unit <- function(t) center+span*tan(pi*(t-.5))
    jacobian <- function(t) pi*span/cos(pi*(t-.5))^2
  }
  knots <- sort(unique(c(0,1,to.unit(seeds[seeds>a & seeds<b]))))
  rule <- .np_quad_gauss(32L)
  check <- .np_quad_gauss(8L)$x
  check.basis <- .np_quad_legendre(check,31L)
  evaluations <- 0L
  if((length(knots)-1L)*40>200000L)
    stop("continuous density integration exceeded its evaluation budget")
  estimate <- function(left,right,depth) {
    half <- (right-left)/2; middle <- (right+left)/2
    nodes <- middle+half*c(rule$x,check)
    values <- fun(from.unit(nodes))*jacobian(nodes)
    evaluations <<- evaluations+length(nodes)
    if(length(values)!=length(nodes) || any(!is.finite(values)))
      stop("non-finite continuous density integrand")
    if(positive) {
      if(any(values<0)) stop("negative integrand in positive density quadrature")
      fit.values <- sqrt(values[1:32])
    } else fit.values <- values[1:32]
    coef <- drop(rule$project %*% fit.values)
    predicted <- drop(check.basis %*% coef)
    if(positive) predicted <- predicted^2
    residual <- max(abs(predicted-values[33:40]))
    tail.bound <- sum(abs(coef[25:32]))
    if(positive) tail.bound <- tail.bound*(2*sum(abs(coef))+tail.bound)
    error <- 2*half*max(residual,tail.bound)
    mass <- if(positive) half*sum(rule$w*fit.values^2) else 2*half*coef[1L]
    list(left=left,right=right,depth=depth,coef=coef,mass=mass,error=error)
  }
  pieces <- Map(estimate,head(knots,-1L),tail(knots,-1L),0L)
  # Allocate the absolute/relative error budget globally, refining the largest
  # contributor. A per-unit-width budget unnecessarily demands near-machine
  # relative precision in negligible endpoint slivers (e.g. square-root cusps).
  # Summed partial-integral error estimates also protect every requested CDF.
  repeat {
    errors <- vapply(pieces,`[[`,0.0,"error")
    masses <- vapply(pieces,`[[`,0.0,"mass")
    if(sum(errors) <= tol*(1+sum(abs(masses)))) break
    i <- which.max(errors)
    cell <- pieces[[i]]
    left <- cell$left; right <- cell$right; middle <- (left+right)/2
    if(cell$depth>=30 || evaluations+80L>200000L || middle==left || middle==right)
      stop("continuous density integration did not converge")
    pieces[[i]] <- estimate(left,middle,cell$depth+1L)
    pieces[[length(pieces)+1L]] <- estimate(middle,right,cell$depth+1L)
  }
  pieces <- pieces[order(vapply(pieces,`[[`,0.0,"left"))]
  starts <- vapply(pieces,`[[`,0.0,"left")
  cumulative <- c(0,cumsum(vapply(pieces,`[[`,0.0,"mass")))
  target <- to.unit(y)
  owner <- pmin(findInterval(target,starts),length(pieces))
  F <- numeric(length(y))
  for(i in unique(owner)) {
    ix <- which(owner==i)
    cell <- pieces[[i]]; half <- (cell$right-cell$left)/2
    F[ix] <- cumulative[i]+half*.np_quad_primitive(
      (target[ix]-cell$left)/half-1,cell$coef,positive,rule)
  }
  F[target==0] <- 0
  F[target==1] <- tail(cumulative,1L)
  list(F=F,total=tail(cumulative,1L))
}

## No Zero Denominator, used in C code for kernel estimation...

## Original, better, best

# NZD <- function(a) {
#   ifelse(a<0,pmin(-.Machine$double.eps,a),pmax(.Machine$double.eps,a))
# }
  
# NZD <- function(a) {
#   if(length(a) == 1) {
#     if(is.na(a)) return(a)
#     if(a < 0) return(min(-.Machine$double.eps, a))
#     return(max(.Machine$double.eps, a))
#   }
#   ifelse(a<0,pmin(-.Machine$double.eps,a),pmax(.Machine$double.eps,a))
# }

# Benches 5.5-7.9 times faster (mean/median) produces identical results

NZD <- function(a) {
  eps <- .Machine$double.eps
  if (length(a) == 1) {
    if (a >= 0) {
      if (a < eps) return(eps)
    } else {
      if (a > -eps) return(-eps)
    }
    return(a)
  }
  idx <- which(abs(a) < eps)
  if (length(idx) > 0) {
    small <- a[idx]
    small[small >= 0] <- eps
    small[small < 0] <- -eps
    a[idx] <- small
  }
  a
}

## New function when only positive values are guaranteed, better, best

# NZD_pos <- function(a) {
#   if(length(a) == 1) {
#     if(is.na(a)) return(a)
#     return(max(.Machine$double.eps, a))
#   }
#   pmax(.Machine$double.eps,a)
# }

# Benches 1.3-1.8 times faster (mean/median) produces identical results

NZD_pos <- function(a) {
  eps <- .Machine$double.eps
  if (length(a) == 1)
    return(if (a < eps) eps else a)
  idx <- which(a < eps)
  if (length(idx) > 0)
    a[idx] <- eps
  a
}

npRidgeSequenceAdditive <- function(n.train, cap = 1.0) {
  if (!is.numeric(n.train) || length(n.train) != 1L || is.na(n.train) ||
      !is.finite(n.train) || n.train < 1 || n.train != floor(n.train))
    stop("'n.train' must be a positive integer")
  if (!is.numeric(cap) || length(cap) != 1L || is.na(cap) ||
      !is.finite(cap) || cap <= 0)
    stop("'cap' must be a positive finite numeric scalar")

  step <- 1.0 / as.double(n.train)
  seq.out <- seq.int(from = 0.0, to = as.double(cap), by = step)
  if (utils::tail(seq.out, 1L) < cap)
    seq.out <- c(seq.out, as.double(cap))
  unique(as.double(seq.out))
}

npRidgeSequenceFromBase <- function(n.train, ridge.base = 0.0, cap = 1.0) {
  if (!is.numeric(ridge.base) || length(ridge.base) != 1L || is.na(ridge.base) ||
      !is.finite(ridge.base) || ridge.base < 0)
    stop("'ridge.base' must be a non-negative finite numeric scalar")

  base <- as.double(ridge.base)
  step <- 1.0 / as.double(n.train)
  cap <- as.double(cap)

  if (base >= cap)
    return(unique(c(base, cap)))

  seq.out <- seq.int(from = base, to = cap, by = step)
  if (utils::tail(seq.out, 1L) < cap)
    seq.out <- c(seq.out, cap)
  unique(as.double(seq.out))
}

npRidgeInterceptCorrection <- function(ridge, intercept, pristine.anchor) {
  # Scalar zero-ridge solves need no correction, even for nonfinite moments.
  # Keep coercion and conformance checks on the original path for other inputs.
  if (identical(ridge, 0.0) &&
      is.double(intercept) && !is.object(intercept) && length(intercept) == 1L &&
      is.double(pristine.anchor) && !is.object(pristine.anchor) &&
      length(pristine.anchor) == 1L)
    return(0.0)

  lengths <- c(length(ridge), length(intercept), length(pristine.anchor))
  target <- max(lengths)
  if (any(lengths == 0L) || any(!(lengths %in% c(1L, target))))
    stop("internal ridge-correction inputs are not conformable")

  ridge <- rep_len(as.double(ridge), target)
  intercept <- rep_len(as.double(intercept), target)
  pristine.anchor <- rep_len(as.double(pristine.anchor), target)
  correction <- rep.int(NA_real_, target)

  zero <- is.finite(ridge) & ridge == 0.0
  correction[zero] <- 0.0
  active <- is.finite(ridge) & ridge > 0.0 & is.finite(intercept) &
    is.finite(pristine.anchor) & pristine.anchor != 0.0
  if (any(active)) {
    value <- ridge[active] * (intercept[active] / pristine.anchor[active])
    rescue <- !is.finite(value)
    if (any(rescue))
      value[rescue] <- (ridge[active][rescue] /
                          pristine.anchor[active][rescue]) *
        intercept[active][rescue]
    keep <- is.finite(value)
    correction[which(active)[keep]] <- value[keep]
  }

  if (target == 1L) correction[[1L]] else correction
}

.np_glp_degree_hard_max <- 100L
.np_glp_degree_warn_threshold <- 25L

.np_warn_high_glp_degree <- function(value, argname = "degree") {
  value <- as.integer(value)
  if (!length(value))
    return(invisible(NULL))

  threshold <- .np_glp_degree_warn_threshold
  if (any(value > threshold)) {
    warning(
      sprintf(
        "%s contains unusually large polynomial degree values above %d; numerical instability is possible",
        argname,
        threshold
      ),
      call. = FALSE
    )
  }

  invisible(NULL)
}

npValidateGlpDegree <- function(regtype, degree, ncon, argname = "degree") {
  degree.max <- .np_glp_degree_hard_max

  if (!identical(regtype, "lp"))
    return(NULL)

  if (ncon == 0L) {
    if (is.null(degree))
      stop(sprintf("%s must be 0 when regtype='lp' has no continuous predictors",
                   argname),
           call. = FALSE)
    if (!length(degree))
      return(integer(0))
    if (!is.numeric(degree) ||
        length(degree) != 1L ||
        anyNA(degree) ||
        any(!is.finite(degree)) ||
        degree != 0L)
      stop(sprintf("%s must be 0 when regtype='lp' has no continuous predictors",
                   argname),
           call. = FALSE)
    return(integer(0))
  }

  if (is.null(degree)) {
    stop(sprintf("%s must be supplied explicitly when regtype='lp'", argname))
  }

  if (length(degree) != ncon)
    stop(sprintf("%s must have one entry per continuous predictor (%d expected, got %d)",
                 argname, ncon, length(degree)))

  if (!is.numeric(degree))
    stop(sprintf("%s must contain finite non-negative integers", argname))

  if (anyNA(degree) || any(!is.finite(degree)))
    stop(sprintf("%s must contain finite non-negative integers", argname))

  if (any(degree < 0))
    stop(sprintf("%s must contain finite non-negative integers", argname))

  if (any(degree != floor(degree)))
    stop(sprintf("%s must contain finite non-negative integers", argname))

  if (any(degree > degree.max))
    stop(sprintf("%s must contain finite non-negative integers in [0,%d]",
                 argname, degree.max))

  .np_warn_high_glp_degree(degree, argname = argname)

  as.integer(degree)
}

npSetupGlpDegree <- function(regtype,
                             degree,
                             ncon,
                             degree.select = c("manual", "coordinate", "exhaustive")) {
  if (!identical(regtype, "lp"))
    return(degree)

  degree.select <- match.arg(degree.select, c("manual", "coordinate", "exhaustive"))
  if (!is.null(degree) || identical(degree.select, "manual"))
    return(degree)

  if (ncon == 0L)
    return(integer(0))

  rep.int(1L, ncon)
}

npValidateGlpBernstein <- function(regtype, bernstein.basis, argname = "bernstein.basis") {
  if (!identical(regtype, "lp"))
    return(FALSE)

  if (is.null(bernstein.basis))
    bernstein.basis <- FALSE

  if (!is.logical(bernstein.basis) || length(bernstein.basis) != 1L || is.na(bernstein.basis))
    stop(sprintf("%s must be TRUE or FALSE", argname))

  isTRUE(bernstein.basis)
}

npValidateScalarLogical <- function(value, argname) {
  value <- as.logical(value)
  if (length(value) != 1L || is.na(value))
    stop(sprintf("'%s' must be TRUE or FALSE", argname))
  value
}

npRejectLegacyBooleanErrors <- function(dots, where) {
  dot.names <- if (is.list(dots)) names(dots) else as.character(dots)
  if (!is.null(dot.names) && any(dot.names == "errors", na.rm = TRUE)) {
    stop(sprintf(
      "%s no longer accepts the Boolean estimation argument 'errors'; use 'se' instead",
      where
    ), call. = FALSE)
  }
  invisible(TRUE)
}

npRejectLegacyBootstrapCount <- function(dot.names, where) {
  if (!is.null(dot.names) && any(dot.names == "boot.num", na.rm = TRUE)) {
    stop(sprintf(
      "%s no longer accepts 'boot.num'; use 'B' instead",
      where
    ), call. = FALSE)
  }
  invisible(TRUE)
}

npValidateNomadControl <- function(value, argname = "nomad") {
  if (is.logical(value))
    return(if (npValidateScalarLogical(value, argname)) "true" else "false")

  if (!is.character(value) || length(value) != 1L || is.na(value))
    stop(sprintf("'%s' must be TRUE, FALSE, or \"auto\"", argname), call. = FALSE)

  token <- tolower(trimws(value))
  if (token %in% c("true", "false", "auto"))
    return(token)

  stop(sprintf("'%s' must be TRUE, FALSE, or \"auto\"", argname), call. = FALSE)
}

npNomadControlRequested <- function(value, argname = "nomad") {
  npValidateNomadControl(value, argname) %in% c("true", "auto")
}

npValidateNewdataColumns <- function(newdata, required, argname = "newdata") {
  nd <- toFrame(newdata)
  required <- unique(as.character(required))
  required <- required[nzchar(required)]
  missing.names <- setdiff(required, names(nd))
  if (length(missing.names) > 0L) {
    stop(sprintf("%s must contain columns: %s",
                 argname, paste(shQuote(required), collapse = ", ")),
         call. = FALSE)
  }
  invisible(TRUE)
}

npValidateNewdataFormula <- function(newdata, formula, include.response = TRUE,
                                     argname = "newdata") {
  tt <- terms(formula)
  if (!isTRUE(include.response))
    tt <- delete.response(tt)
  npValidateNewdataColumns(newdata, all.vars(tt), argname = argname)
}

.np_prepare_nomad_shortcut <- function(nomad,
                                       call_names,
                                       preset,
                                       values,
                                       where = "npregbw") {
  call_names <- if (is.null(call_names)) character(0) else call_names[nzchar(call_names)]
  nomad.mode <- if ("nomad" %in% call_names) {
    npValidateNomadControl(nomad, "nomad")
  } else {
    "false"
  }
  nomad.enabled <- nomad.mode %in% c("true", "auto")

  metadata <- list(
    enabled = isTRUE(nomad.enabled),
    where = where,
    preset = "lp_nomad",
    source = if (identical(nomad.mode, "auto")) "auto" else if (identical(nomad.mode, "true")) "explicit" else "default",
    nomad = nomad.mode,
    auto.filled = character(0),
    user.supplied = character(0),
    normalized.values = preset
  )

  if (!isTRUE(nomad.enabled))
    return(list(enabled = FALSE, values = values, metadata = metadata))

  auto.filled <- character(0)
  user.supplied <- intersect(names(preset), call_names)

  for (arg in names(preset)) {
    if (!(arg %in% call_names)) {
      values[[arg]] <- preset[[arg]]
      auto.filled <- c(auto.filled, arg)
    }
  }

  metadata$auto.filled <- auto.filled
  metadata$user.supplied <- user.supplied
  metadata$normalized.values <- values[names(preset)]

  list(enabled = TRUE, values = values, metadata = metadata)
}

.np_attach_nomad_shortcut <- function(obj, metadata) {
  if (isTRUE(metadata$enabled))
    obj$nomad.shortcut <- metadata
  obj
}

.np_nomad_sum_time <- function(nomad.time = NULL,
                               powell.time = NULL,
                               fallback = NULL) {
  pieces <- c(
    if (!is.null(nomad.time) && length(nomad.time)) as.double(nomad.time[1L]) else NA_real_,
    if (!is.null(powell.time) && length(powell.time)) as.double(powell.time[1L]) else NA_real_
  )

  if (any(is.finite(pieces)))
    return(sum(pieces, na.rm = TRUE))

  if (!is.null(fallback) && length(fallback) && is.finite(as.double(fallback[1L])))
    return(as.double(fallback[1L]))

  NA_real_
}

.npRmpi_reconcile_nomad_search_timing <- function(search.result) {
  if (!is.list(search.result))
    return(search.result)

  optim.time <- .np_nomad_sum_time(
    nomad.time = search.result$nomad.time,
    powell.time = search.result$powell.time,
    fallback = search.result$optim.time
  )

  if (is.finite(optim.time))
    search.result$optim.time <- optim.time

  search.result
}

.npRmpi_reconcile_nomad_bws_timing <- function(bws) {
  if (!is.list(bws))
    return(bws)

  optim.time <- .np_nomad_sum_time(
    nomad.time = bws$nomad.time,
    powell.time = bws$powell.time,
    fallback = bws$total.time
  )

  if (is.finite(optim.time))
    bws$total.time <- optim.time

  if (is.list(bws$degree.search)) {
    degree.optim <- .np_nomad_sum_time(
      nomad.time = bws$degree.search$nomad.time,
      powell.time = bws$degree.search$powell.time,
      fallback = bws$degree.search$optim.time
    )
    if (is.finite(degree.optim))
      bws$degree.search$optim.time <- degree.optim
  }

  bws
}

.npRmpi_restore_nomad_fit_bws_metadata <- function(result, bws) {
  if (!is.list(result) || !is.list(result$bws) || !is.list(bws))
    return(result)

  bws <- .npRmpi_reconcile_nomad_bws_timing(bws)
  result$bws <- .npRmpi_reconcile_nomad_bws_timing(result$bws)

  # Fit objects should preserve reconstruction metadata, telemetry, and labels
  # from the selected bandwidth object.
  bandwidth.metadata.fields <- c(
    "call",
    "formula",
    "terms",
    "xterms",
    "chromoly",
    "xnames",
    "ynames",
    "znames",
    "varnames",
    "vartitle",
    "vartitleabb",
    "rows.omit",
    "nobs.omit",
    "method",
    "pmethod",
    "fval",
    "ifval",
    "num.feval",
    "num.feval.fast",
    "fval.history",
    "eval.history",
    "invalid.history",
    "timing",
    "timing.profile",
    "degree.search",
    "nomad.shortcut"
  )
  for (field in bandwidth.metadata.fields) {
    if (!is.null(bws[[field]]))
      result$bws[[field]] <- bws[[field]]
  }

  if (!is.null(bws$nomad.time) && is.finite(bws$nomad.time))
    result$nomad.time <- as.double(bws$nomad.time)

  if (!is.null(bws$powell.time) && is.finite(bws$powell.time))
    result$powell.time <- as.double(bws$powell.time)

  optim.time <- .np_nomad_sum_time(
    nomad.time = result$nomad.time,
    powell.time = result$powell.time,
    fallback = bws$total.time
  )
  if (is.finite(optim.time))
    result$optim.time <- optim.time

  if (is.finite(result$optim.time) &&
      !is.null(result$fit.time) &&
      is.finite(result$fit.time))
    result$total.time <- as.double(result$optim.time) + as.double(result$fit.time)

  if ((is.null(result$bws$nomad.time) || !is.finite(result$bws$nomad.time)) &&
      !is.null(bws$nomad.time) && is.finite(bws$nomad.time))
    result$bws$nomad.time <- as.double(bws$nomad.time)

  if ((is.null(result$bws$powell.time) || !is.finite(result$bws$powell.time)) &&
      !is.null(bws$powell.time) && is.finite(bws$powell.time))
    result$bws$powell.time <- as.double(bws$powell.time)

  if (!is.null(bws$total.time) && is.finite(bws$total.time))
    result$bws$total.time <- as.double(bws$total.time)

  result$bws <- .npRmpi_reconcile_nomad_bws_timing(result$bws)

  result
}

.np_nomad_validate_inner_multistart <- function(call_names = character(),
                                                dot.args = list(),
                                                nomad.nmulti = 0L,
                                                regtype,
                                                automatic.degree.search,
                                                search.engine) {
  if (is.null(call_names))
    call_names <- character()
  dot.names <- names(dot.args)
  if (is.null(dot.names))
    dot.names <- character()

  inner.named <- ("nomad.nmulti" %in% call_names) || ("nomad.nmulti" %in% dot.names)
  inner.raw <- if ("nomad.nmulti" %in% dot.names) dot.args[["nomad.nmulti"]] else nomad.nmulti
  inner.nmulti <- if (inner.named) {
    npValidateNonNegativeInteger(inner.raw, "nomad.nmulti")
  } else {
    0L
  }

  regtype.value <- if (length(regtype)) as.character(regtype)[1L] else ""
  search.engine.value <- if (length(search.engine)) as.character(search.engine)[1L] else ""

  if (inner.named &&
      (!identical(regtype.value, "lp") ||
       !isTRUE(automatic.degree.search) ||
       !(search.engine.value %in% c("nomad", "nomad+powell")))) {
    stop("nomad.nmulti is only supported when regtype='lp', automatic degree search is active, and search.engine is 'nomad' or 'nomad+powell'")
  }

  list(named = inner.named, nmulti = inner.nmulti)
}

npValidateNonNegativeInteger <- function(value, argname) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 0 || value != floor(value))
    stop(sprintf("'%s' must be a non-negative integer", argname))
  as.integer(value)
}

npDefaultNmulti <- function(p) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) ||
      !is.finite(p) || p < 1 || p != floor(p))
    stop("'p' must be a positive integer")
  min(2L, as.integer(p))
}

npValidatePositiveInteger <- function(value, argname) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1 || value != floor(value))
    stop(sprintf("'%s' must be a positive integer", argname))
  as.integer(value)
}

npValidateNmulti <- function(value, argname = "nmulti") {
  npValidatePositiveInteger(value, argname)
}

npValidateBwsolver <- function(value, argname = "bwsolver") {
  match.arg(value, c("powell", "mads", "mads+powell"))
}

npBwsolverUsesMads <- function(value) {
  npValidateBwsolver(value) %in% c("mads", "mads+powell")
}

npRejectUnsupportedBwsolver <- function(dots, where) {
  if (!is.list(dots) || !("bwsolver" %in% names(dots)))
    return(invisible(FALSE))
  stop(sprintf(
    "bwsolver is not supported by %s; use that family's documented optimizer controls",
    where
  ), call. = FALSE)
}

npValidatePositiveFiniteNumeric <- function(value, argname) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value <= 0)
    stop(sprintf("'%s' must be a positive finite numeric scalar", argname))
  as.double(value)
}

npValidateRegressionPenaltyMultiplier <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1)
    stop(paste(
      "'penalty.multiplier' must be a finite numeric scalar",
      "greater than or equal to 1"
    ))
  as.double(value)
}

npScaleFactorSearchOldNames <- c(
  "cfac.init",
  "lbc.init",
  "hbc.init",
  "scale.factor.lower.bound"
)

npScaleFactorSearchNewNames <- c(
  cfac.init = "scale.factor.init",
  lbc.init = "scale.factor.init.lower",
  hbc.init = "scale.factor.init.upper",
  scale.factor.lower.bound = "scale.factor.search.lower"
)

npRejectRenamedScaleFactorSearchArgs <- function(arg.names,
                                                 where = "bandwidth search") {
  old <- intersect(npScaleFactorSearchOldNames, arg.names)
  if (!length(old))
    return(invisible(NULL))

  messages <- sprintf("'%s' has been renamed to '%s'",
                      old,
                      unname(npScaleFactorSearchNewNames[old]))
  stop(sprintf("%s: %s", where, paste(messages, collapse = "; ")),
       call. = FALSE)
}

npRejectUnsupportedLpDegreeSearchArgs <- function(arg.names,
                                                  where = "bandwidth search") {
  if (is.null(arg.names) || !length(arg.names))
    return(invisible(NULL))

  unsupported <- c(
    "nomad", "nomad.nmulti", "nomad.remin",
    "search.engine",
    "degree", "degree.select", "degree.min", "degree.max", "degree.start",
    "degree.restarts", "degree.max.cycles", "degree.verify",
    "random.seed",
    "regtype", "basis", "bernstein.basis"
  )
  bad <- intersect(unsupported, arg.names[nzchar(arg.names)])
  if (!length(bad))
    return(invisible(NULL))

  labels <- paste(sprintf("'%s'", bad), collapse = ", ")
  stop(sprintf("unused argument%s in %s: %s",
               if (length(bad) == 1L) "" else "s",
               where,
               labels),
       call. = FALSE)
}

npValidateScaleFactorLowerBound <- function(value,
                                            argname = "scale.factor.search.lower") {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 0) {
    stop(sprintf("'%s' must be a nonnegative finite numeric scalar", argname),
         call. = FALSE)
  }

  as.double(value)
}

npResolveScaleFactorLowerBound <- function(value,
                                           fallback = 0.1,
                                           argname = "scale.factor.search.lower") {
  if (is.null(value))
    return(as.double(fallback))

  npValidateScaleFactorLowerBound(value, argname = argname)
}

# Search admission only: repeated response endpoints can make beta CVLS prefer
# a vanishing bandwidth. This conservative policy is not a divergence theorem
# for signed LP weights. Keep the positive-floor fast path lazy in the data.
.np_beta_cvls_search_admission <- function(bws, response, lower, automatic,
                                           conditional = FALSE,
                                           companion = NULL,
                                           where = "density bandwidth search") {
  if (!automatic || lower > 0 ||
      !identical(bws[["type"]], "fixed") ||
      !identical(bws[["method"]], "cv.ls"))
    return(invisible(NULL))
  kernel <- if (conditional) bws[["cykertype"]] else bws[["ckertype"]]
  if (!identical(kernel, "beta"))
    return(invisible(NULL))

  continuous <- if (conditional) bws[["iycon"]] else bws[["icon"]]
  if (!any(continuous))
    return(invisible(NULL))
  lb <- if (conditional) bws[["cykerlb"]] else bws[["ckerlb"]]
  ub <- if (conditional) bws[["cykerub"]] else bws[["ckerub"]]
  response <- toFrame(response)
  keep <- if (is.null(companion)) complete.cases(response) else
    complete.cases(response, toFrame(companion))
  for (j in which(continuous)) {
    y <- response[[j]][keep]
    if (sum(y == lb[j]) > 1L || sum(y == ub[j]) > 1L)
      stop(sprintf(paste0(
        "%s: automatic fixed-bandwidth beta CVLS with repeated response ",
        "endpoints requires a positive 'scale.factor.search.lower'; ",
        "the default is 0.1"), where), call. = FALSE)
  }
  invisible(NULL)
}

npResolveScaleFactorSearchLower <- function(value,
                                            fallback = 0.1,
                                            argname = "scale.factor.search.lower") {
  npResolveScaleFactorLowerBound(value, fallback = fallback, argname = argname)
}

npGetScaleFactorSearchLower <- function(object,
                                        fallback = 0.1,
                                        argname = "scale.factor.search.lower") {
  new <- object[["scale.factor.search.lower"]]
  old <- object[["scale.factor.lower.bound"]]

  if (!is.null(new) && !is.null(old)) {
    new.value <- npResolveScaleFactorSearchLower(new, fallback = fallback,
                                                 argname = "scale.factor.search.lower")
    old.value <- npResolveScaleFactorSearchLower(old, fallback = fallback,
                                                 argname = "scale.factor.lower.bound")
    if (!identical(new.value, old.value)) {
      stop(sprintf(
        "%s conflicts with legacy 'scale.factor.lower.bound' (%.15g versus %.15g)",
        argname,
        new.value,
        old.value
      ), call. = FALSE)
    }
    return(new.value)
  }

  if (!is.null(new))
    return(npResolveScaleFactorSearchLower(new, fallback = fallback,
                                           argname = argname))

  npResolveScaleFactorSearchLower(old, fallback = fallback,
                                  argname = "scale.factor.lower.bound")
}

npSetScaleFactorSearchLower <- function(object, value, fallback = 0.1) {
  object[["scale.factor.search.lower"]] <-
    npResolveScaleFactorSearchLower(value, fallback = fallback)
  object[["scale.factor.lower.bound"]] <- NULL
  object
}

npEffectiveContinuousStartLower <- function(scale.factor.init.lower,
                                            scale.factor.search.lower) {
  max(as.double(scale.factor.init.lower), as.double(scale.factor.search.lower))
}

npEffectiveContinuousStartPoint <- function(scale.factor.init,
                                            scale.factor.search.lower) {
  max(as.double(scale.factor.init), as.double(scale.factor.search.lower))
}

npContinuousSearchStartControls <- function(scale.factor.init.lower,
                                            scale.factor.init.upper,
                                            scale.factor.init,
                                            scale.factor.search.lower,
                                            where = "bandwidth search") {
  lbc.raw <- npValidatePositiveFiniteNumeric(scale.factor.init.lower,
                                             "scale.factor.init.lower")
  scale.factor.init.upper <- npValidatePositiveFiniteNumeric(scale.factor.init.upper,
                                             "scale.factor.init.upper")
  cfac.raw <- npValidatePositiveFiniteNumeric(scale.factor.init,
                                             "scale.factor.init")
  scale.factor.search.lower <- npValidateScaleFactorLowerBound(
    scale.factor.search.lower,
    "scale.factor.search.lower"
  )

  lbc.effective <- npEffectiveContinuousStartLower(
    lbc.raw,
    scale.factor.search.lower
  )
  cfac.effective <- npEffectiveContinuousStartPoint(
    cfac.raw,
    scale.factor.search.lower
  )

  if (scale.factor.init.upper < lbc.effective) {
    stop(sprintf(
      "%s: 'scale.factor.init.upper' must be greater than or equal to max('scale.factor.init.lower', 'scale.factor.search.lower') (effective lower %.15g; scale.factor.init.upper %.15g)",
      where,
      lbc.effective,
      scale.factor.init.upper
    ), call. = FALSE)
  }

  list(
    scale.factor.init.lower = lbc.effective,
    scale.factor.init.upper = scale.factor.init.upper,
    scale.factor.init = cfac.effective
  )
}

npValidateLpBasis <- function(regtype, basis, argname = "basis") {
  if (!identical(regtype, "lp"))
    return("glp")

  if (is.null(basis))
    basis <- "glp"

  basis <- match.arg(as.character(basis), c("glp", "additive", "tensor"))
  basis
}

npLpBasisCode <- function(basis) {
  basis.value <- if (is.null(basis) || !length(basis)) "glp" else basis
  switch(tolower(basis.value),
         additive = 0L,
         glp = 1L,
         tensor = 2L,
         1L)
}

npValidateGlpGradientOrder <- function(regtype,
                                       gradient.order,
                                       ncon,
                                       argname = "gradient.order") {
  degree.max <- 12L

  if (!identical(regtype, "lp"))
    return(NULL)

  if (ncon == 0L)
    return(npValidateCategoricalFirstDifferenceGradientOrder(
      gradient.order = gradient.order,
      argname = argname
    ))

  if (is.null(gradient.order))
    gradient.order <- rep.int(1L, ncon)

  if (!length(gradient.order) && ncon == 0L)
    return(integer(0))

  if (length(gradient.order) == 1L && ncon > 1L)
    gradient.order <- rep.int(gradient.order, ncon)

  if (length(gradient.order) != ncon)
    stop(sprintf("%s must have one entry per continuous predictor (%d expected, got %d)",
                 argname, ncon, length(gradient.order)))

  if (!is.numeric(gradient.order))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (anyNA(gradient.order) || any(!is.finite(gradient.order)))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(gradient.order <= 0))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(gradient.order != floor(gradient.order)))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(gradient.order > degree.max))
    stop(sprintf("%s must contain integers in [1,%d]", argname, degree.max))

  as.integer(gradient.order)
}

npValidateCategoricalFirstDifferenceGradientOrder <- function(
    gradient.order,
    argname = "gradient.order",
    where = "categorical gradients/effects") {
  if (is.null(gradient.order) || !length(gradient.order))
    return(integer(0))

  if (!is.numeric(gradient.order))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (anyNA(gradient.order) || any(!is.finite(gradient.order)))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(gradient.order <= 0))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(gradient.order != floor(gradient.order)))
    stop(sprintf("%s must contain finite positive integers", argname))

  if (any(as.integer(gradient.order) != 1L)) {
    stop(sprintf("%s support only first differences for ordered/unordered predictors",
                 where),
         call. = FALSE)
  }

  integer(0)
}

.np_singleindex_reject_higher_gradient_order <- function(
    dots,
    where = "npindex") {
  order.names <- intersect("gradient.order", names(dots))
  for (argname in order.names) {
    value <- dots[[argname]]
    if (is.null(value))
      next
    if (!is.numeric(value) || !length(value) || anyNA(value) ||
        any(!is.finite(value)) || any(value <= 0) ||
        any(value != floor(value))) {
      stop(sprintf("%s must contain finite positive integers", argname),
           call. = FALSE)
    }
    if (any(as.integer(value) != 1L)) {
      stop(sprintf(
        "%s supports only first-order gradients; %s > 1 is not supported",
        where,
        argname
      ), call. = FALSE)
    }
  }
  invisible(NULL)
}

npValidateFirstDerivativeOrder <- function(regtype,
                                      gradient.order,
                                      ncon,
                                      argname = "gradient.order",
                                      where = "local-constant regression") {
  if (!regtype %in% c("lc", "ll"))
    return(invisible(NULL))

  gradient.order <- npValidateGlpGradientOrder(
    regtype = "lp",
    gradient.order = gradient.order,
    ncon = ncon,
    argname = argname
  )
  if (any(gradient.order != 1L)) {
    stop(sprintf("%s supports only first derivatives for regtype='%s'; use regtype='lp' with sufficient degree for higher-order derivatives",
                 where, regtype),
         call. = FALSE)
  }

  gradient.order
}

npValidateLcGradientOrder <- function(regtype, gradient.order, ncon,
                                      argname = "gradient.order",
                                      where = "local-constant regression") {
  if (!identical(regtype, "lc"))
    return(invisible(NULL))
  npValidateFirstDerivativeOrder(regtype, gradient.order, ncon, argname, where)
}

npGlpDegree0FirstDerivativeLcOk <- function(regtype.engine,
                                            degree.engine,
                                            gradient.order,
                                            ncon) {
  identical(regtype.engine, "lp") &&
    ncon > 0L &&
    length(degree.engine) == ncon &&
    all(degree.engine == 0L) &&
    length(gradient.order) == ncon &&
    all(gradient.order == 1L)
}

npGlpCategoricalEffectsRequired <- function(regtype.engine,
                                             degree.engine,
                                             ncat,
                                             gradients) {
  isTRUE(gradients) &&
    identical(regtype.engine, "lp") &&
    as.integer(ncat)[1L] > 0L &&
    length(degree.engine) > 0L &&
    any(as.integer(degree.engine) > 0L)
}

npGlpGradientAvailability <- function(regtype.engine,
                                      degree.engine,
                                      gradient.order,
                                      ncon,
                                      allow.lp0.lc.first = TRUE,
                                      where = "local-polynomial estimator") {
  if (!identical(regtype.engine, "lp") || ncon == 0L)
    return(rep.int(TRUE, ncon))

  degree.engine <- as.integer(degree.engine)
  gradient.order <- as.integer(gradient.order)

  if (length(degree.engine) != ncon || length(gradient.order) != ncon) {
    stop(sprintf("%s received incoherent local-polynomial derivative metadata", where),
         call. = FALSE)
  }

  available <- gradient.order <= degree.engine
  if (isTRUE(allow.lp0.lc.first) &&
      npGlpDegree0FirstDerivativeLcOk(
        regtype.engine = regtype.engine,
        degree.engine = degree.engine,
        gradient.order = gradient.order,
        ncon = ncon
      )) {
    available[] <- TRUE
  }

  available
}

npGlpGradientUnavailableSummary <- function(degree.engine,
                                            gradient.order,
                                            available,
                                            con.names = NULL) {
  bad <- which(!available)
  if (!length(bad))
    return(character(0))

  if (is.null(con.names) || length(con.names) != length(available)) {
    con.names <- paste0("continuous[", seq_along(available), "]")
  }

  sprintf("%s (requested order %d, degree %d)",
          con.names[bad],
          as.integer(gradient.order)[bad],
          as.integer(degree.engine)[bad])
}

npStopGlpGradientNoneAvailable <- function(where,
                                           action = "provide",
                                           degree.engine,
                                           gradient.order,
                                           available,
                                           con.names = NULL) {
  if (!length(available) || any(available)) {
    stop(sprintf("%s received an invalid all-unavailable derivative condition", where),
         call. = FALSE)
  }

  unavailable <- npGlpGradientUnavailableSummary(
    degree.engine = degree.engine,
    gradient.order = gradient.order,
    available = available,
    con.names = con.names
  )
  if (!length(unavailable)) {
    stop(sprintf("%s received incoherent all-unavailable derivative metadata", where),
         call. = FALSE)
  }

  stop(sprintf(
    paste0(
      "%s cannot %s the requested derivatives because no requested component ",
      "is available (no available derivative components) at the fitted polynomial ",
      "degrees: %s. Lower gradient.order ",
      "for at least one continuous predictor or refit with sufficient polynomial degree."
    ),
    where,
    action,
    paste(unavailable, collapse = "; ")
  ), call. = FALSE)
}

npCategoricalFirstDifferenceFrames <- function(exdat, index, where) {
  exdat <- toFrame(exdat)
  index <- as.integer(index)[1L]
  if (is.na(index) || index < 1L || index > ncol(exdat)) {
    stop(sprintf("%s received an invalid categorical coordinate", where),
         call. = FALSE)
  }

  x <- exdat[[index]]
  if (!is.factor(x)) {
    stop(sprintf("%s received a non-categorical coordinate", where),
         call. = FALSE)
  }

  lev <- levels(x)
  if (!length(lev)) {
    stop(sprintf("%s received a categorical coordinate without levels", where),
         call. = FALSE)
  }

  code <- as.integer(x)
  lower.code <- rep.int(1L, length(code))
  upper.code <- code
  if (is.ordered(x)) {
    if (length(lev) < 2L) {
      lower.code[] <- 1L
      upper.code[] <- 1L
    } else {
      lower.code <- pmax.int(code - 1L, 1L)
      first <- !is.na(code) & code == 1L
      upper.code[first] <- 2L
    }
  }

  lower <- upper <- exdat
  lower[[index]] <- .np_factor_with_levels(
    lev[lower.code], levels = lev, ordered = is.ordered(x)
  )
  upper[[index]] <- .np_factor_with_levels(
    lev[upper.code], levels = lev, ordered = is.ordered(x)
  )
  if (anyNA(lev)) {
    is.na(lower[[index]]) <- is.na(code)
    is.na(upper[[index]]) <- is.na(code)
  }

  list(lower = lower, upper = upper)
}

npWarnGlpGradientPartialAvailability <- function(where,
                                                 degree.engine,
                                                 gradient.order,
                                                 available,
                                                 con.names = NULL) {
  unavailable <- npGlpGradientUnavailableSummary(
    degree.engine = degree.engine,
    gradient.order = gradient.order,
    available = available,
    con.names = con.names
  )
  if (!length(unavailable))
    return(invisible(NULL))

  .np_warning(
    where,
    ": requested derivative order would exceed polynomial degree or is unavailable for ",
    paste(unavailable, collapse = ", "),
    "; returning NA for unavailable gradient component(s)",
    call. = FALSE
  )

  invisible(NULL)
}

npValidateGlpGradientDegree <- function(regtype.engine,
                                        degree.engine,
                                        gradient.order,
                                        ncon,
                                        where = "local-polynomial estimator",
                                        allow.lp0.lc.first = TRUE) {
  if (!identical(regtype.engine, "lp") || ncon == 0L)
    return(invisible(gradient.order))

  degree.engine <- as.integer(degree.engine)
  gradient.order <- as.integer(gradient.order)

  if (!length(degree.engine) || !length(gradient.order))
    return(invisible(gradient.order))

  if (length(degree.engine) != ncon || length(gradient.order) != ncon) {
    stop(sprintf("%s received incoherent local-polynomial derivative metadata", where),
         call. = FALSE)
  }

  if (isTRUE(allow.lp0.lc.first) &&
      npGlpDegree0FirstDerivativeLcOk(
        regtype.engine = regtype.engine,
        degree.engine = degree.engine,
        gradient.order = gradient.order,
        ncon = ncon
      ))
    return(invisible(gradient.order))

  bad <- which(gradient.order > degree.engine)
  if (length(bad)) {
    stop(sprintf(
      "%s supports derivative orders only up to the fitted polynomial degree; requested order %s for degree %s",
      where,
      paste(gradient.order[bad], collapse = ","),
      paste(degree.engine[bad], collapse = ",")
    ), call. = FALSE)
  }

  invisible(gradient.order)
}

npExactRequiredField <- function(object, field, where) {
  if (!is.list(object))
    stop(sprintf("%s must be a list-like bandwidth object", where),
         call. = FALSE)

  object.names <- names(object)
  matches <- if (is.null(object.names)) {
    integer(0L)
  } else {
    which(!is.na(object.names) & object.names == field)
  }
  if (length(matches) == 0L) {
    stop(sprintf("%s is missing required field '%s'", where, field),
         call. = FALSE)
  }
  if (length(matches) > 1L) {
    stop(sprintf("%s contains duplicate field '%s'", where, field),
         call. = FALSE)
  }

  object[[matches[[1L]]]]
}

npValidateConditionalRegEngineState <- function(regtype.engine,
                                                 basis.engine,
                                                 degree.engine,
                                                 bernstein.basis.engine,
                                                 ncon,
                                                 where = "conditional estimator") {
  ncon <- npValidateNonNegativeInteger(ncon, paste0(where, " ncon"))

  if (!is.character(regtype.engine) ||
      length(regtype.engine) != 1L ||
      is.na(regtype.engine) ||
      !(regtype.engine %in% c("lc", "lp"))) {
    stop(sprintf(
      "%s field 'regtype.engine' must be exactly 'lc' or 'lp'",
      where
    ), call. = FALSE)
  }

  if (!is.character(basis.engine) ||
      length(basis.engine) != 1L ||
      is.na(basis.engine) ||
      !(basis.engine %in% c("glp", "additive", "tensor"))) {
    stop(sprintf(
      "%s field 'basis.engine' must be exactly 'glp', 'additive', or 'tensor'",
      where
    ), call. = FALSE)
  }

  if (!is.numeric(degree.engine) ||
      length(degree.engine) != ncon ||
      anyNA(degree.engine) ||
      any(!is.finite(degree.engine)) ||
      any(degree.engine < 0) ||
      any(degree.engine != floor(degree.engine)) ||
      any(degree.engine > .np_glp_degree_hard_max)) {
    stop(sprintf(
      "%s field 'degree.engine' must contain %d finite non-negative integer value(s) in [0,%d]",
      where,
      ncon,
      .np_glp_degree_hard_max
    ), call. = FALSE)
  }
  degree.engine <- as.integer(degree.engine)

  if (!is.logical(bernstein.basis.engine) ||
      length(bernstein.basis.engine) != 1L ||
      is.na(bernstein.basis.engine)) {
    stop(sprintf(
      "%s field 'bernstein.basis.engine' must be TRUE or FALSE",
      where
    ), call. = FALSE)
  }

  if (identical(regtype.engine, "lc")) {
    if (any(degree.engine != 0L)) {
      stop(sprintf(
        "%s has incoherent local-constant engine state: 'degree.engine' must be all zero",
        where
      ), call. = FALSE)
    }
    if (isTRUE(bernstein.basis.engine)) {
      stop(sprintf(
        "%s has incoherent local-constant engine state: 'bernstein.basis.engine' must be FALSE",
        where
      ), call. = FALSE)
    }
  } else if (ncon == 0L) {
    stop(sprintf(
      "%s has incoherent local-polynomial engine state: 'lp' requires at least one continuous predictor",
      where
    ), call. = FALSE)
  }

  list(
    reg.engine = regtype.engine,
    basis.engine = basis.engine,
    degree.engine = degree.engine,
    bernstein.engine = bernstein.basis.engine,
    ncon = ncon
  )
}

npConditionalRegEngineSpec <- function(bws,
                                       where = "conditional estimator",
                                       ncon.field = "xncon") {
  npValidateConditionalRegEngineState(
    regtype.engine = npExactRequiredField(
      bws, "regtype.engine", where
    ),
    basis.engine = npExactRequiredField(
      bws, "basis.engine", where
    ),
    degree.engine = npExactRequiredField(
      bws, "degree.engine", where
    ),
    bernstein.basis.engine = npExactRequiredField(
      bws, "bernstein.basis.engine", where
    ),
    ncon = npExactRequiredField(
      bws, ncon.field, where
    ),
    where = where
  )
}

npValidatedConditionalRegSpec <- function(bws,
                                          where = "conditional estimator",
                                          ncon.field = "xncon",
                                          ncon = NULL) {
  state <- if (is.null(ncon)) {
    npConditionalRegEngineSpec(
      bws = bws,
      where = where,
      ncon.field = ncon.field
    )
  } else {
    npValidateConditionalRegEngineState(
      regtype.engine = npExactRequiredField(
        bws, "regtype.engine", where
      ),
      basis.engine = npExactRequiredField(
        bws, "basis.engine", where
      ),
      degree.engine = npExactRequiredField(
        bws, "degree.engine", where
      ),
      bernstein.basis.engine = npExactRequiredField(
        bws, "bernstein.basis.engine", where
      ),
      ncon = ncon,
      where = where
    )
  }

  spec <- npCanonicalConditionalRegSpec(
    regtype = npExactRequiredField(bws, "regtype", where),
    basis = npExactRequiredField(bws, "basis", where),
    degree = npExactRequiredField(bws, "degree", where),
    bernstein.basis = npExactRequiredField(
      bws, "bernstein.basis", where
    ),
    ncon = state$ncon,
    where = where
  )

  expected <- list(
    regtype.engine = state$reg.engine,
    basis.engine = state$basis.engine,
    degree.engine = state$degree.engine,
    bernstein.basis.engine = state$bernstein.engine
  )
  for (field in names(expected)) {
    if (!identical(spec[[field]], expected[[field]])) {
      stop(sprintf(
        "%s has incoherent public and canonical engine metadata for field '%s'",
        where,
        field
      ), call. = FALSE)
    }
  }

  spec
}

# Private demand for the ordinary scalar categorical influence post-pass only.
.np_conditional_cat_se_demand <- function(demand, ncat) {
  if (is.null(demand))
    return(rep.int(TRUE, ncat))
  if (identical(demand, FALSE))
    return(rep.int(FALSE, ncat))
  if (!is.logical(demand) || length(demand) != ncat || anyNA(demand))
    stop("invalid internal conditional categorical-SE demand", call. = FALSE)
  demand
}

.np_conditional_cat_se_request <- function(gradients, partial,
                                          categorical.effects, bws, demand) {
  if (!isTRUE(gradients) || isTRUE(partial) ||
      isTRUE(categorical.effects) || !any(demand))
    return(NULL)
  public.index <- which(bws$ixuno | bws$ixord)
  native.index <- c(which(bws$ixuno), which(bws$ixord))
  as.integer(demand[match(native.index, public.index)])
}

# Private demand for newly available partial-LP first-derivative errors only.
# Existing fully requested uncertainty and all point owners are unchanged.
.np_conditional_first_se_demand <- function(demand, ncon) {
  if (is.null(demand))
    return(rep.int(TRUE, ncon))
  if (identical(demand, FALSE))
    return(rep.int(FALSE, ncon))
  if (!is.logical(demand) || length(demand) != ncon || anyNA(demand))
    stop("invalid internal conditional first-SE demand", call. = FALSE)
  demand
}

.np_conditional_first_se_request <- function(gradients, partial, degree,
                                               order, available, demand) {
  if (!isTRUE(gradients) || !isTRUE(partial))
    return(NULL)
  mask <- available & order == 1L & demand
  if (!any(mask))
    return(NULL)
  if (length(degree) != length(order) || any(order[mask] > degree[mask]))
    stop("incoherent internal conditional first-SE request", call. = FALSE)
  list(order = as.integer(order), se = as.integer(mask))
}

.np_conditional_merge_first_se <- function(out, native.se, request, bws, enrow) {
  if (is.null(request))
    return(out)
  selected <- which(request[["se", exact = TRUE]] == 1L)
  native.se <- matrix(native.se, nrow = enrow, ncol = bws$xndim)
  out$congerr[, which(bws$ixcon)[selected]] <- native.se[, selected, drop = FALSE]
  out
}

npConditionalGradientOrder <- function(bws,
                                       reg.engine,
                                       gradient.order,
                                       where = "conditional estimator") {
  if (bws$xncon == 0L)
    return(integer(0))

  gorder <- if (is.null(gradient.order)) {
    rep.int(1L, bws$xncon)
  } else {
    npValidateGlpGradientOrder(
      regtype = "lp",
      gradient.order = gradient.order,
      ncon = bws$xncon
    )
  }

  if (!identical(reg.engine, "lp") && any(gorder > 1L)) {
    stop(sprintf(
      "%s supports gradient.order > 1 only for regtype='lp' continuous explanatory predictors",
      where
    ), call. = FALSE)
  }

  gorder
}

npCheckRegressionDesignCondition <- function(reg.code,
                                             xcon,
                                             basis = "glp",
                                             degree = NULL,
                                             bernstein.basis = FALSE,
                                             where = "npregbw", on.invalid = NULL,
                                             advice = NULL) {
  kappa.warn <- 1e8
  kappa.stop <- 1e12

  if (!identical(reg.code, REGTYPE_LP))
    return(invisible(NULL))

  xcon <- as.data.frame(xcon)
  n <- nrow(xcon)
  if (is.null(n) || n <= 0L)
    return(invisible(NULL))

  if (is.null(degree))
    stop(sprintf("%s: LP degree vector missing for design-conditioning check", where))
  B <- W.lp(xdat = xcon,
            degree = degree,
            basis = basis,
            bernstein.basis = isTRUE(bernstein.basis))

  p <- ncol(B)
  if (is.null(p) || p <= 0L)
    return(invisible(NULL))

  sv <- suppressWarnings(tryCatch(svd(B, nu = 0L, nv = 0L)$d, error = function(e) NULL))
  if (is.null(sv) || !length(sv))
    stop(sprintf("%s: unable to compute singular values for design-conditioning check", where))
  tol.rank <- max(dim(B)) * max(sv) * .Machine$double.eps
  r <- sum(sv > tol.rank)
  remedy <- if (is.null(advice))
    "For a raw basis, consider centring/scaling continuous predictors or using regtype='lp' with bernstein.basis=TRUE. Reduce polynomial degree or remove genuinely redundant predictors if needed." else advice
  if (r < p) {
    if (!is.null(on.invalid)) on.invalid(paste("polynomial design is rank deficient.", remedy))
    stop(sprintf("%s: regression design matrix is numerically rank deficient in the selected basis (rank=%d < p=%d). %s",
                 where, r, p, remedy))
  }

  kB <- suppressWarnings(tryCatch(kappa(B), error = function(e) Inf))
  if (!is.finite(kB))
    kB <- Inf

  if (kB > kappa.stop) {
    if (!is.null(on.invalid)) on.invalid(paste("polynomial design is severely ill-conditioned.", remedy))
    stop(sprintf("%s: regression design matrix is severely ill-conditioned (kappa(B)=%.3e > %.1e). %s",
                 where, kB, kappa.stop, remedy))
  }

  if (kB > kappa.warn) {
    if (is.null(advice))
      advice <- "For a raw basis, consider centring/scaling continuous predictors or using regtype='lp' with bernstein.basis=TRUE; otherwise consider lower degree or less collinear predictors."
    .np_warning(sprintf("%s: regression design matrix is ill-conditioned (kappa(B)=%.3e > %.1e). Estimation may rely heavily on ridging. %s",
                    where, kB, kappa.warn, advice),
            call. = FALSE, immediate. = TRUE)
  }

  invisible(NULL)
}

npRegtypeToC <- function(regtype, degree, ncon, context = "npreg") {
  # Internal regression-type codes:
  # Public lc and explicit all-zero lp share the canonical scalar LP0 engine.
  # Positive-degree ll/lp use the general LP engine.
  if (identical(regtype, "lc"))
    return(list(code = REGTYPE_LP0, degree = rep.int(0L, ncon)))

  if (identical(regtype, "ll"))
    return(list(code = REGTYPE_LP, degree = rep.int(1L, ncon)))

  degree <- npValidateGlpDegree(regtype, degree, ncon)

  list(
    code = if (length(degree) == 0L || all(degree == 0L))
      REGTYPE_LP0
    else
      REGTYPE_LP,
    degree = degree
  )
}

npIsCanonicalLp0 <- function(regtype.engine, degree.engine, ncon) {
  state <- npValidateConditionalRegEngineState(
    regtype.engine = regtype.engine,
    basis.engine = "glp",
    degree.engine = degree.engine,
    bernstein.basis.engine = FALSE,
    ncon = ncon,
    where = "conditional local-polynomial state"
  )

  identical(state$reg.engine, "lc") ||
    all(state$degree.engine == 0L)
}

npIsCanonicalLp0Spec <- function(spec, ncon) {
  npIsCanonicalLp0(
    regtype.engine = npExactRequiredField(
      spec, "regtype.engine", "conditional local-polynomial specification"
    ),
    degree.engine = npExactRequiredField(
      spec, "degree.engine", "conditional local-polynomial specification"
    ),
    ncon = ncon
  )
}

npConditionalRegtypeCode <- function(regtype.engine, degree.engine, ncon) {
  if (npIsCanonicalLp0(regtype.engine = regtype.engine,
                       degree.engine = degree.engine,
                       ncon = ncon))
    REGTYPE_LP0
  else
    REGTYPE_LP
}

npCanonicalConditionalRegSpec <- function(regtype = c("lc", "ll", "lp"),
                                          basis = c("glp", "additive", "tensor"),
                                          degree = NULL,
                                          bernstein.basis = FALSE,
                                          ncon,
                                          where = "npc*") {
  regtype <- match.arg(regtype)
  ncon <- npValidateNonNegativeInteger(ncon, "ncon")
  basis <- npValidateLpBasis(regtype = "lp", basis = basis)
  bernstein.basis <- npValidateGlpBernstein(regtype = "lp",
                                            bernstein.basis = bernstein.basis)

  if (identical(regtype, "lc")) {
    degree <- rep.int(0L, ncon)
    return(list(
      regtype = "lc",
      basis = basis,
      degree = degree,
      bernstein.basis = FALSE,
      regtype.engine = "lc",
      basis.engine = basis,
      degree.engine = degree,
      bernstein.basis.engine = FALSE
    ))
  }

  if (identical(regtype, "ll")) {
    if (ncon == 0L)
      stop(sprintf("%s: regtype='ll' requires at least one continuous predictor; use regtype='lc' for categorical-only predictors",
                   where),
           call. = FALSE)

    if (ncon > 0L) {
      degree <- rep.int(1L, ncon)
      basis <- "glp"
    } else {
      degree <- integer(0)
      basis <- "glp"
    }

    return(list(
      regtype = "ll",
      basis = basis,
      degree = degree,
      bernstein.basis = FALSE,
      regtype.engine = if (ncon > 0L) "lp" else "lc",
      basis.engine = basis,
      degree.engine = degree,
      bernstein.basis.engine = FALSE
    ))
  }

  degree <- npValidateGlpDegree(regtype = "lp",
                                degree = degree,
                                ncon = ncon)
  if (ncon == 0L && length(degree) == 0L)
    bernstein.basis <- FALSE
  list(
    regtype = "lp",
    basis = basis,
    degree = degree,
    bernstein.basis = bernstein.basis,
    regtype.engine = if (ncon > 0L) "lp" else "lc",
    basis.engine = basis,
    degree.engine = degree,
    bernstein.basis.engine = bernstein.basis
  )
}

npResolveCanonicalConditionalRegSpec <- function(mc.names,
                                                 regtype = c("lc", "ll", "lp"),
                                                 basis = c("glp", "additive", "tensor"),
                                                 degree = NULL,
                                                 bernstein.basis = FALSE,
                                                 ncon,
                                                 where = "npreg") {
  mc.names <- if (is.null(mc.names)) character(0) else as.character(mc.names)
  regtype.named <- any(mc.names == "regtype")
  basis.named <- any(mc.names == "basis")
  degree.named <- any(mc.names == "degree")
  bernstein.named <- any(mc.names == "bernstein.basis")

  regtype <- if (regtype.named) match.arg(regtype) else "lc"

  if (identical(regtype, "lc") && (basis.named || degree.named || bernstein.named)) {
    stop("regtype='lc' does not accept basis/degree/bernstein.basis; use regtype='lp' for local-polynomial controls")
  }

  if (identical(regtype, "ll")) {
    if (degree.named) {
      degree <- npValidateGlpDegree(regtype = "lp", degree = degree, ncon = ncon)
      if (!identical(as.integer(degree), rep.int(1L, ncon)))
        stop("regtype='ll' uses canonical LP(degree=1, basis='glp'); remove 'degree' or use regtype='lp'")
    }
    if (basis.named) {
      basis <- match.arg(basis)
      if (!identical(basis, "glp"))
        stop("regtype='ll' uses canonical basis='glp'; use regtype='lp' for alternate LP bases")
    }
    if (bernstein.named) {
      bernstein.basis <- npValidateGlpBernstein(regtype = "lp",
                                                bernstein.basis = bernstein.basis)
      if (isTRUE(bernstein.basis))
        stop("regtype='ll' uses canonical bernstein.basis=FALSE; use regtype='lp' for Bernstein LP")
    }
  }

  npCanonicalConditionalRegSpec(
    regtype = regtype,
    basis = basis,
    degree = degree,
    bernstein.basis = bernstein.basis,
    ncon = ncon,
    where = where
  )
}

npRejectLegacyLpArgs <- function(dotnames, where = "npreg") {
  if (is.null(dotnames) || !length(dotnames))
    return(invisible(NULL))
  bad <- intersect(dotnames, c("glp.degree", "glp.bernstein", "glp.basis"))
  if (length(bad))
    stop(sprintf("%s: legacy arguments %s are no longer supported; use basis, degree and bernstein.basis",
                 where, paste(sprintf("'%s'", bad), collapse = ", ")))
  if ("remin" %in% dotnames)
    stop(sprintf("%s: argument 'remin' has been replaced by 'powell.remin' and 'nomad.remin'",
                 where))
  invisible(NULL)
}

npDimBasisCapacityError <- function() {
  stop("dim_basis: basis dimension exceeds supported capacity", call. = FALSE)
}

npCheckDimBasisNativeCapacity <- function(degree, segments, include, categories, kernel) {
  limit <- .Machine$integer.max

  if ((length(degree) && any(degree > limit)) ||
      (length(segments) && any(segments > limit)))
    npDimBasisCapacityError()

  if (length(degree)) {
    rows <- as.double(degree) + as.double(segments)
    if (any(!is.finite(rows)) || any(rows > limit))
      npDimBasisCapacityError()
  }

  if (!isTRUE(kernel) &&
      ((length(include) && any(include > limit)) ||
       (length(categories) && any(categories > limit))))
    npDimBasisCapacityError()

  if (!isTRUE(kernel) && length(include)) {
    categorical <- as.double(include) * as.double(categories)
    if (any(!is.finite(categorical)) || any(categorical > limit))
      npDimBasisCapacityError()
  }

  invisible(NULL)
}

dim_basis <- function(basis = c("glp", "additive", "tensor"),
                      kernel = TRUE,
                      degree = NULL,
                      segments = NULL,
                      include = NULL,
                      categories = NULL) {
  basis <- match.arg(basis)

  if (is.null(degree))
    degree <- integer(0)
  if (is.null(segments))
    segments <- rep.int(1L, length(degree))

  if (length(degree) != length(segments))
    stop("degree and segments must have the same length")
  if (!is.numeric(degree) ||
      anyNA(degree) ||
      any(!is.finite(degree)) ||
      any(degree < 0L) ||
      any(degree != floor(degree)))
    stop("degree must contain finite non-negative integers")
  if (!is.numeric(segments) ||
      anyNA(segments) ||
      any(!is.finite(segments)) ||
      any(segments <= 0L) ||
      any(segments != floor(segments)))
    stop("segments must contain finite positive integers")

  degree <- as.integer(degree)
  segments <- as.integer(segments)

  if (is.null(include))
    include <- integer(0)
  if (is.null(categories))
    categories <- integer(0)

  if (length(include) != length(categories))
    stop("include and categories must have the same length")
  if (!is.numeric(include) ||
      anyNA(include) ||
      any(!is.finite(include)) ||
      any(include < 0L) ||
      any(include != floor(include)))
    stop("include must contain finite non-negative integers")
  if (!is.numeric(categories) ||
      anyNA(categories) ||
      any(!is.finite(categories)) ||
      any(categories < 0L) ||
      any(categories != floor(categories)))
    stop("categories must contain finite non-negative integers")

  npCheckDimBasisNativeCapacity(degree, segments, include, categories, kernel)

  include <- as.integer(include)
  categories <- as.integer(categories)

  basis.code <- switch(basis, additive = 0L, glp = 1L, tensor = 2L)

  result <- .Call("C_np_dim_basis",
                  as.integer(basis.code),
                  as.integer(isTRUE(kernel)),
                  degree,
                  segments,
                  include,
                  categories,
                  PACKAGE = "npRmpi")

  if (!is.finite(result) || result > .Machine$integer.max)
    npDimBasisCapacityError()

  result
}

dimBS <- function(basis = "additive",
                  kernel = TRUE,
                  degree = NULL,
                  segments = NULL,
                  include = NULL,
                  categories = NULL) {
  dim_basis(basis = basis,
            kernel = kernel,
            degree = degree,
            segments = segments,
            include = include,
            categories = categories)
}

## Function to test for monotone increasing vector

is.monotone.increasing <- function(x) {
  ## Sorted and last value > first value
  !is.unsorted(x) && x[length(x)] > x[1]
}
  
## what is a badord? ... an ordered factor of numeric values to treat
## them properly one must preserve the numeric value, ie. scale not
## just their sorted order Actually, the ord/badord paradigm must go,
## in place of levels caching

.np_validate_seed_scalar <- function(seed) {
  if (is.null(seed) || length(seed) != 1L || !is.numeric(seed) || is.na(seed) || !is.finite(seed))
    stop("'seed' must be a single finite numeric value", call. = FALSE)

  normalized <- abs(as.double(seed)[1L])

  if (normalized > .Machine$integer.max || normalized != floor(normalized))
    stop("'seed' must be representable as a non-negative integer after abs()", call. = FALSE)

  as.integer(normalized)
}

.np_backend_seed_local <- function(seed) {
  .Call("C_np_set_seed", seed, PACKAGE = "npRmpi")
  invisible()
}

npseed <- function(seed){
  seed <- .np_validate_seed_scalar(seed)
  .npRmpi_set_validated_backend_seed(seed)
  invisible()
}

numNotIn <- function(x){
  x <- unique(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x) || !(0 %in% x))
    return(0)

  n.unique <- length(x)
  if (n.unique >= .Machine$integer.max)
    stop("too many category codes to construct a deterministic padding value", call. = FALSE)

  candidate.max <- as.integer(n.unique + 1)
  candidates <- c(seq_len(candidate.max), -seq_len(candidate.max))
  # The candidate set is larger than the finite unique set, so one value is absent.
  candidates[match(FALSE, candidates %in% x)]
}

dlev <- function(x){
  if(is.ordered(x))
    x.dlev <- suppressWarnings(as.numeric(levels(x)))
  if (!is.ordered(x) || any(is.na(x.dlev))) {
    x.dlev <- as.numeric(seq_len(nlevels(x)))
  } else if (length(x.dlev)) {
    offset <- x.dlev - x.dlev[1L]
    if (any(!is.finite(x.dlev)) || any(!is.finite(offset)) ||
        any(diff(x.dlev) <= 0))
      stop(paste0("numeric ordered-factor levels must be finite and increasing; ",
                  "use explicit nonnumeric labels if ordinal rank distances are intended"),
           call. = FALSE)
  }
  x.dlev
}

# Representation is metric; admission belongs to the actual smoothing role.
# Density/CDF 'liracine' is normalized LR, unlike raw regression/kernel weights.
.np_ordered_levels_contract <- function(levels, kernel = "lattice") {
  if (!length(levels)) return(invisible(TRUE))
  offset <- levels - levels[1L]
  if (any(!is.finite(levels)) || any(!is.finite(offset)) || any(diff(levels) <= 0))
    stop("numeric ordered-factor levels must be finite and increasing", call. = FALSE)
  if (!kernel %in% c("liracine", "racineliyan")) {
    lattice <- round(offset)
    tolerance <- 8 * .Machine$double.eps * pmax(1, abs(offset))
    if (any(diff(lattice) <= 0) || any(abs(offset-lattice) > tolerance) ||
        tail(lattice, 1L) >= .Machine$integer.max)
      stop(paste0("ordered ", kernel, " role requires integer distances within the native index range; ",
                  "a unit lattice cannot be established reliably from these numeric levels. ",
                  "Decimal labels at large magnitudes can lose precision; ",
                  "use Racine-Li-Yan (okertype='racineliyan') for retained-support smoothing"),
           call. = FALSE)
  }
  invisible(TRUE)
}

# Refuse ambiguity; never use magnitude-dependent tolerance to admit a lattice
# or round genuine fractional distances. Match the native cumulative guard.
.np_ordered_lr_cumulative_contract <- function(levels) {
  if (length(levels) < 2L) return(invisible(TRUE))
  offset <- levels - levels[1L]
  residual <- abs(offset - round(offset))
  tolerance <- 8 * .Machine$double.eps * pmax(1, abs(offset))
  uncertainty <- .Machine$double.eps * abs(levels) +
    .Machine$double.eps * abs(levels[1L]) +
    .Machine$double.eps * abs(offset)
  if (any(residual > tolerance) &&
      all(residual <= pmax(tolerance, uncertainty)))
    stop("raw Li-Racine cumulative support is numerically ambiguous between a unit lattice and retained fractional levels; use Racine-Li-Yan (okertype='racineliyan') for an explicit retained-support cumulative operator",
         call. = FALSE)
  invisible(TRUE)
}

.np_ordered_bandwidth_contract <- function(bws) {
  raw <- inherits(bws, "kbandwidth")
  info <- if (raw) list(x = bws[["xdati", exact = TRUE]],
                       y = bws[["ydati", exact = TRUE]]) else bws[["dati", exact = TRUE]]
  for (role in names(info)) {
    d <- info[[role]]
    if (is.null(d)) next
    columns <- which(d[["iord", exact = TRUE]])
    if (!length(columns)) next
    kernel <- if (raw && role == "x") bws[["okertype", exact = TRUE]] else
      bws[["klist", exact = TRUE]][[role]][["okertype", exact = TRUE]]
    if (is.null(kernel)) kernel <- "lattice"
    normalized <- (inherits(bws, c("bandwidth", "dbandwidth")) && role == "x") ||
      (inherits(bws, c("conbandwidth", "condbandwidth")) && role == "y")
    if (normalized && identical(kernel, "liracine")) kernel <- "nliracine"
    for (i in columns) .np_ordered_levels_contract(d[["all.dlev", exact = TRUE]][[i]], kernel)
    d[[".np.ordered.kernel"]] <- kernel
    info[[role]] <- d
    alias <- if (role == "index") "idati" else paste0(role, "dati")
    if (!is.null(bws[[alias, exact = TRUE]])) bws[[alias]] <- d
  }
  if (!raw) bws[["dati"]] <- info
  bws
}

isNum <- function(x){
  return(!any(is.na(suppressWarnings(as.numeric(x)))))
}

untangle <- function(frame){
  if (is.null(frame))
    return(NULL)
  
  iord <- unlist(lapply(frame, is.ordered))
  iuno <- unlist(lapply(frame, is.factor)) & !iord
  icon <- unlist(lapply(frame, is.numeric))

  if(!all(iord | iuno | icon)) 
    stop("non-allowed data type in data frame")

  inumord <-
    suppressWarnings(unlist(lapply(frame,
    function (z) {
      is.ordered(z) && is.numeric(tryCatch(as.numeric(levels(z)), warning = function (y) {
        FALSE }))
    })))

  all.lev <- lapply(frame, function(y){
    t.ret <- NULL
    if (is.factor(y))
      t.ret <- levels(y)
    t.ret
  })

  all.ulev <- lapply(frame, function (y) {
    t.ret <- NULL
    if (is.factor(y))
      t.ret <- sort(unique(y))
    t.ret
  })

  all.dlev <- lapply(frame, function (y) {
    t.ret <- NULL
    if (is.factor(y))
      t.ret <- dlev(y)
    t.ret
  })

  all.nlev <- lapply(frame, function(y) {
    t.ret <- NULL
    if (is.factor(y))
      t.ret <- nlevels(y)
    t.ret
  })

  all.min <- lapply(frame, function(y) {
    t.ret <- NULL
    if (is.numeric(y))
      t.ret <- min(y, na.rm = TRUE)
    t.ret
  })

  all.max <- lapply(frame, function(y) {
    t.ret <- NULL
    if (is.numeric(y))
      t.ret <- max(y, na.rm = TRUE)
    t.ret
  })

  all.min.next <- lapply(frame, function(y) {
    t.ret <- NULL
    if (is.numeric(y)) {
      finite <- y[is.finite(y)]
      if (length(finite)) {
        lower <- min(finite)
        above <- finite[finite > lower]
        t.ret <- if (length(above)) min(above) else NA_real_
      } else {
        t.ret <- NA_real_
      }
    }
    t.ret
  })

  all.max.prev <- lapply(frame, function(y) {
    t.ret <- NULL
    if (is.numeric(y)) {
      finite <- y[is.finite(y)]
      if (length(finite)) {
        upper <- max(finite)
        below <- finite[finite < upper]
        t.ret <- if (length(below)) max(below) else NA_real_
      } else {
        t.ret <- NA_real_
      }
    }
    t.ret
  })

  list(iord = iord,
       iuno = iuno,
       icon = icon,
       inumord = inumord,
       all.lev = all.lev,
       all.ulev = all.ulev,
       all.dlev = all.dlev,
       all.nlev = all.nlev,
       all.min = all.min,
       all.max = all.max,
       all.min.next = all.min.next,
       all.max.prev = all.max.prev)
}

npKernelBoundsResolve <- function(dati,
                                  varnames,
                                  kerbound = c("none", "range", "fixed"),
                                  kerlb = NULL,
                                  kerub = NULL,
                                  argprefix = "cker",
                                  range.policy = c("exact", "beta_half_spacing")) {
  kerbound <- match.arg(kerbound)
  range.policy <- match.arg(range.policy)
  icon.idx <- which(dati$icon)
  ncon <- length(icon.idx)
  if (is.null(varnames) || length(varnames) != length(dati$icon))
    varnames <- paste0("V", seq_along(dati$icon))

  full.lb <- rep(-Inf, length(dati$icon))
  full.ub <- rep(Inf, length(dati$icon))

  if (ncon == 0L) {
    return(list(bound = "none", lb = full.lb, ub = full.ub))
  }

  mins <- unlist(dati$all.min[icon.idx], use.names = FALSE)
  maxs <- unlist(dati$all.max[icon.idx], use.names = FALSE)
  cnames <- varnames[icon.idx]

  recycleBounds <- function(x, nm) {
    if (is.null(x))
      stop(sprintf("'%s' requires '%s' and '%s'.",
                   paste0(argprefix, "bound"),
                   paste0(argprefix, "lb"),
                   paste0(argprefix, "ub")))
    x <- as.numeric(x)
    if (length(x) == length(dati$icon))
      x <- x[icon.idx]
    if (!(length(x) %in% c(1L, ncon)))
      stop(sprintf(
        paste0(
          "length(%s) must be 1, the number of continuous variables (%d), ",
          "or the total number of variables (%d)."
        ),
        nm, ncon, length(dati$icon)
      ))
    if (length(x) == 1L)
      rep(x, ncon)
    else
      x
  }

  if (kerbound == "none") {
    lb <- rep(-Inf, ncon)
    ub <- rep(Inf, ncon)
  } else if (kerbound == "range") {
    lb <- mins
    ub <- maxs
    if (identical(range.policy, "beta_half_spacing") &&
        !is.null(dati$all.min.next) && !is.null(dati$all.max.prev)) {
      nexts <- unlist(dati$all.min.next[icon.idx], use.names = FALSE)
      prevs <- unlist(dati$all.max.prev[icon.idx], use.names = FALSE)
      if (length(nexts) != ncon || length(prevs) != ncon) {
        stop(sprintf(
          paste0(
            "Internal beta range metadata inconsistency: expected %d entries ",
            "in 'all.min.next' and 'all.max.prev'; found %d and %d"
          ),
          ncon, length(nexts), length(prevs)
        ), call. = FALSE)
      }
      distinct.ok <- is.finite(nexts) & is.finite(prevs) &
        nexts > mins & prevs < maxs
      if (any(!distinct.ok)) {
        bad.vars <- paste(cnames[!distinct.ok], collapse = ", ")
        stop(sprintf(
          paste0(
            "Beta '%s = \"range\"' half-spacing bounds require at least ",
            "two distinct finite training values for each continuous variable. ",
            "Violations: %s"
          ),
          paste0(argprefix, "bound"), bad.vars
        ), call. = FALSE)
      }
      lb <- mins - (nexts - mins) / 2
      ub <- maxs + (maxs - prevs) / 2
      representable <- is.finite(lb) & is.finite(ub) &
        lb < mins & ub > maxs
      if (any(!representable)) {
        bad.vars <- paste(cnames[!representable], collapse = ", ")
        stop(sprintf(
          paste0(
            "Beta '%s = \"range\"' half-spacing bounds are not finite ",
            "and strictly outside the training extrema. Violations: %s"
          ),
          paste0(argprefix, "bound"), bad.vars
        ), call. = FALSE)
      }
    }
  } else {
    lb <- recycleBounds(kerlb, paste0(argprefix, "lb"))
    ub <- recycleBounds(kerub, paste0(argprefix, "ub"))
  }

  if (any(!is.finite(lb) & !is.infinite(lb)) || any(!is.finite(ub) & !is.infinite(ub))) {
    stop(sprintf("'%s' and '%s' must be finite values or +/-Inf.",
                 paste0(argprefix, "lb"),
                 paste0(argprefix, "ub")))
  }

  if (any(lb >= ub)) {
    stop(sprintf("Invalid bounds for '%s': require lower < upper for every continuous variable.",
                 paste0(argprefix, "bound")))
  }

  bad.cover <- (lb > mins) | (ub < maxs)
  if (any(bad.cover)) {
    bad.vars <- paste(cnames[bad.cover], collapse = ", ")
    stop(sprintf("Invalid bounds for '%s': require lower <= min(training) and upper >= max(training) for each continuous variable. Violations: %s",
                 paste0(argprefix, "bound"), bad.vars))
  }

  if (kerbound == "fixed" && all(is.infinite(lb) & (lb < 0)) && all(is.infinite(ub) & (ub > 0))) {
    kerbound <- "none"
  }

  full.lb[icon.idx] <- lb
  full.ub[icon.idx] <- ub

  list(bound = kerbound, lb = full.lb, ub = full.ub)
}

npKernelBoundsCheckEval <- function(evaldat,
                                    icon,
                                    kerlb,
                                    kerub,
                                    argprefix = "cker") {
  if (is.null(evaldat) || is.null(icon) || !any(icon))
    return(invisible(TRUE))

  if (is.null(kerlb) || is.null(kerub))
    return(invisible(TRUE))

  icon.idx <- which(icon)
  ncon <- length(icon.idx)
  if (ncon == 0L)
    return(invisible(TRUE))

  lb <- as.numeric(kerlb[icon.idx])
  ub <- as.numeric(kerub[icon.idx])

  if (all(is.infinite(lb) & lb < 0) && all(is.infinite(ub) & ub > 0))
    return(invisible(TRUE))

  enames <- names(evaldat)
  if (is.null(enames) || length(enames) != length(icon))
    enames <- paste0("V", seq_along(icon))
  cnames <- enames[icon.idx]

  econ <- as.matrix(evaldat[, icon.idx, drop = FALSE])
  if (!is.double(econ))
    storage.mode(econ) <- "double"

  bad.low <- vapply(seq_len(ncon), function(i) {
    is.finite(lb[i]) && any(econ[, i] < lb[i], na.rm = TRUE)
  }, logical(1L))
  bad.high <- vapply(seq_len(ncon), function(i) {
    is.finite(ub[i]) && any(econ[, i] > ub[i], na.rm = TRUE)
  }, logical(1L))

  if (any(bad.low) || any(bad.high)) {
    low.msg <- if (any(bad.low)) {
      paste(sprintf("%s < %s", cnames[bad.low], format(lb[bad.low], digits = 12)), collapse = ", ")
    } else {
      NULL
    }
    high.msg <- if (any(bad.high)) {
      paste(sprintf("%s > %s", cnames[bad.high], format(ub[bad.high], digits = 12)), collapse = ", ")
    } else {
      NULL
    }
    msg <- paste(c(low.msg, high.msg), collapse = "; ")
    stop(sprintf("Evaluation data violate '%s' bounds: %s",
                 paste0(argprefix, "bound"), msg))
  }

  invisible(TRUE)
}

npBetaRangeCertificationEligible <- function(bws,
                                             method,
                                             bwsolver,
                                             bandwidth.compute = TRUE,
                                             eval.only = FALSE) {
  isTRUE(bandwidth.compute) && !isTRUE(eval.only) &&
    identical(as.character(bwsolver)[1L], "powell") &&
    identical(bws[["ckertype", exact = TRUE]], "beta") &&
    identical(bws[["ckerbound", exact = TRUE]], "range") &&
    identical(bws[["type", exact = TRUE]], "fixed") &&
    identical(as.integer(bws[["ckerorder", exact = TRUE]])[1L], 2L) &&
    identical(as.integer(bws[["ncon", exact = TRUE]])[1L], 1L) &&
    identical(as.integer(bws[["ndim", exact = TRUE]])[1L], 1L) &&
    identical(as.character(bws[["method", exact = TRUE]])[1L], method)
}

npBetaRangeCertificationBandwidths <- function(bws, where) {
  icon <- which(bws[["icon", exact = TRUE]])
  if (length(icon) != 1L)
    stop(where, " requires exactly one continuous beta coordinate",
         call. = FALSE)

  lower <- as.double(bws[["ckerlb", exact = TRUE]][icon])
  upper <- as.double(bws[["ckerub", exact = TRUE]][icon])
  width <- upper - lower
  if (length(width) != 1L || !is.finite(width) || width <= 0)
    stop(where, " requires a finite positive resolved beta support width",
         call. = FALSE)

  metric.to.raw <- 1
  if (isTRUE(bws[["scaling", exact = TRUE]])) {
    sdev <- as.double(bws[["sdev", exact = TRUE]])
    nconfac <- as.double(bws[["nconfac", exact = TRUE]])
    metric.to.raw <- sdev[[1L]] * nconfac[[1L]]
    if (!is.finite(metric.to.raw) || metric.to.raw <= 0)
      stop(where, " cannot convert metric and scale-factor bandwidths",
           call. = FALSE)
  }

  bridge.metric <- width
  tail.metric <- width * 2^26
  bridge.raw <- bridge.metric / metric.to.raw
  tail.raw <- tail.metric / metric.to.raw
  if (!is.finite(bridge.raw) || bridge.raw <= 0 ||
      !is.finite(tail.raw) || tail.raw <= 0) {
    stop(where, " asymptotic certification bandwidth is not representable",
         call. = FALSE)
  }

  bridge <- as.double(bws[["bw", exact = TRUE]])
  tail <- bridge
  bridge[icon] <- bridge.raw
  tail[icon] <- tail.raw
  list(
    bridge = bridge,
    tail = tail,
    bridge.metric = bridge.metric,
    tail.metric = tail.metric
  )
}

npBetaRangeObjectiveBetter <- function(candidate,
                                       incumbent,
                                       direction = c("min", "max")) {
  direction <- match.arg(direction)
  candidate <- as.double(candidate)[1L]
  incumbent <- as.double(incumbent)[1L]
  if (!is.finite(candidate))
    return(FALSE)
  if (!is.finite(incumbent))
    return(TRUE)
  tolerance <- sqrt(.Machine$double.eps) *
    (1 + abs(candidate) + abs(incumbent))
  if (identical(direction, "min"))
    candidate < incumbent - tolerance
  else
    candidate > incumbent + tolerance
}

npBetaRangeCertifySearch <- function(ordinary,
                                     evaluate,
                                     refine,
                                     direction = c("min", "max"),
                                     elapsed.start,
                                     where) {
  direction <- match.arg(direction)
  candidate.bw <- npBetaRangeCertificationBandwidths(ordinary, where = where)
  tail <- evaluate(candidate.bw$tail)
  triggered <- npBetaRangeObjectiveBetter(
    tail[["fval", exact = TRUE]], ordinary[["fval", exact = TRUE]],
    direction = direction
  )
  refinement <- NULL
  if (triggered)
    refinement <- refine(candidate.bw$bridge)

  selected <- ordinary
  selected.source <- "ordinary"
  if (npBetaRangeObjectiveBetter(
        tail[["fval", exact = TRUE]], selected[["fval", exact = TRUE]],
        direction = direction)) {
    selected <- tail
    selected.source <- "asymptotic"
  }
  if (!is.null(refinement) && npBetaRangeObjectiveBetter(
        refinement[["fval", exact = TRUE]],
        selected[["fval", exact = TRUE]], direction = direction)) {
    selected <- refinement
    selected.source <- "refinement"
  }

  payloads <- Filter(Negate(is.null), list(ordinary, tail, refinement))
  count <- function(name, entries = payloads) {
    values <- vapply(entries, function(x) {
      value <- suppressWarnings(as.double(x[[name, exact = TRUE]])[1L])
      if (length(value) && is.finite(value)) value else 0
    }, numeric(1L))
    sum(values)
  }
  append.history <- function(name) {
    unlist(lapply(payloads, function(x) x[[name, exact = TRUE]]),
           use.names = FALSE)
  }

  selected[["num.feval"]] <- count("num.feval")
  selected[["num.feval.fast"]] <- count("num.feval.fast")
  selected[["num.feval.certified"]] <-
    count("num.feval", entries = payloads[-1L])
  selected[["fval.history"]] <- append.history("fval.history")
  selected[["eval.history"]] <- append.history("eval.history")
  selected[["invalid.history"]] <- append.history("invalid.history")
  selected[["total.time"]] <- proc.time()[3L] - elapsed.start
  selected[["beta.range.certification"]] <- list(
    version = 1L,
    concentration = .Machine$double.eps,
    tail.metric = candidate.bw$tail.metric,
    tail.objective = as.double(tail[["fval", exact = TRUE]])[1L],
    triggered = triggered,
    bridge.metric = if (triggered) candidate.bw$bridge.metric else NA_real_,
    refinement.objective = if (is.null(refinement)) NA_real_ else
      as.double(refinement[["fval", exact = TRUE]])[1L],
    selected = selected.source
  )
  selected
}

npBetaRangeCertifySelector <- function(ordinary,
                                       args,
                                       selector,
                                       method,
                                       direction = c("min", "max"),
                                       elapsed.start,
                                       where) {
  direction <- match.arg(direction)
  resolved.bwsolver <- if (is.null(args$bwsolver)) {
    "powell"
  } else {
    npValidateBwsolver(args$bwsolver)
  }
  resolved.compute <- if (is.null(args$bandwidth.compute)) {
    TRUE
  } else {
    isTRUE(args$bandwidth.compute)
  }
  resolved.eval.only <- !is.null(args$eval.only) && isTRUE(args$eval.only)

  if (!npBetaRangeCertificationEligible(
        ordinary, method = method, bwsolver = resolved.bwsolver,
        bandwidth.compute = resolved.compute,
        eval.only = resolved.eval.only)) {
    return(ordinary)
  }

  run <- function(candidate.bw, eval.only) {
    candidate.args <- args
    candidate <- ordinary
    candidate$bw <- candidate.bw
    candidate.args$bws <- candidate
    candidate.args$bandwidth.compute <- TRUE
    candidate.args$eval.only <- eval.only
    candidate.args$nmulti <- 1L
    candidate.args$bwsolver <- "powell"
    candidate.args$.beta.range.certify <- FALSE
    do.call(selector, candidate.args)
  }
  npBetaRangeCertifySearch(
    ordinary = ordinary,
    evaluate = function(candidate.bw) run(candidate.bw, TRUE),
    refine = function(candidate.bw) run(candidate.bw, FALSE),
    direction = direction, elapsed.start = elapsed.start, where = where
  )
}

npValidateBetaKernelSpecification <- function(ckertype,
                                              ckerorder,
                                              bwtype,
                                              ckerbound,
                                              ckerlb,
                                              ckerub,
                                              dati,
                                              bw,
                                              bandwidth.compute = FALSE,
                                              where = "beta kernel",
                                              regtype = NULL,
                                              allow.categorical = FALSE,
                                              allow.general.lp = FALSE,
                                              arg.prefix = c("cker", "cxker", "cyker")) {
  if (!identical(ckertype, "beta"))
    return(invisible(FALSE))

  arg.prefix <- match.arg(arg.prefix)
  conditional.side <- !identical(arg.prefix, "cker")
  subject <- if (conditional.side) where else "beta kernels"
  verb <- if (conditional.side) "requires" else "require"

  if (!(as.integer(ckerorder) %in% c(2L, 4L, 6L, 8L)))
    stop(subject, " ", verb, " ", arg.prefix,
         "order in 2, 4, 6, or 8", call. = FALSE)
  if (!(bwtype %in% c("fixed", "generalized_nn", "adaptive_nn")))
    stop(subject, " ", verb,
         " a recognized fixed or nearest-neighbor bandwidth mode",
         call. = FALSE)
  if (!(ckerbound %in% c("fixed", "range"))) {
    if (!conditional.side)
      stop("beta kernels require ckerbound = \"fixed\" or \"range\" with finite lower and upper bounds",
           call. = FALSE)
    stop(subject, " requires ", arg.prefix,
         "bound = \"fixed\" or \"range\" with finite ", arg.prefix,
         "lb and ", arg.prefix, "ub", call. = FALSE)
  }

  icon <- dati$icon
  if (is.null(icon) || !any(icon))
    stop(subject, " ", verb, " at least one continuous variable",
         call. = FALSE)
  if (!isTRUE(allow.categorical) && (any(dati$iuno) || any(dati$iord)))
    stop(subject, if (conditional.side) " currently supports" else
           " currently support", " continuous variables only", call. = FALSE)
  if (any(!is.finite(ckerlb[icon])) || any(!is.finite(ckerub[icon]))) {
    if (!conditional.side)
      stop("beta kernels require finite lower and upper bounds for every continuous variable",
           call. = FALSE)
    stop(subject, " requires finite ", arg.prefix, "lb and ",
         arg.prefix, "ub for every continuous variable", call. = FALSE)
  }
  bw.continuous <- bw[icon]
  automatic.zero.start <- isTRUE(bandwidth.compute) &&
    length(bw.continuous) > 0L && all(bw.continuous == 0)
  if (!automatic.zero.start &&
      (any(!is.finite(bw.continuous)) ||
       (identical(bwtype, "fixed") && any(bw.continuous <= 0)) ||
       (!identical(bwtype, "fixed") && any(bw.continuous < 1)))) {
    if (identical(bwtype, "fixed"))
      stop(if (conditional.side) paste(where, "bandwidths") else
             "beta kernel bandwidths",
           " must be finite and strictly positive", call. = FALSE)
    stop(if (conditional.side) paste(where, "nearest-neighbor bandwidths") else
           "beta nearest-neighbor bandwidths",
         " must be finite and at least 1",
         call. = FALSE)
  }
  if (!is.null(regtype) && !identical(regtype, "lc") &&
      !isTRUE(allow.general.lp))
    stop(where, " currently supports only regtype = \"lc\"", call. = FALSE)
  invisible(TRUE)
}

npWarnIgnoredUniformKernelOrder <- function(call.names,
                                            kernel.type,
                                            order.arg = "ckerorder") {
  if (!(order.arg %in% call.names))
    return(invisible(FALSE))

  kernel.type <- match.arg(
    kernel.type,
    c("gaussian", "epanechnikov", "uniform", "beta")
  )
  if (!identical(kernel.type, "uniform"))
    return(invisible(FALSE))

  warning.text <- if (identical(order.arg, "ckerorder"))
    "ignoring kernel order specified with uniform kernel type"
  else
    paste("ignoring", order.arg, "specified with uniform",
          sub("order$", "type", order.arg))
  .npRmpi_defer_named_warning(.np_warning(warning.text))
  invisible(TRUE)
}

npKernelBoundsMarshal <- function(kerlb, kerub) {
  lb <- as.double(kerlb)
  ub <- as.double(kerub)
  big <- .Machine$double.xmax
  lb[is.infinite(lb) & lb < 0] <- -big
  ub[is.infinite(ub) & ub > 0] <- big
  list(lb = lb, ub = ub)
}

validateBandwidth <- function(bws){
  bws <- .np_ordered_bandwidth_contract(bws)
  vari <- names(bws$bandwidth)
  bchecker <- function(j){
    v <- vari[j]
    dati <- bws$dati[[v]]
    bwv <- bws$bandwidth[[j]]
    stopifnot(length(bwv) == length(dati$iord))

    cd <- function(a,b){
      (a-b)/(a+b+.Machine$double.eps) > 5.0*.Machine$double.eps
    }
    
    nn.lower.bound <- if (!identical(v, "x")) 1L else npRegressionNnLowerBound(bws)

    vb <- sapply(seq_along(bwv), function(i){
      falg <- (bwv[i] < 0)

      if (dati$icon[i] && (falg || (!is.finite(bwv[i])))){
        stop(paste("Invalid bandwidth supplied for continuous",
                   "variable", bws$varnames[[v]][i], ":",bwv[i]))
      }

      if (dati$icon[i] &&
          !identical(bws$type, "fixed") &&
          (bwv[i] > 0) &&
          (bwv[i] < nn.lower.bound)) {
        stop(sprintf(
          "%s: nearest-neighbor bandwidth must be at least %d for continuous nonfixed regression",
          bws$varnames[[v]][i],
          nn.lower.bound
        ))
      }
      
      if (dati$iord[i] &&
          (falg || cd(bwv[i],oMaxL(dati$all.nlev[[i]],
                         kertype = bws$klist[[v]]$okertype)))){
        stop(paste("Invalid bandwidth supplied for ordered",
                   "variable", bws$varnames[[v]][i], ":",bwv[i]))
      }
      
      if (dati$iuno[i] &&
          (falg || cd(bwv[i],uMaxL(dati$all.nlev[[i]],
                         kertype = bws$klist[[v]]$ukertype)))){
        stop(paste("Invalid bandwidth supplied for unordered",
                   "variable", bws$varnames[[v]][i], ":",bwv[i]))
      }
      return(TRUE)
    })
    
    return(vb)
  }
  vbl <- lapply(seq_along(vari), bchecker)
  invisible(vbl)
}

validateBandwidthTF <- function(bws){
  vari <- names(bws$bandwidth)
  bchecker <- function(j){
    v <- vari[j]
    dati <- bws$dati[[v]]
    bwv <- bws$bandwidth[[j]]

    if(length(bwv) != length(dati$iord))
      return(FALSE)

    cd <- function(a,b){
      (a-b)/(a+b+.Machine$double.eps) > 5.0*.Machine$double.eps
    }
    
    nn.lower.bound <- if (!identical(v, "x")) 1L else npRegressionNnLowerBound(bws)

    vb <- sapply(seq_along(bwv), function(i){
      falg <- (bwv[i] < 0)

      if (dati$icon[i]) {
        if(bws$type == "fixed") {
          if(falg || (!is.finite(bwv[i]))){
            return(FALSE)
          }
        } else if((((bwv[i] > 0) && (bwv[i] < nn.lower.bound))) || (!is.finite(bwv[i]))) {
          return(FALSE)
        }
      }
      
      if (dati$iord[i] &&
          (falg || cd(bwv[i],oMaxL(dati$all.nlev[[i]],
                         kertype = bws$klist[[v]]$okertype)))){
        return(FALSE)
      }
      
      if (dati$iuno[i] &&
          (falg || cd(bwv[i],uMaxL(dati$all.nlev[[i]],
                         kertype = bws$klist[[v]]$ukertype)))){
        return(FALSE)
      }
      return(TRUE)
    })
    
    return(all(vb))
  }
  vbl <- all(unlist(lapply(seq_along(vari), bchecker)))
  return(vbl)
}

.np_refresh_xy_bandwidth_metadata <- function(bws) {
  if (is.null(bws$xbw) || is.null(bws$ybw) ||
      is.null(bws$xdati) || is.null(bws$ydati) ||
      is.null(bws$nconfac) || is.null(bws$ncatfac) ||
      is.null(bws$sdev) || is.null(bws$dati) || is.null(bws$klist)) {
    return(bws)
  }

  bandwidth <- list(x = bws$xbw, y = bws$ybw)
  sfactor <- bandwidth

  if ((bws$xnuno + bws$ynuno) > 0L) {
    if (isTRUE(bws$scaling)) {
      if (bws$xnuno > 0L)
        bandwidth$x[bws$xdati$iuno] <- bandwidth$x[bws$xdati$iuno] * bws$ncatfac
      if (bws$ynuno > 0L)
        bandwidth$y[bws$ydati$iuno] <- bandwidth$y[bws$ydati$iuno] * bws$ncatfac
    } else {
      if (bws$xnuno > 0L)
        sfactor$x[bws$xdati$iuno] <- sfactor$x[bws$xdati$iuno] / bws$ncatfac
      if (bws$ynuno > 0L)
        sfactor$y[bws$ydati$iuno] <- sfactor$y[bws$ydati$iuno] / bws$ncatfac
    }
  }

  if ((bws$xnord + bws$ynord) > 0L) {
    if (isTRUE(bws$scaling)) {
      if (bws$xnord > 0L)
        bandwidth$x[bws$xdati$iord] <- bandwidth$x[bws$xdati$iord] * bws$ncatfac
      if (bws$ynord > 0L)
        bandwidth$y[bws$ydati$iord] <- bandwidth$y[bws$ydati$iord] * bws$ncatfac
    } else {
      if (bws$xnord > 0L)
        sfactor$x[bws$xdati$iord] <- sfactor$x[bws$xdati$iord] / bws$ncatfac
      if (bws$ynord > 0L)
        sfactor$y[bws$ydati$iord] <- sfactor$y[bws$ydati$iord] / bws$ncatfac
    }
  }

  # Continuous NN coordinates remain counts, not fixed physical widths.
  if ((bws$xncon + bws$yncon) > 0L && bws$type == "fixed") {
    sdev <- as.numeric(bws$sdev)
    sx <- if (bws$xncon > 0L) sdev[seq_len(bws$xncon)] else numeric(0L)
    sy <- if (bws$yncon > 0L) sdev[bws$xncon + seq_len(bws$yncon)] else numeric(0L)

    if (isTRUE(bws$scaling)) {
      if (bws$xncon > 0L)
        bandwidth$x[bws$xdati$icon] <- bandwidth$x[bws$xdati$icon] * (sx * bws$nconfac)
      if (bws$yncon > 0L)
        bandwidth$y[bws$ydati$icon] <- bandwidth$y[bws$ydati$icon] * (sy * bws$nconfac)
    } else {
      if (bws$xncon > 0L)
        sfactor$x[bws$xdati$icon] <- sfactor$x[bws$xdati$icon] / (sx * bws$nconfac)
      if (bws$yncon > 0L)
        sfactor$y[bws$ydati$icon] <- sfactor$y[bws$ydati$icon] / (sy * bws$nconfac)
    }
  }

  sumNum <- lapply(c("x", "y"), function(v) {
    dati <- bws$dati[[v]]
    sfv <- sfactor[[v]]
    sapply(seq_along(sfv), function(i) {
      if (dati$icon[i])
        return(sfv[i])
      if (dati$iord[i])
        return(oMaxL(dati$all.nlev[[i]], kertype = bws$klist[[v]]$okertype))
      if (dati$iuno[i])
        return(uMaxL(dati$all.nlev[[i]], kertype = bws$klist[[v]]$ukertype))
      NA_real_
    })
  })
  names(sumNum) <- c("x", "y")

  bws$bandwidth <- bandwidth
  bws$sfactor <- sfactor
  bws$sumNum <- sumNum
  bws
}

npRegressionNnCapability <- function(bws, owner = c("regression", "lsq")) {
  owner <- match.arg(owner)
  field <- function(name, default = NULL) {
    value <- bws[[name, exact = TRUE]]
    if (is.null(value)) default else value
  }
  type <- as.character(field("type", ""))[1L]
  ncon.value <- field("ncon")
  icon <- field("icon")
  ncon <- if (!is.null(ncon.value)) {
    as.integer(ncon.value)[1L]
  } else if (!is.null(icon)) {
    sum(as.logical(icon))
  } else {
    0L
  }

  if (is.na(ncon) || ncon <= 0L || identical(type, "fixed")) {
    return(list(code = "not-continuous-nonfixed", lower = 1L))
  }

  if (!inherits(bws, "rbandwidth")) {
    if (identical(owner, "regression"))
      return(list(code = "not-regression", lower = 1L))
    return(list(code = "noncore-k2-only", lower = 2L))
  }

  if (!identical(owner, "regression"))
    return(list(code = "noncore-k2-only", lower = 2L))

  nuno <- as.integer(field("nuno", 0L))[1L]
  nord <- as.integer(field("nord", 0L))[1L]
  kernel <- as.character(field("ckertype", ""))[1L]
  order <- as.integer(field("ckerorder", NA_integer_))[1L]
  bound <- as.character(field("ckerbound", ""))[1L]
  engine <- as.character(field("regtype.engine", ""))[1L]
  degree <- as.integer(field("degree.engine", integer()))
  lower.bound <- field("ckerlb", numeric())
  upper.bound <- field("ckerub", numeric())
  ordinary.bounds <- length(lower.bound) == 1L &&
    length(upper.bound) == 1L &&
    is.infinite(lower.bound[[1L]]) && lower.bound[[1L]] < 0 &&
    is.infinite(upper.bound[[1L]]) && upper.bound[[1L]] > 0
  scalar.mean <- identical(engine, "lc") ||
    (identical(engine, "lp") && length(degree) == 1L && degree[[1L]] == 0L)

  if (identical(type, "generalized_nn") &&
      identical(ncon, 1L) && identical(nuno, 0L) && identical(nord, 0L) &&
      kernel %in% c("gaussian", "epanechnikov") && identical(order, 2L) &&
      identical(bound, "none") && ordinary.bounds && scalar.mean) {
    return(list(code = "gnn-univariate-positive-lc-k1", lower = 1L))
  }

  list(code = "k2-only", lower = 2L)
}

npRegressionNnLowerBound <- function(bws, owner = c("regression", "lsq")) {
  npRegressionNnCapability(bws, owner = match.arg(owner))$lower
}

npRegressionNnSearchLowerBound <- function(bws,
                                           owner = c("regression", "lsq"),
                                           degree.candidates = NULL) {
  owner <- match.arg(owner)
  fixed.lower <- npRegressionNnLowerBound(bws, owner = owner)
  if (is.null(degree.candidates) || !identical(owner, "regression"))
    return(fixed.lower)

  ncon <- if (is.null(bws$ncon)) 0L else as.integer(bws$ncon)[1L]
  if (is.na(ncon) || ncon != 1L || length(degree.candidates) != 1L)
    return(2L)

  candidates <- as.integer(degree.candidates[[1L]])
  if (!length(candidates) || anyNA(candidates))
    return(2L)
  lower <- vapply(candidates, function(degree) {
    candidate <- bws
    candidate$regtype.engine <- "lp"
    candidate$degree.engine <- degree
    npRegressionNnLowerBound(candidate, owner = owner)
  }, integer(1L))
  max(lower)
}

npRegressionK1GeometryValidate <- function(bws, txdat, exdat = NULL) {
  if (!inherits(bws, "rbandwidth") ||
      !identical(bws[["type", exact = TRUE]], "generalized_nn") ||
      !identical(npRegressionNnLowerBound(bws), 1L))
    return(invisible(TRUE))

  icon <- which(as.logical(bws[["icon", exact = TRUE]]))
  bandwidth <- bws[["bw", exact = TRUE]]
  if (length(icon) != 1L || length(bandwidth) < icon ||
      !is.finite(bandwidth[[icon]]) || bandwidth[[icon]] != 1)
    return(invisible(TRUE))

  train <- as.double(txdat[[icon]])
  train.is.eval <- is.null(exdat)
  evaluation <- if (train.is.eval) train else as.double(exdat[[icon]])
  .np_with_nn_radius_context(.Call(
    "C_np_regression_k1_geometry_validate",
    train,
    evaluation,
    train.is.eval,
    PACKAGE = "npRmpi"
  ), continuous.names = bws[["xnames", exact = TRUE]][icon])
  invisible(TRUE)
}

npExtendedNnEnabled <- function() {
  npLogicalOption("np.extendednn", FALSE)
}

npContinuousExtendedNnNomadUpper <- function(traindat,
                                          bwtype,
                                          ckertype,
                                          cont.idx,
                                          evaldat = NULL,
                                          safety.margin = 1.5,
                                          hard.upper = .Machine$integer.max / 4) {
  ncon <- length(cont.idx)
  nobs <- NROW(traindat)
  base.k <- as.integer(nobs) - 1L
  fallback <- rep.int(as.double(base.k), ncon)
  bwtype <- as.character(bwtype)[1L]

  if (!npExtendedNnEnabled() ||
      ncon < 1L ||
      !(bwtype %in% c("generalized_nn", "adaptive_nn")) ||
      base.k < 1L) {
    return(fallback)
  }

  rel.tol <- npLargehRelTol()

  kern <- as.character(ckertype)[1L]
  utol <- switch(kern,
    gaussian = sqrt(-2.0 * log(1.0 - rel.tol)),
    epanechnikov = sqrt(rel.tol),
    uniform = 1.0 - 32.0 * .Machine$double.eps,
    0.0
  )

  if (!is.finite(utol) || utol <= 0)
    return(fallback)

  traindat <- toFrame(traindat)
  evaldat <- if (is.null(evaldat)) traindat else toFrame(evaldat)
  upper <- fallback

  for (j in seq_along(cont.idx)) {
    train.vals <- as.double(traindat[[cont.idx[j]]])
    train.vals <- train.vals[is.finite(train.vals)]
    eval.vals <- as.double(evaldat[[cont.idx[j]]])
    eval.vals <- eval.vals[is.finite(eval.vals)]
    if (length(train.vals) < 2L || length(eval.vals) < 1L)
      next

    xmin <- min(train.vals)
    xmax <- max(train.vals)
    train.range <- xmax - xmin
    if (!is.finite(train.range) || train.range <= 0)
      next

    eval.saturated <- pmax(abs(eval.vals - xmin), abs(xmax - eval.vals))
    saturated <- if (identical(bwtype, "adaptive_nn")) {
      pmax(abs(train.vals - xmin), abs(xmax - train.vals))
    } else {
      eval.saturated
    }
    base.h.min <- min(saturated[is.finite(saturated) & saturated > 0])
    if (!is.finite(base.h.min) || base.h.min <= 0)
      next

    h.large <- max(eval.saturated[is.finite(eval.saturated)], train.range) / utol
    if (!is.finite(h.large) || h.large <= base.h.min)
      next

    k.upper <- ceiling(as.double(base.k) * h.large / base.h.min * safety.margin)
    if (is.finite(k.upper))
      upper[j] <- min(hard.upper, max(as.double(base.k), k.upper))
  }

  upper
}

npRegressionHasExtendedNn <- function(bws) {
  if (is.null(bws))
    return(FALSE)

  if (!is.null(bws$reg.bws) && npRegressionHasExtendedNn(bws$reg.bws))
    return(TRUE)

  if (!is.null(bws$tau.bws) && is.list(bws$tau.bws)) {
    if (any(vapply(bws$tau.bws, npRegressionHasExtendedNn, logical(1L))))
      return(TRUE)
  }

  if (!is.null(bws$bw) && is.list(bws$bw) && !is.data.frame(bws$bw)) {
    child.is.bw <- vapply(
      bws$bw,
      function(x) any(c("rbandwidth", "plbandwidth", "scbandwidth", "sibandwidth") %in% class(x)),
      logical(1L)
    )
    if (any(child.is.bw) &&
        any(vapply(bws$bw[child.is.bw], npRegressionHasExtendedNn, logical(1L))))
      return(TRUE)
    if (any(child.is.bw))
      return(FALSE)
  }

  if (is.null(bws$type) ||
      !(as.character(bws$type)[1L] %in% c("generalized_nn", "adaptive_nn")) ||
      is.null(bws$nobs)) {
    return(FALSE)
  }

  upper <- as.double(as.integer(bws$nobs) - 1L)
  if (!is.finite(upper) || upper < 1)
    return(FALSE)

  if (!is.null(bws$bw) && !is.null(bws$icon) && any(bws$icon)) {
    bw <- suppressWarnings(as.double(unlist(bws$bw, use.names = FALSE)))
    icon <- as.logical(bws$icon)
    if (length(bw) >= length(icon) && any(is.finite(bw[icon]) & bw[icon] > upper))
      return(TRUE)
  }

  if (!is.null(bws$bw) && is.null(bws$icon) &&
      !is.null(bws$ncon) && isTRUE(as.integer(bws$ncon)[1L] > 0L)) {
    bw <- suppressWarnings(as.double(unlist(bws$bw, use.names = FALSE)))
    ncon <- as.integer(bws$ncon)[1L]
    if (length(bw) >= ncon && any(is.finite(bw[seq_len(ncon)]) & bw[seq_len(ncon)] > upper))
      return(TRUE)
  }

  if (!is.null(bws$xbw) && !is.null(bws$ixcon) && any(bws$ixcon)) {
    xbw <- suppressWarnings(as.double(bws$xbw))
    ixcon <- as.logical(bws$ixcon)
    if (length(xbw) >= length(ixcon) && any(is.finite(xbw[ixcon]) & xbw[ixcon] > upper))
      return(TRUE)
  }

  if (!is.null(bws$ybw) && !is.null(bws$iycon) && any(bws$iycon)) {
    ybw <- suppressWarnings(as.double(bws$ybw))
    iycon <- as.logical(bws$iycon)
    if (length(ybw) >= length(iycon) && any(is.finite(ybw[iycon]) & ybw[iycon] > upper))
      return(TRUE)
  }

  FALSE
}

npValidateExtendedNnContinuousBandwidth <- function(bws,
                                                 where,
                                                 nobs = NULL) {
  if (is.null(bws$type) ||
      identical(as.character(bws$type)[1L], "fixed") ||
      is.null(bws$icon) ||
      !any(bws$icon)) {
    return(invisible(bws))
  }

  nobs <- if (is.null(nobs)) bws$nobs else nobs
  if (is.null(nobs))
    return(invisible(bws))

  upper <- as.integer(nobs) - 1L
  if (!is.finite(upper) || upper < 1L)
    return(invisible(bws))

  bw <- as.double(bws$bw)
  icon <- which(as.logical(bws$icon))
  offenders <- is.finite(bw[icon]) & bw[icon] > upper
  if (!any(offenders))
    return(invisible(bws))

  bwtype <- as.character(bws$type)[1L]
  if (!(bwtype %in% c("generalized_nn", "adaptive_nn"))) {
    stop(
      sprintf(
        "%s: extended nearest-neighbor bandwidths above n-1 are not enabled for bwtype='%s'",
        where,
        bwtype
      ),
      call. = FALSE
    )
  }

  if (!npExtendedNnEnabled()) {
    stop(
      sprintf(
        "%s: nearest-neighbor bandwidth exceeds n-1; set options(np.extendednn = TRUE) to allow extended generalized_nn/adaptive_nn bandwidths",
        where
      ),
      call. = FALSE
    )
  }

  invisible(bws)
}

npValidateConditionalExtendedNn <- function(bws,
                                         where,
                                         nobs = NULL) {
  if (is.null(bws$type) ||
      identical(as.character(bws$type)[1L], "fixed") ||
      is.null(bws$ixcon) ||
      is.null(bws$iycon)) {
    return(invisible(bws))
  }

  nobs <- if (is.null(nobs)) bws$nobs else nobs
  if (is.null(nobs))
    return(invisible(bws))

  upper <- as.integer(nobs) - 1L
  if (!is.finite(upper) || upper < 1L)
    return(invisible(bws))

  xbw <- as.double(bws$xbw)
  ybw <- as.double(bws$ybw)
  xicon <- which(as.logical(bws$ixcon))
  yicon <- which(as.logical(bws$iycon))
  offenders <- FALSE
  if (length(xicon))
    offenders <- offenders || any(is.finite(xbw[xicon]) & xbw[xicon] > upper)
  if (length(yicon))
    offenders <- offenders || any(is.finite(ybw[yicon]) & ybw[yicon] > upper)

  if (!isTRUE(offenders))
    return(invisible(bws))

  bwtype <- as.character(bws$type)[1L]
  if (!(bwtype %in% c("generalized_nn", "adaptive_nn"))) {
    stop(
      sprintf(
        "%s: extended nearest-neighbor bandwidths above n-1 are not enabled for bwtype='%s'",
        where,
        bwtype
      ),
      call. = FALSE
    )
  }

  if (!npExtendedNnEnabled()) {
    stop(
      sprintf(
        "%s: nearest-neighbor bandwidth exceeds n-1; set options(np.extendednn = TRUE) to allow extended generalized_nn/adaptive_nn bandwidths",
        where
      ),
      call. = FALSE
    )
  }

  invisible(bws)
}

npValidateRegressionExtendedNn <- function(bws,
                                        where,
                                        bandwidth.compute = FALSE,
                                        nobs = bws$nobs) {
  if (!inherits(bws, "rbandwidth") ||
      is.null(bws$type) ||
      identical(as.character(bws$type)[1L], "fixed") ||
      is.null(bws$icon) ||
      !any(bws$icon) ||
      is.null(nobs)) {
    return(invisible(bws))
  }

  upper <- as.integer(nobs) - 1L
  if (!is.finite(upper) || upper < 1L)
    return(invisible(bws))

  bw <- as.double(bws$bw)
  icon <- which(as.logical(bws$icon))
  offenders <- is.finite(bw[icon]) & bw[icon] > upper
  if (!any(offenders))
    return(invisible(bws))

  bwtype <- as.character(bws$type)[1L]
  if (!(bwtype %in% c("generalized_nn", "adaptive_nn"))) {
    stop(
      sprintf(
        "%s: extended nearest-neighbor bandwidths above n-1 are not enabled for bwtype='%s'",
        where,
        bwtype
      ),
      call. = FALSE
    )
  }

  if (!npExtendedNnEnabled()) {
    stop(
      sprintf(
        "%s: nearest-neighbor bandwidth exceeds n-1; set options(np.extendednn = TRUE) to allow extended generalized_nn/adaptive_nn bandwidths",
        where
      ),
      call. = FALSE
    )
  }
  invisible(bws)
}

npValidateRegressionNnLowerBound <- function(bws,
                                             where,
                                             owner = c("regression", "lsq"),
                                             allow.zero.placeholder = FALSE) {
  lower <- npRegressionNnLowerBound(bws, owner = match.arg(owner))
  if (lower <= 1L)
    return(invisible(bws))

  bw <- as.double(bws$bw)
  icon <- which(as.logical(bws$icon))
  if (!length(icon))
    return(invisible(bws))

  offenders <- bw[icon] < lower
  if (allow.zero.placeholder)
    offenders <- offenders & (bw[icon] > 0)
  if (!any(offenders))
    return(invisible(bws))

  upper <- max(lower, as.integer(bws$nobs) - 1L)
  stop(
    sprintf(
      "%s: nearest-neighbor bandwidth must be in [%d, %d] for continuous nonfixed regression",
      where,
      lower,
      upper
    ),
    call. = FALSE
  )
}


.np_formula_quote_name_if_needed <- function(x) {
  reserved <- c("if", "else", "repeat", "while", "function", "for", "in",
                "next", "break", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA",
                "NA_integer_", "NA_real_", "NA_complex_", "NA_character_")
  vapply(x, function(term) {
    if (make.names(term) == term && !(term %in% reserved))
      return(term)

    paste0("`", gsub("`", "\\\\`", term), "`")
  }, character(1), USE.NAMES = FALSE)
}

explodeFormula <- function(formula, data=NULL){
  .np_formula_validate_syntax(formula, conditional.response = TRUE)
  formula.terms <- if (is.null(data)) terms(formula) else terms(formula, data = data)
  response <- if (length(formula) == 3L) all.vars(formula[[2L]]) else character(0)
  term.labels.raw <- attr(formula.terms, "term.labels")
  term.labels <- .np_formula_term_names(term.labels.raw)
  res <- list(response, term.labels)
  stopifnot(all(sapply(res,length) > 0))
  names(res) <- c("response","terms")
  attr(res, "formula.labels") <- list(
    response = if (length(formula) == 3L) .np_formula_quote_name_if_needed(response) else character(0),
    terms = term.labels.raw
  )
  res
}

.np_formula_quote_if_needed <- function(x) {
  vapply(x, function(term) {
    parsed <- try(parse(text = term), silent = TRUE)
    if (!inherits(parsed, "try-error"))
      return(term)

    paste0("`", gsub("`", "\\\\`", term), "`")
  }, character(1), USE.NAMES = FALSE)
}


explodePipe <- function(formula, env = parent.frame()){
  if (!inherits(formula, "formula")) {
    if (is.symbol(formula) && is.environment(env)) {
      not_found <- .np_missing_binding_sentinel
      sym_val <- get0(as.character(formula), envir = env, inherits = TRUE, ifnotfound = not_found)
      if (!identical(sym_val, not_found)) {
        formula <- sym_val
      } else {
        out <- .np_try_eval_in_frames(formula, eval_env = env, search_frames = FALSE)
        if (isTRUE(out$ok))
          formula <- out$value
        else
          formula <- out$error
      }
    } else {
      out <- .np_try_eval_in_frames(formula, eval_env = env, search_frames = FALSE)
      if (isTRUE(out$ok))
        formula <- out$value
      else
        formula <- out$error
    }
    if (inherits(formula, "error"))
      stop(conditionMessage(formula), call. = FALSE)
  }
  .np_formula_validate_syntax(formula)
  # Split actual formula operators, not punctuation inside quoted names or
  # transformations. Keep parseable labels for the existing formula owners.
  split.operator <- function(expr, operator) {
    if (is.call(expr) && length(expr) == 3L &&
        identical(expr[[1L]], as.name(operator)))
      return(c(split.operator(expr[[2L]], operator),
               split.operator(expr[[3L]], operator)))
    list(expr)
  }
  labels <- function(expr) vapply(split.operator(expr, "+"), function(term)
    paste(deparse(term, backtick = TRUE, width.cutoff = 500L), collapse = ""),
    character(1L))
  lhs <- if (length(formula) == 3L) list(labels(formula[[2L]])) else list()
  rhs <- lapply(split.operator(formula[[length(formula)]], "|"), labels)
  c(lhs, rhs)
}

"%~%" <- function(a,b) {
  identical(class(a), class(b)) && (length(a) == length(b)) &&
  all(vapply(a, coarseclass, character(1)) == vapply(b, coarseclass, character(1)))
}

coarseclass <- function(a) {
  if (inherits(a, "integer")) return("numeric")
  return(class(a)[1])
}

# Return omissions in the current input, not historical indices left by an
# earlier na.omit/na.exclude call. Do not alter the caller's restoration map.
.np_formula_output_action <- function(object, frame, formula.eval,
                                       native.restored = FALSE) {
  if (formula.eval || isTRUE(object[["trainiseval", exact = TRUE]]))
    return(attr(frame, "na.action", exact = TRUE))
  # Quantile and class native owners already restore their external rows.
  if (native.restored)
    return(NULL)
  # External native rows belong to the native owner, never the training frame.
  # Its established policy omits incomplete rows; do not inherit na.exclude.
  omitted <- object[["eval.rows.omit", exact = TRUE]]
  if (!length(omitted) || (length(omitted) == 1L && is.na(omitted)))
    return(NULL)
  structure(as.integer(omitted), class = "omit")
}

.np_require_paired_rows <- function(a, b, a.name, b.name) {
  if (NROW(a) != NROW(b))
    stop(sprintf("'%s' and '%s' must have the same number of rows", a.name, b.name),
         call. = FALSE)
  invisible(NULL)
}

.np_current_rows_omit <- function(frame) {
  if (!is.null(attr(frame, "na.action", exact = TRUE)))
    attr(frame, "na.action") <- NULL
  attr(stats::na.omit(frame), "na.action")
}

toFrame <- function(frame) {
  if(!is.data.frame(frame)){
    t.names <- NULL

    if(!(is.vector(frame) || is.factor(frame) || is.matrix(frame)))
      stop(deparse(substitute(frame))," must be a data frame, matrix, vector, or factor")

    if(!is.matrix(frame))
      t.names <- paste(deparse(substitute(frame)),
                       collapse = "")
    
    frame <- data.frame(frame, check.names=FALSE)
    
    if(!is.null(t.names))
      names(frame) <- t.names
  }
  return(frame)
}


.np_factor_with_levels <- function(x, levels, ordered = is.ordered(x)) {
  if (!anyNA(levels))
    return(factor(x, levels = levels, ordered = ordered))
  # A missing label may name a valid category. A missing factor code remains
  # a missing observation: converting through character would conflate them.
  lev <- base::levels(factor(character(), levels = levels, exclude = NULL))
  codes <- if (is.factor(x))
    match(base::levels(x), lev)[as.integer(x)] else match(as.character(x), lev)
  structure(codes, levels = lev, names = names(x),
            class = if (ordered) c("ordered", "factor") else "factor")
}

cast <- function(a, b, same.levels = TRUE){
  if(is.ordered(b)){
    if(same.levels)
      .np_factor_with_levels(a, levels = levels(b), ordered = TRUE)
    else
      ordered(a)
  }   
  else if(is.factor(b)){
    if(same.levels)
      .np_factor_with_levels(a, levels = levels(b), ordered = FALSE)
    else
      factor(a)
  }
  else if (coarseclass(b) == "numeric")
    as.double(a)
  else if (is.data.frame(b)) {
    if (dim(a)[2] == dim(b)[2]){
      r = data.frame(a)
      for (i in seq_along(b))
        r[,i] = cast(a[,i],b[,i], same.levels = same.levels)
      r
    } else { stop("a could not be cast as b") }
  }
}

subcol <- function(x, v, i){
  x[,i] = cast(v,x[,i])
  x
}

.np_native_categorical_support <- function(bws) {
  bws <- .np_ordered_bandwidth_contract(bws)
  info <- bws[["dati", exact = TRUE]]
  if (!is.list(info) || is.null(info[["x", exact = TRUE]]))
    stop("bandwidth object is missing declared training support")
  role <- function(name) {
    d <- info[[name, exact = TRUE]]
    if (is.null(d)) return(list())
    columns <- c(which(d[["iuno", exact = TRUE]]),
                 which(d[["iord", exact = TRUE]]))
    lapply(d[["all.dlev", exact = TRUE]][columns], as.double)
  }
  # Regression responses are not kernel coordinates, even when categorical.
  # Regression, LSQ and X-only conditional adapters share rbandwidth objects.
  if (inherits(bws, "rbandwidth")) return(c(role("x")))
  c(role("y"), role("x"))
}

mcvConstruct <- function(dati){
  nuno <- sum(dati$iuno)
  nord <- sum(dati$iord)

  num.row <- max(sapply(dati$all.lev,length))

  pad.num <- numNotIn(unlist(dati$all.dlev))

  mcv <- matrix(data = pad.num, nrow = num.row, ncol = (nuno+nord))
  attr(mcv, "num.row") <- num.row
  attr(mcv, "pad.num") <- pad.num

  cnt <- 0
  if (nuno > 0)
    for (i in which(dati$iuno)) 
      mcv[seq_along(dati$all.lev[[i]]), (cnt <- cnt+1)] <- dati$all.dlev[[i]]

  cnt <- 0
  if (nord > 0)
    for (i in which(dati$iord))
      mcv[seq_along(dati$all.lev[[i]]), (cnt <- cnt+1)+nuno] <- dati$all.dlev[[i]]

  mcv
}

## when admitting new categories, adjustLevels will attempt to catch possible mistakes:
## if an unordered variable contains more than one new category, warn
## if an ordered, but scaleless variable contains a new category, error
## if an ordered, scale-possessing variable contains a new category lacking scale, error

.np_regression_response_levels <- function(data, dati, allowNewCells = FALSE) {
  coding <- dati[["all.dlev", exact = TRUE]]
  if (!(isTRUE(dati[["iord", exact = TRUE]][1L]) ||
        isTRUE(dati[["iuno", exact = TRUE]][1L])) ||
      length(coding) != 1L || length(coding[[1L]]) == 0L)
    stop("factor response requires bandwidths fitted to a factor response")
  adjustLevels(data, dati, allowNewCells = allowNewCells)
}

adjustLevels <- function(data, dati, allowNewCells = FALSE){
  for (i in which(dati$iord | dati$iuno)){
    if (allowNewCells){
      newCats <- setdiff(levels(data[,i]),dati$all.lev[[i]])
      if (length(newCats) >= 1){
        if (dati$iuno[i]){
          if (length(newCats) > 1)
            .np_warning(paste("more than one 'new' category is redundant when estimating on unordered data.\n",
                          "training data categories: ", paste(dati$all.lev[[i]], collapse=" "),"\n",
                          "redundant estimation data categories: ", paste(newCats, collapse=" "), "\n", sep=""))
          data[,i] <- .np_factor_with_levels(data[,i], levels = c(dati$all.lev[[i]], newCats))
        } else {
          if (dati$inumord[i]){
            if (!isNum(newCats))
              stop(paste("estimation data contains a new qualitative category, but training data is\n",
                         "ordered, and numeric.\n",
                         "training data categories: ", paste(dati$all.lev[[i]], collapse=" "),"\n",
                         "conflicting estimation data categories: ", paste(newCats, collapse=" "), "\n", sep=""))
          } else {
            stop(paste("estimation beyond the support of training data of an ordered,\n",
                       "categorical, qualitative variable is not supported.\n"))
          }

          data[,i] <- .np_factor_with_levels(data[,i],
            levels = sort(as.numeric(c(dati$all.lev[[i]], newCats))), ordered = TRUE)
        }
      } else {
        data[,i] <- .np_factor_with_levels(data[,i], levels = dati$all.lev[[i]])
      }
    } else {
      if (!all(is.element(levels(data[,i]), dati$all.lev[[i]])))
        stop("data contains unknown factors (wrong dataset provided?)")
      data[,i] <- .np_factor_with_levels(data[,i], levels = dati$all.lev[[i]])
    }
  }

  # Validate newly admitted evaluation levels against this role, before MPI
  # dispatch/native arithmetic. Old objects without policy keep their lattice
  # admission until reconstructed by a bandwidth constructor.
  kernel <- dati[[".np.ordered.kernel", exact = TRUE]]
  if (is.null(kernel)) kernel <- "lattice"
  for (i in which(dati$iord)) .np_ordered_levels_contract(dlev(data[, i]), kernel)
  data
}

toMatrix <- function(data) {
  tq <- sapply(data, function(y) {
    if(is.factor(y))
      y <- dlev(y)[as.integer(y)]
    y})
  dim(tq) <- dim(data) ## cover the corner case of single element d.f.
  tq
}

## determine whether a bandwidth
## matches a data set
bwMatch <- function(data, dati){
  if (length(dati$icon) != ncol(data))
    stop("bandwidth vector is of improper length")

  test.dati <- untangle(data)

  if (any(xor(dati$icon,test.dati$icon)) ||
      any(xor(dati$iord,test.dati$iord)) ||
      any(xor(dati$iuno,test.dati$iuno)))
    stop(paste("supplied bandwidths do not match","data", "in type"))
}

uMaxL <- function(c, kertype = c("aitchisonaitken","liracine")){
  switch(kertype,
         aitchisonaitken = (c-1.0)/c,
         liracine = 1.0)
}

oMaxL <- function(c, kertype = c("wangvanryzin", "liracine", "nliracine", "racineliyan")){
  switch(kertype,
         wangvanryzin = 1.0,
         liracine = 1.0,
         nliracine = 1.0,
         "racineliyan" = 1.0)
}

## tested with: rbandwidth
## right now all bandwidth objects have some crusty
## vestiges of their evolution, ie. non-list metadata
## such as xnames or ynames. The new metadata system is
## for the most part list based and facilitates generic
## operations

updateBwNameMetadata <- function(nameList, bws){
  ## names of 'old' metadata in bw object
  onames <- names(nameList)
  if (length(onames) == 0L)
    return(bws)

  for (nm in onames) {
    bws[[nm]] <- nameList[[nm]]
    bws$varnames[[substr(nm, 1L, 1L)]] <- nameList[[nm]]
  }

  bws
}

## some string utility functions

pad <- function(s){
  idx <- nchar(s) > 0
  out <- rep.int(" ", length(s))
  out[idx] <- paste("", s[idx], "")
  names(out) <- names(s)
  out
}

rpad <- function(s){
  idx <- nchar(s) > 0
  out <- rep.int("", length(s))
  out[idx] <- paste(s[idx], "")
  names(out) <- names(s)
  out
}

blank <- function(len){
  sapply(len, function(nb){
    paste(rep(' ', times = nb), collapse='')
  })
}

## strings used in various report generating functions

genOmitStr <- function(x){
  t.str <- ''
  if(!is.null(x$rows.omit) && !identical(x$rows.omit, NA))
    t.str <- paste("\nNo. Complete Observations: ", x$nobs,
                   "\nNo. Incomplete (NA) Observations: ", x$nobs.omit,
                   "\nObservations omitted or excluded: ", paste(x$rows.omit, collapse=" "),
                   "\n")
  return(t.str)
}

## Estimation-related rgf's
genGofStr <- function(x){
  mse.str <- ""
  if (!is.na(x$MSE))
    mse.str <- paste("\nResidual standard error:", format(sqrt(x$MSE)))

  r2.str <- ""
  if (!is.na(x$R2))
    r2.str <- paste("\nR-squared:", format(x$R2))

  paste(mse.str, r2.str, sep = "")
}

.np_timing_optim_label <- function(x) {
  degree.search <- if (is.list(x$degree.search)) {
    x$degree.search
  } else if (is.list(x$bws) && is.list(x$bws$degree.search)) {
    x$bws$degree.search
  } else {
    NULL
  }

  if (is.list(degree.search)) {
    labels <- character(0)
    for (field in c("mode", "method", "engine")) {
      value <- degree.search[[field]]
      if (!is.null(value) && length(value))
        labels <- c(labels, as.character(value[1L]))
    }
    labels <- labels[!is.na(labels)]
    if ("exhaustive" %in% labels)
      return("Exhaustive Powell")
  }

  "optim"
}

genTimingStr <- function(x){
  if (is.null(x$total.time) || is.na(x$total.time))
    return("")

  x_bws <- if (is.list(x)) x[["bws", exact = TRUE]] else NULL
  nomad.time <- if (!is.null(x$nomad.time) && !is.na(x$nomad.time))
    as.double(x$nomad.time) else NA_real_
  powell.time <- if (!is.null(x$powell.time) && !is.na(x$powell.time))
    as.double(x$powell.time) else NA_real_
  fit.time <- if (!is.null(x$fit.time) && !is.na(x$fit.time))
    as.double(x$fit.time) else NA_real_
  if ((!is.finite(nomad.time) || !is.finite(powell.time)) &&
      is.list(x_bws)) {
    if (!is.finite(nomad.time) &&
        !is.null(x_bws$nomad.time) && !is.na(x_bws$nomad.time))
      nomad.time <- as.double(x_bws$nomad.time)
    if (!is.finite(powell.time) &&
        !is.null(x_bws$powell.time) && !is.na(x_bws$powell.time))
      powell.time <- as.double(x_bws$powell.time)
  }

  .npRmpiTimingProfileRecord <- function() {
    rec <- NULL

    if (is.list(x) && is.list(x$timing.profile) && !is.null(x$timing.profile$where)) {
      rec <- x$timing.profile
    } else if (is.list(x_bws) && is.list(x_bws$timing.profile) &&
               !is.null(x_bws$timing.profile$where)) {
      rec <- x_bws$timing.profile
    }

    if (!is.list(rec) || is.null(rec$where))
      return(NULL)

    rec
  }

  .npRmpiTimingSessionStr <- function() {
    if (isFALSE(getOption("npRmpi.profile.summary", TRUE)))
      return("")

    if (!isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)))
      return("")

    comm <- 1L
    size <- tryCatch(as.integer(mpi.comm.size(comm)), error = function(e) NA_integer_)
    rank <- tryCatch(as.integer(mpi.comm.rank(comm)), error = function(e) NA_integer_)
    if (is.na(size)) {
      comm <- 0L
      size <- tryCatch(as.integer(mpi.comm.size(comm)), error = function(e) NA_integer_)
      rank <- tryCatch(as.integer(mpi.comm.rank(comm)), error = function(e) NA_integer_)
    }
    if (is.na(size))
      return("")

    if (is.na(rank))
      rank <- NA_integer_

    nslaves <- max(as.integer(size) - 1L, 0L)
    autodispatch <- isTRUE(getOption("npRmpi.autodispatch", FALSE))

    rec <- .npRmpiTimingProfileRecord()
    ratio <- suppressWarnings(as.double(rec$comm_ratio)[1L])
    ratio.str <- if (is.finite(ratio)) {
      paste0(", overhead_ratio=", format(round(100 * ratio, 2), nsmall = 2), "%")
    } else {
      ""
    }

    paste0(
      "\nMPI Session: comm=", as.integer(comm),
      ", rank=", ifelse(is.na(rank), "NA", as.integer(rank)),
      ", size=", as.integer(size),
      ", nslaves=", as.integer(nslaves),
      ", autodispatch=", ifelse(autodispatch, "on", "off"),
      ratio.str
    )
  }

  .npRmpiTimingProfileStr <- function() {
    if (isFALSE(getOption("npRmpi.profile.summary", TRUE)))
      return("")

    rec <- .npRmpiTimingProfileRecord()

    if (!is.list(rec) || is.null(rec$where))
      return("")

    wall <- suppressWarnings(as.double(rec$wall_elapsed_sec)[1L])
    comm <- suppressWarnings(as.double(rec$comm_elapsed_sec)[1L])
    comp <- suppressWarnings(as.double(rec$compute_elapsed_sec)[1L])
    ratio <- suppressWarnings(as.double(rec$comm_ratio)[1L])
    calls <- suppressWarnings(as.integer(rec$comm_calls)[1L])
    method <- if (!is.null(rec$method)) as.character(rec$method)[1L] else NA_character_
    B <- suppressWarnings(as.integer(rec$B)[1L])
    where <- as.character(rec$where)[1L]
    kind <- if (!is.null(rec$profile_kind)) as.character(rec$profile_kind)[1L] else "bootstrap"

    fmt <- function(v, d = 4L) ifelse(is.finite(v), format(round(v, d), nsmall = d), "NA")
    ratio.pct <- if (is.finite(ratio)) paste0(format(round(100 * ratio, 2), nsmall = 2), "%") else "NA"

    if (identical(kind, "call")) {
      return(paste0(
        "\nMPI Call Profile: ", ifelse(is.na(where) || !nzchar(where), "call", where),
        "\n  wall=", fmt(wall),
        "s, comm=", fmt(comm),
        "s, compute=", fmt(comp),
        "s, comm_ratio=", ratio.pct,
        ", comm_calls=", ifelse(is.finite(calls), calls, "NA")
      ))
    }

    paste0(
      "\nMPI Bootstrap Profile: ", where,
      " [method=", ifelse(is.na(method), "NA", method),
      ", B=", ifelse(is.finite(B), B, "NA"), "]",
      "\n  wall=", fmt(wall),
      "s, comm=", fmt(comm),
      "s, compute=", fmt(comp),
      "s, comm_ratio=", ratio.pct,
      ", comm_calls=", ifelse(is.finite(calls), calls, "NA")
    )
  }

  if (is.finite(nomad.time) || is.finite(powell.time)) {
    detail <- character(0)
    if (is.finite(nomad.time))
      detail <- c(detail, paste("NOMAD ", format(nomad.time), "s", sep = ""))
    if (is.finite(powell.time)) {
      optim.method <- .np_summary_r_optim_method(x)
      refinement.label <- if (is.na(optim.method)) {
        "Powell"
      } else {
        paste0("R optim: ", optim.method)
      }
      detail <- c(detail, paste0(refinement.label, " ",
                                 format(powell.time), "s"))
    }
    if (is.finite(fit.time))
      detail <- c(detail, paste("fit ", format(fit.time), "s", sep = ""))

    return(paste("\nEstimation Time: ", format(x$total.time), " seconds (",
                 paste(detail, collapse = ", "), ")",
                 .npRmpiTimingSessionStr(), .npRmpiTimingProfileStr(), sep = ""))
  }

  optim.label <- .np_timing_optim_label(x)
  optim.time <- if (!is.null(x$optim.time) && !is.na(x$optim.time)) {
    as.double(x$optim.time)
  } else if (!identical(optim.label, "optim")) {
    as.double(x$total.time)
  } else {
    NA_real_
  }

  if (is.finite(optim.time) && !is.null(x$fit.time) && !is.na(x$fit.time))
    return(paste("\nEstimation Time: ", format(x$total.time), " seconds (",
                 optim.label, " ", format(optim.time), "s, fit ",
                 format(x$fit.time), "s)",
                 .npRmpiTimingSessionStr(), .npRmpiTimingProfileStr(), sep = ""))

  if (is.finite(optim.time) && !identical(optim.label, "optim"))
    return(paste("\nEstimation Time: ", format(x$total.time), " seconds (",
                 optim.label, " ", format(optim.time), "s)",
                 .npRmpiTimingSessionStr(), .npRmpiTimingProfileStr(), sep = ""))

  paste("\nEstimation Time: ",format(x$total.time)," seconds",
        .npRmpiTimingSessionStr(), .npRmpiTimingProfileStr(), sep = "")
}

.np_attach_nomad_restart_summary <- function(bws, search_result, tol = 1e-10) {
  restart.results <- search_result$restart.results
  direction <- if (!is.null(search_result$direction) && length(search_result$direction)) {
    as.character(search_result$direction[1L])
  } else {
    "min"
  }
  restart.fval <- if (!is.null(restart.results) && length(restart.results)) {
    vapply(
      restart.results,
      function(x) {
        if (is.null(x$objective) || !length(x$objective)) NA_real_ else as.numeric(x$objective[1L])
      },
      numeric(1L)
    )
  } else {
    numeric(0L)
  }

  best.objective <- if (!is.null(search_result$best$objective) && length(search_result$best$objective)) {
    as.numeric(search_result$best$objective[1L])
  } else {
    NA_real_
  }

  best.restart <- NA_integer_
  if (!is.null(search_result$best.restart) &&
      length(search_result$best.restart) &&
      is.finite(search_result$best.restart[1L])) {
    best.restart <- as.integer(search_result$best.restart[1L])
  } else if (length(restart.fval) && is.finite(best.objective)) {
    diffs <- abs(restart.fval - best.objective)
    diffs[!is.finite(diffs)] <- Inf
    if (any(is.finite(diffs))) {
      idx <- which.min(diffs)
      scale <- max(1, abs(best.objective))
      if (is.finite(diffs[idx]) && diffs[idx] <= tol * scale)
        best.restart <- as.integer(idx)
    }
  } else if (length(restart.fval) && any(is.finite(restart.fval))) {
    best.restart <- as.integer(if (identical(direction, "max")) which.max(restart.fval) else which.min(restart.fval))
  }

  bws$nomad.restart.results <- restart.results
  bws$nomad.restart.fval <- restart.fval
  bws$nomad.best.restart <- best.restart
  bws$nomad.restart.starts <- search_result$restart.starts
  bws$nomad.restart.degree.starts <- search_result$restart.degree.starts
  bws$nomad.restart.bandwidth.starts <- search_result$restart.bandwidth.starts
  bws$nomad.restart.start.info <- search_result$restart.start.info
  bws$nomad.remin <- isTRUE(search_result$nomad.remin)
  bws$nomad.remin.index <- search_result$nomad.remin.index
  bws$nomad.remin.roundtrip <- search_result$nomad.remin.roundtrip
  bws
}

.np_multistart_label <- function(x, tol = sqrt(.Machine$double.eps)) {
  if (!is.null(x$nomad.best.restart) &&
      length(x$nomad.best.restart) == 1L &&
      is.finite(x$nomad.best.restart)) {
    idx <- as.numeric(x$nomad.best.restart[1L])
    if (abs(idx - round(idx)) <= tol && idx >= 1)
      return(as.integer(round(idx)))
  }

  if (!is.null(x$ifval) &&
      length(x$ifval) == 1L &&
      is.finite(x$ifval)) {
    idx <- as.numeric(x$ifval[1L])
    if (abs(idx - round(idx)) <= tol) {
      idx <- as.integer(round(idx))
      return(if (idx <= 0L) 1L else idx)
    }
  }

  NA_integer_
}
  
pCatGofStr <- function(x){
  if(!identical(x$confusion.matrix, NA)){
    cat("\nConfusion Matrix\n")
    print(x$confusion.matrix)
  }

  if (!identical(x$CCR.overall,NA))
    cat("\nOverall Correct Classification Ratio: ", format(x$CCR.overall))

  if (!identical(x$CCR.byoutcome,NA)){
    cat("\nCorrect Classification Ratio By Outcome:\n")
    print(x$CCR.byoutcome)
  }

  if (!identical(x$fit.mcfadden,NA))
    cat("\nMcFadden-Puig-Kerschner performance measure: ", format(x$fit.mcfadden))

}

genDenEstStr <- function(x){
  loglik.str <- ""
  if (!(is.null(x$log_likelihood) || identical(x$log_likelihood, NA))) {
    loglik.str <- paste("\nLog Likelihood:", format(x$log_likelihood))
  }
  paste("\nBandwidth Type: ", x$ptype, loglik.str, sep = "")
}

genRegEstStr <- function(x){
  x_bws <- if (is.list(x)) x[["bws", exact = TRUE]] else NULL
  regtype <- if (!is.null(x$regtype)) x$regtype else if (!is.null(x_bws)) x_bws$regtype else NULL
  basis <- if (!is.null(x$basis)) x$basis else if (!is.null(x_bws)) x_bws$basis else NULL
  bern <- if (!is.null(x$bernstein.basis)) x$bernstein.basis else if (!is.null(x_bws)) x_bws$bernstein.basis else NULL
  est.label <- if (identical(regtype, "lp")) npFormatRegressionType(x) else x$pregtype
  basis.family <- if (identical(regtype, "lp")) npLpBasisFamilyLabel(basis) else NULL
  basis.rep <- if (identical(regtype, "lp")) npLpBasisRepresentationLabel(bern, basis) else NULL
  est.prefix <- if (!is.null(x_bws) && npUsesPolynomialSummaryLabel(x_bws))
    "Polynomial Type"
  else
    "Kernel Regression Estimator"
  est.label.str <- if (is.null(est.label)) "" else paste("\n", est.prefix, ": ", est.label, sep = "")
  basis.family.str <- if (is.null(basis.family)) "" else paste("\nLP Basis Family:", basis.family)
  basis.rep.str <- if (is.null(basis.rep)) "" else paste("\nLP Basis Representation:", basis.rep)
  ptype.str <- if (is.null(x$ptype)) "" else paste("\nBandwidth Type:", x$ptype)
  tau.str <- if (is.null(x$tau)) "" else paste("\nTau:", paste(x$tau, collapse = ", "))
  paste(est.label.str, basis.family.str, basis.rep.str, ptype.str, tau.str, sep = "")
}

npLpBasisFamilyLabel <- function(basis){
  basis.value <- if (is.null(basis) || !length(basis)) "glp" else basis
  b <- tolower(basis.value)
  switch(b,
         glp = "Generalized",
         additive = "Additive",
         tensor = "Tensor",
         tools::toTitleCase(b))
}

npLpBasisRepresentationLabel <- function(bernstein, basis = "glp"){
  if (!isTRUE(bernstein))
    return("Raw")
  if (identical(tolower(basis), "glp"))
    return("Shifted Legendre (degree-graded orthonormal)")
  "Bernstein"
}

.np_lp_term_capacity <- 100000L

npLpCompleteTermStatus <- function(basis = "glp", degree, nobs = Inf,
                                   capacity = .np_lp_term_capacity) {
  basis <- match.arg(basis, c("glp", "additive", "tensor"))
  degree <- npValidateGlpDegree(
    regtype = "lp",
    degree = degree,
    ncon = length(degree),
    argname = "degree"
  )
  if (length(nobs) != 1L || !is.numeric(nobs) || is.na(nobs) ||
      nobs <= 0 || (!is.finite(nobs) && !identical(as.double(nobs), Inf)))
    stop("nobs must be a single positive finite value or Inf", call. = FALSE)
  if (is.finite(nobs) && nobs != floor(nobs))
    stop("nobs must be integer-valued", call. = FALSE)
  if (length(capacity) != 1L || !is.numeric(capacity) || is.na(capacity) ||
      !is.finite(capacity) || capacity <= 0 || capacity != floor(capacity) ||
      capacity >= .Machine$integer.max)
    stop("capacity must be a single positive integer", call. = FALSE)

  capacity <- as.integer(capacity)
  ceiling <- as.integer(capacity) + 1L
  nterms <- if (!length(degree)) {
    1L
  } else if (identical(basis, "additive")) {
    value <- 1L
    for (d in degree) {
      if (d >= ceiling - value) {
        value <- ceiling
        break
      }
      value <- value + d
    }
    value
  } else if (identical(basis, "tensor")) {
    value <- 1L
    for (d in degree) {
      factor <- d + 1L
      if (value > ceiling %/% factor) {
        value <- ceiling
        break
      }
      value <- value * factor
    }
    value
  } else {
    dmax <- max(degree)
    count <- integer(dmax + 1L)
    count[[1L]] <- 1L
    for (d in degree) {
      next.count <- integer(dmax + 1L)
      for (total in 0L:dmax) {
        if (count[[total + 1L]] == 0L)
          next
        upper <- min(d, dmax - total)
        for (value in 0L:upper) {
          idx <- total + value + 1L
          add <- count[[total + 1L]]
          next.count[[idx]] <- if (add >= ceiling - next.count[[idx]])
            ceiling
          else
            next.count[[idx]] + add
        }
      }
      count <- next.count
    }
    value <- 0L
    for (add in count) {
      if (add >= ceiling - value) {
        value <- ceiling
        break
      }
      value <- value + add
    }
    value
  }

  capacity.ok <- nterms <= capacity
  rank.ok <- !is.finite(nobs) || nterms < as.double(nobs)
  status <- if (!capacity.ok) {
    "capacity_exceeded"
  } else if (!rank.ok) {
    "rank_inadmissible"
  } else {
    "valid"
  }

  structure(
    list(
      basis = basis,
      nterms = nterms,
      nobs = as.double(nobs),
      capacity = as.double(capacity),
      capacity.ok = capacity.ok,
      rank.ok = rank.ok,
      status = status
    ),
    class = "np.lp.term.status"
  )
}

.np_undefined_fit_rows <- function(rows, where, external = FALSE,
                                   reason = "kernel-weighted system has no usable support or could not be solved") {
  location <- paste(utils::head(rows, 6L), collapse = ", ")
  if (length(rows) > 6L)
    location <- paste0(location, ", ...")
  message <- sprintf("%s: local fit is undefined at %d row(s) (%s): %s",
                     where, length(rows), location, reason)
  if (!external)
    stop(message, call. = FALSE)
  if (!isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) ||
      (isTRUE(mpi.is.master()) && isTRUE(mpi.comm.rank(0L) == 0L)))
    .np_warning(paste0(message,
      "; returning NA for fitted values and associated outputs. ",
      "Consider a larger bandwidth or another kernel."), call. = FALSE)
  invisible(NULL)
}

npValidateLpBasisAdmission <- function(basis = "glp", degree, nobs,
                                       where = "local-polynomial estimator") {
  admission <- npLpCompleteTermStatus(
    basis = basis,
    degree = degree,
    nobs = nobs
  )
  if (!admission$capacity.ok) {
    message <- sprintf(
      "%s: LP basis dimension exceeds supported term capacity (%d); reduce degree",
      where,
      as.integer(admission$capacity)
    )
  } else if (!admission$rank.ok) {
    message <- sprintf(
      "%s: LP basis dimension (%s) exceeds nobs - 1 (%s); reduce degree",
      where,
      format(admission$nterms, trim = TRUE, scientific = FALSE),
      format(admission$nobs - 1.0, trim = TRUE, scientific = FALSE)
    )
  } else {
    return(invisible(admission))
  }
  stop(errorCondition(message, call = NULL,
    class = "np_degree_candidate_invalid",
    degree = as.integer(degree), admission = admission))
}

npLpBasisNcol <- function(basis = "glp", degree){
  if (is.null(degree) || !length(degree))
    return(NA_real_)
  admission <- npLpCompleteTermStatus(basis = basis, degree = degree)
  if (!admission$capacity.ok) {
    stop(sprintf(
      "LP basis dimension exceeds supported term capacity (%d)",
      as.integer(admission$capacity)
    ), call. = FALSE)
  }
  admission$nterms
}

npFormatRegressionType <- function(x){
  x_bws <- if (is.list(x)) x[["bws", exact = TRUE]] else NULL
  regtype <- if (!is.null(x$regtype)) {
    x$regtype
  } else if (!is.null(x_bws) && !is.null(x_bws$regtype)) {
    x_bws$regtype
  } else {
    NULL
  }

  pregtype <- if (!is.null(x$pregtype)) {
    x$pregtype
  } else if (!is.null(x_bws) && !is.null(x_bws$pregtype)) {
    x_bws$pregtype
  } else {
    NULL
  }

  if (!identical(regtype, "lp"))
    return(pregtype)

  degree <- if (!is.null(x$degree)) {
    x$degree
  } else if (!is.null(x_bws) && !is.null(x_bws$degree)) {
    x_bws$degree
  } else {
    NULL
  }

  if (is.null(degree) || length(degree) == 0)
    return("Local-Polynomial")

  basis <- if (!is.null(x$basis)) {
    x$basis
  } else if (!is.null(x_bws) && !is.null(x_bws$basis)) {
    x_bws$basis
  } else {
    "glp"
  }
  basis.family <- npLpBasisFamilyLabel(basis)

  if (!is.null(x$child.degree.common) && !isTRUE(x$child.degree.common))
    return(sprintf("Local-Polynomial (%s basis; child-specific degree)",
                   basis.family))

  sprintf("Local-Polynomial (%s basis; degree = %s)",
          basis.family, paste(degree, collapse = ","))
}

npBandwidthSummaryLabel <- function(bwtype, bwscaling = FALSE){
  if (isTRUE(bwscaling))
    return("Scale Factor(s)")

  if (identical(bwtype, "fixed"))
    return("Bandwidth(s)")

  "NN Index(s)"
}

.np_search_param_type <- function(bwtype, is.continuous) {
  if (isTRUE(is.continuous)) {
    if (identical(as.character(bwtype)[1L], "fixed")) "Bandwidth" else "NN Index"
  } else {
    "Lambda"
  }
}

.np_nn_sample_max <- function(bws) {
  if (is.null(bws) || is.null(bws$nobs))
    return(NA_real_)
  out <- suppressWarnings(as.double(as.integer(bws$nobs)[1L] - 1L))
  if (is.finite(out) && out >= 1) out else NA_real_
}

.np_search_param_format <- function(x) {
  trimws(format(sapply(x, format), trim = TRUE), which = "both")
}

.np_text_lpad <- function(x, width) {
  x <- as.character(x)
  paste0(blank(pmax(0L, width - nchar(x))), x)
}

.np_text_rpad <- function(x, width) {
  x <- as.character(x)
  paste0(x, blank(pmax(0L, width - nchar(x))))
}

.np_search_param_table_lines <- function(mat) {
  mat <- as.matrix(mat)
  col.widths <- vapply(seq_len(ncol(mat)), function(j) {
    max(nchar(c(colnames(mat)[j], mat[, j])), na.rm = TRUE)
  }, numeric(1L))
  row.labels <- rownames(mat)
  row.width <- max(nchar(row.labels), na.rm = TRUE)

  out <- paste0(blank(row.width), " ",
                paste(.np_text_lpad(colnames(mat), col.widths),
                      collapse = "  "))
  rows <- vapply(seq_len(nrow(mat)), function(i) {
    paste0(.np_text_rpad(row.labels[i], row.width), " ",
           paste(.np_text_lpad(mat[i, ], col.widths), collapse = "  "))
  }, character(1L))
  c(out, rows)
}

.np_search_param_table_fits <- function(out, width = getOption("width", 80L)) {
  if (!length(out))
    return(TRUE)
  max(nchar(out), na.rm = TRUE) <= width
}

printSearchParameterSummary <- function(values,
                                        varnames,
                                        bws,
                                        vari = "x",
                                        role = NULL,
                                        fallback.label = NULL,
                                        digits = NULL) {
  if (is.null(bws) || is.null(values) || is.null(varnames)) {
    print(matrix(values, ncol = length(values),
                 dimnames = list(fallback.label, varnames)))
    return(invisible(NULL))
  }

  dat <- if (!is.null(bws$dati) && !is.null(bws$dati[[vari]])) {
    bws$dati[[vari]]
  } else if (identical(vari, "x") && !is.null(bws$xdati)) {
    bws$xdati
  } else if (identical(vari, "y") && !is.null(bws$ydati)) {
    bws$ydati
  } else {
    NULL
  }

  if (is.null(dat) || is.null(dat$icon) || length(dat$icon) != length(values)) {
    print(matrix(values, ncol = length(values),
                 dimnames = list(fallback.label, varnames)))
    return(invisible(NULL))
  }

  values <- as.double(values)
  varnames <- as.character(varnames)
  is.cont <- as.logical(dat$icon)
  types <- vapply(is.cont, function(z) .np_search_param_type(bws$type, z), character(1L))

  # Preserve the compact historical display when all entries are plain
  # continuous fixed bandwidths.
  if (all(types == "Bandwidth")) {
    print(matrix(values, ncol = length(values),
                 dimnames = list(fallback.label, varnames)))
    return(invisible(NULL))
  }

  max.values <- rep(NA_real_, length(values))
  sample.max <- .np_nn_sample_max(bws)
  nn.idx <- which(types == "NN Index")
  if (length(nn.idx) && is.finite(sample.max))
    max.values[nn.idx] <- sample.max

  sum.num <- if (!is.null(bws$sumNum) && !is.null(bws$sumNum[[vari]])) {
    suppressWarnings(as.double(bws$sumNum[[vari]]))
  } else {
    rep(NA_real_, length(values))
  }
  if (length(sum.num) == length(values)) {
    lambda.idx <- which(types == "Lambda")
    max.values[lambda.idx] <- sum.num[lambda.idx]
  }

  value.chr <- .np_search_param_format(values)
  max.chr <- ifelse(is.finite(max.values), .np_search_param_format(max.values), "--")
  extended <- rep(FALSE, length(values))
  if (length(nn.idx) && is.finite(sample.max))
    extended[nn.idx] <- is.finite(values[nn.idx]) & values[nn.idx] > sample.max

  mat <- rbind(Type = types, Value = value.chr)
  if (any(is.finite(max.values)))
    mat <- rbind(mat, Max = max.chr)
  if (any(extended))
    mat <- rbind(mat, Extended = ifelse(extended, "yes", "--"))
  colnames(mat) <- varnames

  title <- if (is.null(role) || !nzchar(role)) {
    "Search Parameter(s):"
  } else {
    paste0(role, " Search Parameter(s):")
  }
  out <- .np_search_param_table_lines(mat)
  if (.np_search_param_table_fits(out)) {
    cat(title, "\n", paste(out, collapse = "\n"), "\n", sep = "")
    return(invisible(NULL))
  }

  cat(title)
  for (i in seq_along(values)) {
    pieces <- c(
      paste0("Type: ", types[i]),
      paste0("Value: ", value.chr[i])
    )
    if (is.finite(max.values[i]))
      pieces <- c(pieces, paste0("Max: ", max.chr[i]))
    if (isTRUE(extended[i]))
      pieces <- c(pieces, "Extended: yes")
    cat("\n", varnames[i], " ", paste(pieces, collapse = " "), sep = "")
  }
  cat("\n")
  invisible(NULL)
}

npPolynomialSummaryLabel <- function(x){
  if (npUsesPolynomialSummaryLabel(x))
    "Polynomial Type"
  else
    "Regression Type"
}

npUsesPolynomialSummaryLabel <- function(x){
  density.classes <- c("bandwidth", "dbandwidth", "conbandwidth", "condbandwidth")
  any(class(x) %in% density.classes)
}

.np_summary_missing_number <- function(x) {
  length(x) != 1L || is.na(x) || !is.finite(x)
}

.np_summary_format_count <- function(x) {
  format(round(as.numeric(x)[1L]), big.mark = ",", trim = TRUE,
         scientific = FALSE)
}

.np_summary_format_percent <- function(hits, requests) {
  format(round(100 * as.numeric(hits)[1L] / as.numeric(requests)[1L], 1L),
         nsmall = 1L, trim = TRUE)
}

.np_summary_evaluation_cache_line <- function(stage, hits, lookups) {
  if (.np_summary_missing_number(hits) ||
      .np_summary_missing_number(lookups) ||
      hits <= 0 || lookups <= 0 || lookups < hits)
    return(NULL)

  label <- if (is.null(stage) || !length(stage) || is.na(stage[1L]) ||
               !nzchar(as.character(stage[1L]))) {
    "Evaluation cache"
  } else {
    paste0("Evaluation cache (", as.character(stage[1L]), ")")
  }

  paste0(label, ": ", .np_summary_format_count(hits), " hits / ",
         .np_summary_format_count(lookups), " lookups (",
         .np_summary_format_percent(hits, lookups), "%)")
}

.np_summary_fast_route_line <- function(fast, computed) {
  if (.np_summary_missing_number(fast) ||
      .np_summary_missing_number(computed) ||
      fast <= 0 || computed <= 0 || fast > computed)
    return(NULL)

  paste0("Fast CV route: ", .np_summary_format_count(fast),
         " of ", .np_summary_format_count(computed),
         " function evaluations (",
         .np_summary_format_percent(fast, computed), "%)")
}

.np_summary_named_number <- function(x, name) {
  if (is.null(x) || is.null(names(x)) || !(name %in% names(x)))
    return(NA_real_)
  out <- suppressWarnings(as.numeric(x[[name]][1L]))
  if (length(out) != 1L) NA_real_ else out
}

.np_summary_nomad_cache_counts <- function(x) {
  ds <- x$degree.search
  if (!is.list(ds) || is.null(ds$restart.results) ||
      !is.list(ds$restart.results))
    return(list(hits = NA_real_, lookups = NA_real_))

  hits <- 0
  lookups <- 0
  found <- FALSE

  for (res in ds$restart.results) {
    native <- if (is.list(res)) res$native else NULL
    if (!is.list(native))
      next
    h <- .np_summary_named_number(native, "cache_hits")
    l <- .np_summary_named_number(native, "total_evaluations")
    if (.np_summary_missing_number(h) || .np_summary_missing_number(l))
      next
    hits <- hits + h
    lookups <- lookups + l
    found <- TRUE
  }

  if (!isTRUE(found))
    return(list(hits = NA_real_, lookups = NA_real_))
  list(hits = hits, lookups = lookups)
}

.np_summary_evaluation_cache_counts <- function(x) {
  ds <- x$degree.search
  nn.cache <- if (is.list(ds) && !is.null(ds$nn.cache)) ds$nn.cache else x$nn.cache
  objective.hits <- .np_summary_named_number(nn.cache, "objective.hits")
  objective.lookups <- .np_summary_named_number(nn.cache, "objective.visits")
  objective.raw <- .np_summary_named_number(nn.cache, "objective.raw.evals")
  if (.np_summary_missing_number(objective.hits))
    objective.hits <- .np_summary_named_number(nn.cache, "hits")
  if (.np_summary_missing_number(objective.lookups))
    objective.lookups <- .np_summary_named_number(nn.cache, "visits")
  if (.np_summary_missing_number(objective.lookups)) {
    if (.np_summary_missing_number(objective.raw))
      objective.raw <- .np_summary_named_number(nn.cache, "raw.evals")
    if (!.np_summary_missing_number(objective.raw) &&
        !.np_summary_missing_number(objective.hits))
      objective.lookups <- objective.raw + objective.hits
  }
  list(hits = objective.hits, lookups = objective.lookups)
}

.np_summary_r_optim_method <- function(x) {
  method <- x$pomethod
  if (is.null(method) || !length(method))
    return(NA_character_)
  method <- as.character(method[1L])
  if (is.na(method) || !(method %in% c("Nelder-Mead", "BFGS", "CG")))
    return(NA_character_)
  method
}

.np_summary_evaluation_cache_stage <- function(x) {
  optim.method <- .np_summary_r_optim_method(x)
  if (!is.na(optim.method))
    return(paste0("R optim: ", optim.method))

  route <- character()
  for (field in c("bwsolver", "search.engine")) {
    value <- x[[field]]
    if (!is.null(value) && length(value) && !is.na(value[1L]))
      route <- c(route, as.character(value[1L]))
  }
  degree.search <- x$degree.search
  if (is.list(degree.search)) {
    for (field in c("mode", "method", "engine")) {
      value <- degree.search[[field]]
      if (!is.null(value) && length(value) && !is.na(value[1L]))
        route <- c(route, as.character(value[1L]))
    }
  }

  if (any(route %in% c("powell", "mads+powell")))
    return("Powell")

  semiparametric <- inherits(x, "scbandwidth") || inherits(x, "sibandwidth")
  if (any(route %in% c("cell", "nomad+powell")))
    return(if (semiparametric) NA_character_ else "Powell")
  if (any(route %in% c("mads", "nomad")))
    return("NOMAD")

  core.classes <- c("bandwidth", "dbandwidth", "rbandwidth",
                    "conbandwidth", "condbandwidth", "plbandwidth")
  if (any(vapply(core.classes, function(class.name) inherits(x, class.name),
                 logical(1L))))
    return("Powell")

  NA_character_
}

.np_bandwidth_eval_accounting_lines <- function(x) {
  lines <- character()
  cache.hits.displayed <- 0

  nomad.cache <- .np_summary_nomad_cache_counts(x)
  line <- .np_summary_evaluation_cache_line("NOMAD",
                                             nomad.cache$hits,
                                             nomad.cache$lookups)
  has.nomad.cache <- !is.null(line)
  if (has.nomad.cache)
    lines <- c(lines, line)

  ## NOMAD cache hits are whole-parameter point lookups. The package-side
  ## evaluation-cache and fast-route counts below belong to different layers,
  ## so they are not subtracted from the NOMAD counts.
  evaluation.cache <- .np_summary_evaluation_cache_counts(x)
  line <- .np_summary_evaluation_cache_line(
    .np_summary_evaluation_cache_stage(x),
    evaluation.cache$hits,
    evaluation.cache$lookups
  )
  if (!is.null(line)) {
    lines <- c(lines, line)
    cache.hits.displayed <- cache.hits.displayed + evaluation.cache$hits
  }

  if (!(is.null(x$num.feval.fast) ||
        (length(x$num.feval.fast) == 1L && is.na(x$num.feval.fast)))) {
    fast <- suppressWarnings(as.numeric(x$num.feval.fast[1L]))
    computed <- suppressWarnings(as.numeric(x$num.feval[1L]))
    if (is.finite(fast) && fast > 0) {
      fast.extra <- if (cache.hits.displayed > 0) {
        fast - cache.hits.displayed
      } else {
        fast
      }
      if (is.finite(fast.extra) && fast.extra > 0) {
        line <- .np_summary_fast_route_line(fast.extra, computed)
        if (!is.null(line))
          lines <- c(lines, line)
      }
    }
  }

  if (!(is.null(x$num.feval.guarded) ||
        (length(x$num.feval.guarded) == 1L && is.na(x$num.feval.guarded)))) {
    guarded <- suppressWarnings(as.numeric(x$num.feval.guarded[1L]))
    if (is.finite(guarded) && guarded > 0)
      lines <- c(lines, paste0("Guarded evaluations: ",
                               .np_summary_format_count(guarded)))
  }

  if (!(is.null(x$num.feval.certified) ||
        (length(x$num.feval.certified) == 1L &&
         is.na(x$num.feval.certified)))) {
    certified <- suppressWarnings(as.numeric(x$num.feval.certified[1L]))
    if (is.finite(certified) && certified > 0)
      lines <- c(lines, paste0("Beta-range certification evaluations: ",
                               .np_summary_format_count(certified)))
  }

  lines
}


## bandwidth-related report generating functions
genBwSelStr <- function(x, nn.reference = "n-1"){
  fval.str <- ""
  if (!identical(x$fval, NA)) {
    ms.label <- .np_multistart_label(x)
    fval.str <- if (is.na(ms.label)) {
      paste("\nObjective Function Value: ", format(x$fval), sep = "")
    } else {
      paste("\nObjective Function Value: ", format(x$fval),
            " (achieved on multistart ", ms.label, ")", sep = "")
    }
  }

  nfe.str <- ""
  if(!(is.null(x$num.feval) || (length(x$num.feval) == 1L && is.na(x$num.feval)))){
    nfe.str <- paste("\nNumber of Function Evaluations: ", format(x$num.feval), sep="")
    nfe.lines <- .np_bandwidth_eval_accounting_lines(x)
    if(length(nfe.lines) > 0L)
      nfe.str <- paste(c(nfe.str, nfe.lines), collapse = "\n")
  }

  pregtype <- npFormatRegressionType(x)

  pregtype.str <- if (is.null(pregtype)) "" else paste("\n", npPolynomialSummaryLabel(x), ": ", pregtype, sep = "")
  pmethod.str <- if (is.null(x$pmethod)) "" else paste("\nBandwidth Selection Method:", x$pmethod)
  degree.search.str <- .np_degree_search_summary_str(x)
  formula.str <- if (!identical(x$formula, NULL)) paste("\nFormula:", paste(deparse(x$formula), collapse = "\n")) else ""
  ptype.str <- if (is.null(x$ptype)) "" else paste("\nBandwidth Type: ", x$ptype, sep = "")
  extendednn.str <- if (npRegressionHasExtendedNn(x)) {
    paste0("\nExtended NN: K above ", nn.reference, " scales the saturated nearest-neighbor bandwidth")
  } else {
    ""
  }

  paste(pregtype.str,
        pmethod.str,
        degree.search.str,
        formula.str,
        ptype.str,
        extendednn.str,
        fval.str,
        nfe.str,
        .np_profile_text(x),
        sep = "")
}

# Mark genuine active constraints at reporting time. Avoid matching
# printed strings, categorical maxima, NN counts and stored-only widths.
.np_bw_lower_hits <- function(x, factor, continuous) {
  none <- rep.int(FALSE, length(continuous))
  lower <- x[["scale.factor.search.lower"]]
  if (is.null(lower)) lower <- x[["scale.factor.lower.bound"]]
  count <- x[["num.feval"]]
  loss <- x[["fval"]]
  if (!identical(x[["type"]], "fixed") || identical(x[["pmethod"]], "Manual") ||
      !is.numeric(lower) || length(lower) != 1L || !is.finite(lower) || lower <= 0 ||
      !is.numeric(count) || length(count) != 1L || !is.finite(count) || count <= 0 ||
      !is.numeric(loss) || length(loss) != 1L || !is.finite(loss) ||
      !is.numeric(factor) || length(factor) != length(continuous))
    return(none)
  # Allow only rounding from conversion between scale and data units.
  !is.na(continuous) & continuous & is.finite(factor) & factor > 0 &
    abs(factor - lower) <= 8 * .Machine$double.eps * lower
}

genBwScaleStrs <- function(x){
  ## approach is to take metadata and flatten it so it then can be
  ## processed into a single string

  vari <- names(x$sumNum)

  flat_varnames <- unlist(x$varnames[vari], use.names = FALSE)
  flat_vartitles <- unlist(
    lapply(vari, function(v) rep.int(x$vartitleabb[[v]], length(x$varnames[[v]]))),
    use.names = FALSE
  )
  flat_bandwidth <- unlist(x$bandwidth[vari], use.names = FALSE)
  flat_sum <- unlist(x$sumNum[vari], use.names = FALSE)
  flat_icon <- unlist(lapply(vari, function(v) x$dati[[v]]$icon), use.names = FALSE)

  sumText <- lapply(seq_along(flat_varnames), function(i) {
    if (isTRUE(flat_icon[[i]])) {
      if (x$type == "fixed") "Scale Factor:" else "NN Max:"
    } else {
      "Lambda Max:"
    }
  })

  valueText <- lapply(seq_along(flat_varnames), function(i) {
    if (isTRUE(flat_icon[[i]])) {
      if (x$type == "fixed") "Bandwidth:" else "NN Index:"
    } else {
      "Lambda:"
    }
  })

  nn.sample.max <- .np_nn_sample_max(x)
  flat_sum_display <- flat_sum
  lower.hit <- .np_bw_lower_hits(x, flat_sum, flat_icon)
  if (!identical(x$type, "fixed") && is.finite(nn.sample.max)) {
    for (i in seq_along(flat_sum_display)) {
      if (isTRUE(flat_icon[[i]]))
        flat_sum_display[[i]] <- nn.sample.max
    }
  }

  print.sumText <- lapply(seq_along(sumText), function(i) {
    nzchar(sumText[[i]]) &&
      !(isTRUE(flat_icon[[i]]) && !identical(x$type, "fixed") && !is.finite(nn.sample.max))
  })

  bandwidth.display <- trimws(npFormat(flat_bandwidth), which = "both")
  sum.display <- trimws(npFormat(flat_sum_display), which = "both")
  value.label.width <- max(nchar(unlist(valueText)), na.rm = TRUE)
  sum.label.width <- max(nchar(unlist(sumText)), na.rm = TRUE)
  value.width <- max(nchar(bandwidth.display), na.rm = TRUE)
  sum.width <- max(nchar(sum.display), na.rm = TRUE)

  t.nchar <- lapply(flat_varnames, nchar)
                    
  maxNameLen <- max(unlist(t.nchar))

  vatText <- lapply(seq_along(t.nchar), function(j){
    paste("\n", rpad(flat_vartitles[[j]]), "Var. Name: ",
          flat_varnames[[j]],
          sapply(t.nchar[[j]], function(nc){
            paste(rep(' ', maxNameLen - nc), collapse='')
          }), sep='')
  })

  return(sapply(seq_along(t.nchar), function(j){
    sum.str <- ""
    if (isTRUE(print.sumText[[j]]))
      sum.str <- paste(.np_text_rpad(sumText[[j]], sum.label.width),
                       .np_text_lpad(sum.display[[j]], sum.width),
                       sep = " ")
    if (isTRUE(flat_icon[[j]]) &&
        !identical(x$type, "fixed") &&
        is.finite(nn.sample.max) &&
        is.finite(flat_bandwidth[[j]]) &&
        flat_bandwidth[[j]] > nn.sample.max)
      sum.str <- paste(sum.str, " Extended: yes", sep = "")
    value.str <- paste(.np_text_rpad(valueText[[j]], value.label.width),
                       .np_text_lpad(bandwidth.display[[j]], value.width),
                       sep = " ")
    paste(vatText[[j]], " ", value.str,
          if (nzchar(sum.str)) paste0("  ", sum.str) else "",
          if (lower.hit[[j]]) " [at lower search bound]" else "",
          sep = "", collapse = "")
  }))
}

.np_bootstrap_upper_tail_count <- function(bootstrap, observed) {
  # Count ties as at least as extreme for discrete bootstrap statistics.
  if (length(observed) != 1L)
    stop("bootstrap p-value observed statistic must be scalar", call. = FALSE)
  B <- length(bootstrap)
  if (B < 1L)
    stop("bootstrap p-value requires at least one replication", call. = FALSE)
  sum(bootstrap >= observed)
}

.np_bootstrap_upper_tail_pvalue <- function(bootstrap, observed) {
  .np_bootstrap_upper_tail_count(bootstrap, observed) / length(bootstrap)
}

.np_test_format_pvalue <- function(p, B = NULL) {
  formatted <- format.pval(p)
  if (!is.null(B))
    formatted[!is.na(p) & p == 0] <- paste0("0 (0 of ", B, ")")
  formatted
}

.np_test_timed_result <- function(result, started) {
  force(result)
  result$total.time <- proc.time()[["elapsed"]] - started
  result
}

.np_test_print_time <- function(object) {
  .np_profile_print(object)
  elapsed <- object[["total.time", exact = TRUE]]
  if (!is.null(elapsed))
    cat("Computation Time: ", format(elapsed), " seconds\n", sep = "")
  invisible(NULL)
}

npFormat <- function(x){
  format(sapply(x,format))
}

.np_match_arg_named <- function(arg, choices, arg.name, suggest = FALSE) {
  tryCatch(
    match.arg(arg, choices),
    error = function(condition) {
      condition$message <- sub(
        "'arg'", sprintf("'%s'", arg.name),
        conditionMessage(condition), fixed = TRUE
      )
      if (suggest && is.character(arg) && length(arg) == 1L && !is.na(arg)) {
        hint <- if (tolower(arg) %in% choices) tolower(arg) else
          .np_public_dots_suggestion(arg, choices)
        if (!is.null(hint))
          condition$message <- sprintf("%s; did you mean '%s'?", condition$message, hint)
      }
      condition$call <- call("match.arg", as.name(arg.name))
      stop(condition)
    }
  )
}

.np_bw_kernel_family_lines <- function(x, variables, family,
                                       indicator, type, print.type,
                                       conditional.xy) {
  counts <- vapply(variables, function(variable) {
    sum(x[["dati"]][[variable]][[indicator]])
  }, numeric(1L))
  active <- which(counts > 0)
  if (!length(active))
    return(character())

  if (conditional.xy) {
    type.lines <- vapply(active, function(i) {
      variable <- variables[[i]]
      paste0(
        family, " Kernel Type (", x[["vartitleabb"]][[variable]],
        " Var.): ", x[["klist"]][[variable]][[print.type]]
      )
    }, character(1L))
  } else {
    types <- vapply(variables, function(variable) {
      x[["klist"]][[variable]][[type]]
    }, character(1L))
    if (length(unique(types)) == 1L) {
      type.lines <- paste0(
        family, " Kernel Type: ",
        x[["klist"]][[variables[[1L]]]][[print.type]]
      )
    } else {
      type.lines <- vapply(active, function(i) {
        variable <- variables[[i]]
        paste0(
          family, " Kernel Type (", x[["vartitleabb"]][[variable]],
          " Var.): ", x[["klist"]][[variable]][[print.type]]
        )
      }, character(1L))
    }
  }

  count.lines <- vapply(active, function(i) {
    variable <- variables[[i]]
    paste0(
      "No. ", family, pad(x[["vartitle"]][[variable]]),
      "Vars.: ", counts[[i]]
    )
  }, character(1L))

  c(type.lines, count.lines)
}

genBwKerStrs <- function(x) {
  variables <- names(x[["klist"]])
  conditional.xy <- length(variables) == 2L &&
    all(c("x", "y") %in% variables)
  families <- list(
    list(
      family = "Continuous", indicator = "icon",
      type = "ckertype", print.type = "pckertype"
    ),
    list(
      family = "Unordered Categorical", indicator = "iuno",
      type = "ukertype", print.type = "pukertype"
    ),
    list(
      family = "Ordered Categorical", indicator = "iord",
      type = "okertype", print.type = "pokertype"
    )
  )

  sections <- lapply(families, function(specification) {
    .np_bw_kernel_family_lines(
      x = x,
      variables = variables,
      family = specification[["family"]],
      indicator = specification[["indicator"]],
      type = specification[["type"]],
      print.type = specification[["print.type"]],
      conditional.xy = conditional.xy
    )
  })
  sections <- sections[lengths(sections) > 0L]
  if (!length(sections))
    return("")

  paste0(
    "\n\n",
    paste(vapply(sections, paste, character(1L), collapse = "\n"),
          collapse = "\n\n")
  )
}

## statistical functions
RSQfunc <- function(y,y.pred) {
  y.mean <- mean(y)
  (sum((y-y.mean)*(y.pred-y.mean))^2)/(sum((y-y.mean)^2)*sum((y.pred-y.mean)^2))
}

MSEfunc <- function(y,y.fit) {
  mean((y-y.fit)^2)
}

MAEfunc <- function(y,y.fit) {
  mean(abs(y-y.fit))
}

MAPEfunc <- function(y,y.fit) {
  jj = which(y != 0)
  
  mean(c(abs((y[jj]-y.fit[jj])/y[jj]), as.numeric(replicate(length(y)-length(jj),2))))
}

CORRfunc <- function(y,y.fit) {
  abs(corr(cbind(y,y.fit)))
}

SIGNfunc <- function(y,y.fit) {
  sum(sign(y) == sign(y.fit))/length(y)
}

EssDee <- function(y){
  if(any(dim(as.matrix(y)) == 0))
      return(0)
  sd.vec <- apply(as.matrix(y),2,sd)
  IQR.vec <- apply(as.matrix(y),2,IQR)/QFAC
  mad.vec <- apply(as.matrix(y),2,mad)
  a <- apply(cbind(sd.vec,IQR.vec,mad.vec),1, function(x) max(x))
  if(any(a<=0)) .np_warning(paste("variable ",which(a<=0)," appears to be constant",sep=""))
  a <- apply(cbind(sd.vec,IQR.vec,mad.vec),1, function(x) min(x[x>0]))  
  return(a)
}

.npConditionalNomadContScale <- function(ycon, xcon, iycon, ixcon, nconfac, where) {
  y_scale <- if (length(which(iycon)) > 0L) EssDee(ycon) else numeric(0L)
  x_scale <- if (length(which(ixcon)) > 0L) EssDee(xcon) else numeric(0L)
  cont_scale <- c(y_scale, x_scale) * nconfac
  expected <- length(which(iycon)) + length(which(ixcon))

  if (length(cont_scale) != expected) {
    stop(sprintf(
      "%s: internal NOMAD bandwidth scale mismatch (%d scale values for %d continuous bandwidth slots)",
      where, length(cont_scale), expected
    ))
  }

  cont_scale
}

.npAssertConditionalNomadSetup <- function(setup, where) {
  if (length(setup$cont_scale) != length(setup$cont_flat)) {
    stop(sprintf(
      "%s: internal NOMAD bandwidth transform mismatch (%d continuous scales for %d continuous slots)",
      where, length(setup$cont_scale), length(setup$cont_flat)
    ))
  }
  if (length(setup$cat_upper) != length(setup$cat_flat)) {
    stop(sprintf(
      "%s: internal NOMAD bandwidth transform mismatch (%d categorical bounds for %d categorical slots)",
      where, length(setup$cat_upper), length(setup$cat_flat)
    ))
  }
  invisible(setup)
}


##EssDee <- function(y){
##
##  sd.vec <- apply(as.matrix(y),2,sd)
##  IQR.vec <- apply(as.matrix(y),2,IQR)/QFAC
##  return(ifelse(sd.vec<IQR.vec|IQR.vec==0,sd.vec,IQR.vec))
##  
##}

## consolidating various bits of code related to converting internal settings
## to printable strings

bwmToPrint <- function(s){
  switch(s,
         manual = "Manual",
         cv.aic = "Expected Kullback-Leibler Cross-Validation",
         cv.ml = "Maximum Likelihood Cross-Validation",
         cv.cdf = "Least Squares Cross-Validation",
         cv.ls = "Least Squares Cross-Validation",
         cv.mae = "Mean Absolute Error Cross-Validation",
         "normal-reference" = "Normal Reference")
}

bwtToPrint <- function(s){
  switch(s,
         fixed = "Fixed",
         generalized_nn = "Generalized Nearest Neighbour",
         adaptive_nn = "Adaptive Nearest Neighbour" )
}

cktToPrint <- function(s, order = "", kerbound = "none"){
  pck <- switch(s,
                gaussian = paste(order,"Gaussian"),
                epanechnikov =  paste(order,"Epanechnikov"),
                uniform = "Uniform",
                beta = paste(order, "Beta associated"))
  if (!is.null(kerbound) && !identical(kerbound, "none"))
    pck <- paste0(pck, " (bounded/", kerbound, ")")
  pck
}

uktToPrint <- function(s){
  switch(s,
         aitchisonaitken = "Aitchison and Aitken",
         liracine = "Li and Racine (normalized)")
}

oktToPrint <- function(s, normalized = FALSE) {
  if(normalized){
    pok <- 
      switch(s,
             wangvanryzin = "Wang and Van Ryzin", 
             liracine = "Li and Racine (normalized)",
             nliracine = "Li and Racine (normalized)",
             "racineliyan" = "Racine, Li, and Yan")
  } else {
    pok <- 
      switch(s,
             wangvanryzin = "Wang and Van Ryzin", 
             liracine = "Li and Racine",
             nliracine = "Li and Racine (normalized)",
             "racineliyan" = "Racine, Li, and Yan")
  }
  return(pok)
}

### holding place for some generic methods

se <- function(x){
  UseMethod("se",x)
}

gradients <- function(x, ...){
  UseMethod("gradients",x)
}

.np_reject_unused_dots <- function(dots, where) {
  if (length(dots) == 0L)
    return(invisible(TRUE))

  dot.names <- names(dots)
  if (is.null(dot.names))
    dot.names <- rep("", length(dots))

  labels <- ifelse(nzchar(dot.names), dot.names, "<unnamed>")
  labels <- paste(sprintf("'%s'", labels), collapse = ", ")
  stop(sprintf("unused argument%s in %s: %s",
               if (length(dots) == 1L) "" else "s",
               where,
               labels),
       call. = FALSE)
}

## From crs to avoid crs:::W.glp

mypoly <- function(x,
                   ex=NULL,
                   degree,
                   gradient.compute = FALSE,
                   r=0,
                   Bernstein = TRUE,
                   complete.glp = FALSE) {

  if(missing(x)) stop(" Error: x required")
  if(missing(degree)) stop(" Error: degree required")
  if(degree < 1) stop(" Error: degree must be a positive integer")
  if(!is.logical(Bernstein)) stop(" Error: Bernstein must be logical")

  if(!Bernstein) {

    ## Raw polynomials and their derivatives

    if(!is.null(ex)) x <- ex

    if(gradient.compute) {
      Z <- NULL
      for(i in seq_len(degree)) {
        if((i-r) >= 0) {
          tmp <- (factorial(i)/factorial(i-r))*x^max(0,i-r)
        } else {
          tmp <- rep(0,length(x))
        }
        Z <- cbind(Z,tmp)
      }
    } else {
      Z <- outer(x,1L:degree,"^")
    }

  } else if (!isTRUE(complete.glp)) {
    ## Historical fixed-coordinate-degree Bernstein basis.  It is retained
    ## byte-for-byte for additive and tensor bases, where the selected columns
    ## span the requested space.  It is not closed on a sparse GLP lower set.
    x.train <- as.double(x)
    x.use <- if (is.null(ex)) x.train else as.double(ex)
    r <- if (gradient.compute) as.integer(r) else 0L
    if (is.na(r) || r < 0L) stop(" Error: derivative order must be a non-negative integer")

    xmin <- min(x.train)
    xmax <- max(x.train)
    xrange <- xmax - xmin
    if (!is.finite(xrange) || xrange <= 0) {
      Z <- matrix(0.0, nrow = length(x.use), ncol = degree)
    } else if (r > degree) {
      Z <- matrix(0.0, nrow = length(x.use), ncol = degree)
    } else {
      u <- (x.use - xmin) / xrange
      m <- degree - r
      coef.deriv <- if (r == 0L) {
        1.0
      } else {
        exp(lfactorial(degree) - lfactorial(m)) / (xrange^r)
      }

      z.list <- lapply(seq_len(degree), function(idx) {
        out <- rep(0.0, length(u))
        for (k in 0:r) {
          j <- idx - k
          if (j >= 0L && j <= m) {
            out <- out + ((-1.0)^(r - k)) * choose(r, k) * choose(m, j) * (u^j) * ((1.0 - u)^(m - j))
          }
        }
        coef.deriv * out
      })
      Z <- do.call(cbind, z.list)
    }
  } else {
    ## Orthonormalized Bernstein representation (shifted Legendre factors),
    ## aligned with the C-side complete-LP code. For degree k,
    ## sqrt(2k+1) P_k(2u-1) is an exact linear combination of the degree-k
    ## Bernstein polynomials and has exact polynomial degree k.
    x.train <- as.double(x)
    x.use <- if (is.null(ex)) x.train else as.double(ex)
    r <- if (gradient.compute) as.integer(r) else 0L
    if (is.na(r) || r < 0L) stop(" Error: derivative order must be a non-negative integer")

    xmin <- min(x.train)
    xmax <- max(x.train)
    xrange <- xmax - xmin
    if (!is.finite(xrange) || xrange <= 0) {
      Z <- matrix(0.0, nrow = length(x.use), ncol = degree)
    } else if (r > degree) {
      Z <- matrix(0.0, nrow = length(x.use), ncol = degree)
    } else {
      u <- (x.use - xmin) / xrange
      z <- 2.0 * u - 1.0
      deriv <- array(0.0, dim = c(length(u), degree + 1L, r + 1L))
      deriv[, 1L, 1L] <- 1.0
      if (degree >= 1L) {
        deriv[, 2L, 1L] <- z
        if (r >= 1L)
          deriv[, 2L, 2L] <- 2.0
      }
      if (degree >= 2L) {
        for (k in 1L:(degree - 1L)) {
          for (rr in 0L:min(r, k + 1L)) {
            value <- (2.0 * k + 1.0) * z * deriv[, k + 1L, rr + 1L] -
              k * deriv[, k, rr + 1L]
            if (rr > 0L)
              value <- value + (2.0 * k + 1.0) * 2.0 * rr * deriv[, k + 1L, rr]
            deriv[, k + 2L, rr + 1L] <- value / (k + 1.0)
          }
        }
      }
      Z <- vapply(seq_len(degree), function(k) {
        deriv[, k + 1L, r + 1L] * sqrt(2.0 * k + 1.0) / (xrange^r)
      }, numeric(length(u)))
      Z <- matrix(Z, nrow = length(u), ncol = degree)
    }
  }

  return(as.matrix(Z))

}

## W.lp accepts a vector of degrees and provides local-polynomial bases
## with selectable term structure (glp/additive/tensor).

npBuildLpTerms <- function(degree, basis = c("glp", "additive", "tensor")) {
  basis <- match.arg(basis)
  k <- length(degree)
  if (k == 0L)
    return(matrix(integer(0), nrow = 1L, ncol = 0L))

  degree <- as.integer(degree)
  if (identical(basis, "glp")) {
    dmax <- max(degree)
    cap <- 100000L
    current <- integer(k)
    rows <- vector("list", min(cap, 1024L))
    nrows <- 0L
    visit <- function(j, used) {
      if (j == 0L) {
        nrows <<- nrows + 1L
        if (nrows > cap)
          stop(sprintf("LP basis dimension exceeds supported term capacity (%d)", cap),
               call. = FALSE)
        if (nrows > length(rows))
          length(rows) <<- min(cap, max(nrows, 2L * length(rows)))
        rows[[nrows]] <<- current
        return(invisible(NULL))
      }
      for (value in 0L:min(degree[j], dmax - used)) {
        current[j] <<- value
        visit(j - 1L, used + value)
      }
      invisible(NULL)
    }
    visit(k, 0L)
    return(do.call(rbind, rows[seq_len(nrows)]))
  }

  degree.list <- lapply(degree, function(d) 0:d)
  z <- as.matrix(do.call(base::expand.grid, degree.list))
  s <- rowSums(z)

  if (identical(basis, "additive")) {
    ind <- (s > 0) & (rowSums(z > 0) == 1L)
    z <- z[ind, , drop = FALSE]
  } else if (identical(basis, "tensor")) {
    z <- z[s > 0, , drop = FALSE]
  }

  rbind(matrix(0L, nrow = 1L, ncol = k), z)
}

W.lp <- function(xdat = NULL,
                 exdat = NULL,
                 degree = NULL,
                 gradient.vec = NULL,
                 basis = c("glp", "additive", "tensor"),
                 bernstein.basis = TRUE,
                 Bernstein = bernstein.basis) {

  if(is.null(xdat)) stop(" Error: You must provide data")
  if(is.null(degree) || any(degree < 0)) stop(paste(" Error: degree vector must contain non-negative integers\ndegree is (", degree, ")\n",sep=""))
  basis <- match.arg(basis)

  xdat <- as.data.frame(xdat)

  xdat.col.numeric <- vapply(seq_len(ncol(xdat)), function(i) is.numeric(xdat[,i]), logical(1))
  k <- ncol(as.data.frame(xdat[,xdat.col.numeric]))

  xdat.numeric <- NULL
  if(k > 0) {
    xdat.numeric <- as.data.frame(xdat[,xdat.col.numeric])
    if(!is.null(exdat)) {
      exdat.numeric <- as.data.frame(exdat[,xdat.col.numeric])
    } else {
      exdat.numeric <- NULL
    }
  }

  if(!is.null(gradient.vec) && (length(gradient.vec) != k)) stop(paste(" Error: gradient vector and number of numeric predictors must be conformable\n",sep=""))
  if(!is.null(gradient.vec) && any(gradient.vec < 0)) stop(paste(" Error: gradient vector must contain non-negative integers\n",sep=""))

  if(!is.null(gradient.vec)) {
    gradient.compute <- TRUE
  } else {
    gradient.compute <- FALSE
    gradient.vec <- rep(NA,k)
  }

  if(length(degree) != k) stop(" Error: degree vector and number of numeric predictors incompatible")

  if(all(degree == 0) || (k == 0)) {

    ## Local constant OR no continuous variables

    constant <- if (gradient.compute && any(gradient.vec > 0L)) 0 else 1
    if(is.null(exdat)) {
      return(matrix(constant,nrow=nrow(as.data.frame(xdat)),ncol=1))
    } else {
      return(matrix(constant,nrow=nrow(as.data.frame(exdat)),ncol=1))
    }

  } else {

    z <- npBuildLpTerms(degree = degree, basis = basis)
    z.noi <- z[-1L, , drop = FALSE]
    if(is.null(exdat)) {
      res <- rep.int(1,nrow(xdat.numeric))
    } else {
      res <- rep.int(1,nrow(exdat.numeric))
    }
    if(degree[1] > 0) {
      res <- cbind(1, mypoly(x=xdat.numeric[,1],
                             ex=exdat.numeric[,1],
                             degree=degree[1],
                             gradient.compute=gradient.compute,
                             r=gradient.vec[1],
                             Bernstein=Bernstein,
                             complete.glp=identical(basis, "glp")))[, 1 + z.noi[, 1]]

    }
    if(k > 1) for (i in 2:k) if(degree[i] > 0) {
      res <- res * cbind(1, mypoly(x=xdat.numeric[,i],
                                   ex=exdat.numeric[,i],
                                   degree=degree[i],
                                   gradient.compute=gradient.compute,
                                   r=gradient.vec[i],
                                   Bernstein=Bernstein,
                                   complete.glp=identical(basis, "glp")))[, 1 + z.noi[, i]]
    }

    if(is.null(exdat)) {
      res <- matrix(res,nrow=NROW(xdat))
    } else {
      res <- matrix(res,nrow=NROW(exdat))
    }
    colnames(res) <- apply(z.noi, 1L, function(x) paste(x, collapse = "."))

    if(gradient.compute) {
      # A constant factor on any differentiated axis annihilates the product.
      # Nonconstant Bernstein column indices are not polynomial degrees;
      # mypoly, not this mask, owns their within-axis derivatives.
      axes <- which(gradient.vec > 0L)
      if (length(axes)) {
        zero <- rowSums(z.noi[, axes, drop = FALSE] == 0L) > 0L
        res[, zero] <- 0
      }
      return(cbind(if (length(axes)) 0 else 1,res))
    } else {
      return(cbind(1,res))
    }

  }

}

### internal constants used in the c backend

SF_NORMAL = 0
SF_ARB = 1

BW_FIXED = 0
BW_GEN_NN = 1
BW_ADAP_NN = 2

IMULTI_TRUE = 1
IMULTI_FALSE = 0

RE_MIN_TRUE = 0
RE_MIN_FALSE = 1

IO_MIN_TRUE = 1
IO_MIN_FALSE = 0

USE_START_NO = 0
USE_START_YES = 1

NP_DO_DENS = 1
NP_DO_DIST = 0

## initially making an np-wide option via the 'options' mechanism
DO_TREE_NO = 0
DO_TREE_YES = 1

##kernel defs
CKER_GAUSS = 0
CKER_EPAN  = 4
CKER_UNI   = 8
CKER_RESERVED = 9

CKER_FAMILY_LEGACY = 0L
CKER_FAMILY_BETA = 1L
CKER_COORDINATE = -1L

npContinuousKernelCode <- function(bws) {
  ckertype <- bws[["ckertype", exact = TRUE]]
  ckerorder <- bws[["ckerorder", exact = TRUE]]

  if (identical(ckertype, "beta"))
    return(CKER_COORDINATE)

  switch(ckertype,
    gaussian = CKER_GAUSS + ckerorder / 2 - 1,
    epanechnikov = CKER_EPAN + ckerorder / 2 - 1,
    uniform = CKER_UNI,
    stop("invalid internal continuous-kernel type", call. = FALSE)
  )
}

npContinuousKernelDescriptorOptions <- function(bws) {
  ckertype <- bws[["ckertype", exact = TRUE]]
  ckerorder <- bws[["ckerorder", exact = TRUE]]

  if (is.null(ckertype) || length(ckertype) != 1L ||
      is.null(ckerorder) || length(ckerorder) != 1L ||
      !is.finite(ckerorder))
    stop("invalid internal continuous-kernel descriptor")

  list(
    continuous.kernel.family = if (identical(ckertype, "beta"))
      CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.kernel.order = as.integer(ckerorder)
  )
}

npConditionalKernelDescriptorOptions <- function(bws) {
  list(
    continuous.x.kernel.family = if (identical(bws[["cxkertype", exact = TRUE]],
                                                "beta"))
      CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.x.kernel.order = as.integer(bws[["cxkerorder", exact = TRUE]]),
    continuous.y.kernel.family = if (identical(bws[["cykertype", exact = TRUE]],
                                                "beta"))
      CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.y.kernel.order = as.integer(bws[["cykerorder", exact = TRUE]]),
    categorical.compress = npStrictLogicalOption(
      "np.categorical.compress", TRUE
    )
  )
}

npConditionalContinuousKernelCode <- function(bws, side = c("x", "y")) {
  side <- match.arg(side)
  type <- bws[[paste0("c", side, "kertype"), exact = TRUE]]
  order <- bws[[paste0("c", side, "kerorder"), exact = TRUE]]

  if (identical(type, "beta"))
    return(CKER_COORDINATE)

  switch(type,
    gaussian = CKER_GAUSS + order / 2 - 1,
    epanechnikov = CKER_EPAN + order / 2 - 1,
    uniform = CKER_UNI,
    stop("invalid internal conditional continuous-kernel type", call. = FALSE)
  )
}

npValidateConditionalBetaBandwidthObject <- function(bws,
                                                      where,
                                                      bandwidth.compute = FALSE,
                                                      allow.automatic.full = FALSE) {
  beta.x <- identical(bws[["cxkertype", exact = TRUE]], "beta")
  beta.y <- identical(bws[["cykertype", exact = TRUE]], "beta")
  has.beta <- beta.x || beta.y
  canonical.single.side <- xor(beta.x, beta.y)
  canonical.manual.fit <- !isTRUE(bandwidth.compute)
  canonical.fit.route <- isTRUE(allow.automatic.full) ||
    canonical.single.side || canonical.manual.fit
  if (!has.beta)
    return(invisible(FALSE))

  npValidateBetaKernelSpecification(
    ckertype = bws[["cxkertype", exact = TRUE]],
    ckerorder = bws[["cxkerorder", exact = TRUE]],
    bwtype = bws[["type", exact = TRUE]],
    ckerbound = bws[["cxkerbound", exact = TRUE]],
    ckerlb = bws[["cxkerlb", exact = TRUE]],
    ckerub = bws[["cxkerub", exact = TRUE]],
    dati = bws[["xdati", exact = TRUE]],
    bw = bws[["xbw", exact = TRUE]],
    bandwidth.compute = bandwidth.compute,
    where = paste(where, "explanatory beta kernel"),
    regtype = bws[["regtype", exact = TRUE]],
    allow.categorical = canonical.fit.route,
    allow.general.lp = canonical.fit.route,
    arg.prefix = "cxker"
  )
  npValidateBetaKernelSpecification(
    ckertype = bws[["cykertype", exact = TRUE]],
    ckerorder = bws[["cykerorder", exact = TRUE]],
    bwtype = bws[["type", exact = TRUE]],
    ckerbound = bws[["cykerbound", exact = TRUE]],
    ckerlb = bws[["cykerlb", exact = TRUE]],
    ckerub = bws[["cykerub", exact = TRUE]],
    dati = bws[["ydati", exact = TRUE]],
    bw = bws[["ybw", exact = TRUE]],
    bandwidth.compute = bandwidth.compute,
    where = paste(where, "dependent beta kernel"),
    allow.categorical = canonical.fit.route,
    arg.prefix = "cyker"
  )
  if (!canonical.fit.route &&
      (bws[["xnuno", exact = TRUE]] + bws[["xnord", exact = TRUE]] +
       bws[["ynuno", exact = TRUE]] + bws[["ynord", exact = TRUE]]) > 0L)
    stop(where, " beta kernels currently require all X and Y variables to be continuous",
         call. = FALSE)

  invisible(TRUE)
}

UKER_AIT = 0
UKER_LR = 1

OKER_WANG = 0
OKER_LR = 1
OKER_NLR = 2
OKER_RLY = 3

##density 
BWM_CVML = 0
BWM_CVLS = 1
BWM_CVML_NP= 2

##distribution
DBWM_CVLS = 0

##regression
BWM_CVAIC = 0
RBWM_CVKS = 3L
RBWM_CVMAE = 4L

.np_reg_bw_method_code <- function(method) {
  switch(method, cv.ls = BWM_CVLS, cv.aic = BWM_CVAIC, cv.mae = RBWM_CVMAE,
         stop("unsupported regression bandwidth selection method", call. = FALSE))
}

REGTYPE_LP0 = 0
REGTYPE_LP = 2
# legacy alias retained for internal/backward compatibility
REGTYPE_GLP = REGTYPE_LP

##conditional density/distribution
CBWM_CVML = 0
CBWM_CVLS = 1
CBWM_CCDF = 3 # Added 7/2/2010 jracine

##conditional distribution
CDBWM_CVLS = 0

##integral operators on kernels
OP_NOOP        = -1
OP_NORMAL      = 0
OP_CONVOLUTION = 1
OP_DERIVATIVE  = 2
OP_INTEGRAL    = 3

ALL_OPERATORS = c(OP_NORMAL, OP_CONVOLUTION, OP_DERIVATIVE, OP_INTEGRAL)
names(ALL_OPERATORS) <- c("normal","convolution", "derivative", "integral")

PERMUTATION_OPERATORS <- c(OP_NOOP, OP_NORMAL, OP_DERIVATIVE, OP_INTEGRAL)
names(PERMUTATION_OPERATORS) <- c("none", "normal", "derivative", "integral")

## useful numerical constants of kernel integrals
int.kernels <- c(0.28209479177387814348, 0.47603496111841936711, 0.62396943688265038571, 0.74785078617543927990,
                 0.26832815729997476357, 0.55901699437494742410, 0.84658823667359826246, 1.1329342579014329689,
                 0.5, NA_real_)

QFAC <- qnorm(.25,lower.tail=FALSE)*2

.np_call_owner_environment <- function(owner, replacement = NULL) {
  if (is.environment(owner) && !identical(owner, emptyenv()) &&
      identical(parent.env(owner), environment(.np_call_owner_environment)))
    return(replacement)
  owner
}

.np_bws_retain_native_training <- function(bws, xdat, ydat, dat, zdat) {
  # Retain values, never the producer's activation or an evaluation grid.
  training <- list()
  if (!missing(dat)) training$dat <- dat
  if (!missing(xdat)) training$xdat <- xdat
  if (!missing(ydat)) training$ydat <- ydat
  if (!missing(zdat) && !is.null(zdat)) training$zdat <- zdat
  if (!is.null(bws[["formula", exact = TRUE]]))
    return(.np_bws_retain_formula_roles(bws, training))
  bws[[".np.native.training"]] <- training
  bws[[".np.formula.training"]] <- NULL
  # A call-less internal child has no user-authored replay. Fabricating one
  # with xdat/ydat symbols would let update.default use unrelated caller data.
  if (!is.null(bws$call)) environment(bws$call) <- NULL
  bws
}

.np_eval_bws_call_arg <- function(bws, arg) {
  training <- bws[[".np.native.training", exact = TRUE]]
  if (!is.null(training) && arg %in% names(training))
    return(training[[arg, exact = TRUE]])

  formula.training <- bws[[".np.formula.training", exact = TRUE]]
  if (!is.null(formula.training)) {
    roles <- .np_bws_formula_roles(bws)
    if (arg %in% names(roles)) {
      frame <- formula.training[["frame", exact = TRUE]]
      if (arg == "ydat" && !inherits(bws, c("conbandwidth", "condbandwidth")))
        return(model.response(frame))
      return(frame[, roles[[arg]], drop = FALSE])
    }
  }

  if (is.null(bws$call))
    stop("bandwidth object does not contain a call component")

  expr <- bws$call[[arg]]
  if (is.null(expr))
    stop(sprintf("bandwidth call does not contain '%s'", arg))

  eval.env <- environment(bws$call)
  if (is.null(eval.env))
    eval.env <- parent.frame()

  if (!is.language(expr))
    return(expr)

  val <- .np_try_eval_in_frames(expr, eval_env = eval.env, search_frames = FALSE)
  if (isTRUE(val$ok))
    return(val$value)

  fallback <- bws[[arg]]
  if (!is.null(fallback))
    return(fallback)

  if (inherits(val$error, "error"))
    stop(conditionMessage(val$error), call. = FALSE)
  stop(sprintf("unable to evaluate '%s' in bandwidth call", arg), call. = FALSE)
}

.np_eval_call_arg <- function(call_obj, arg, caller_env = parent.frame()) {
  if (is.null(call_obj))
    stop("object does not contain a call component")

  expr <- call_obj[[arg]]
  if (is.null(expr))
    stop(sprintf("call does not contain '%s'", arg))

  eval.env <- environment(call_obj)
  if (is.null(eval.env))
    eval.env <- caller_env

  if (!is.language(expr))
    return(expr)

  if (is.symbol(expr)) {
    val <- .np_try_eval_in_frames(expr, eval_env = eval.env, search_frames = FALSE)
    if (isTRUE(val$ok))
      return(val$value)

    if (is.environment(caller_env)) {
      not_found <- .np_missing_binding_sentinel
      sym_val <- get0(as.character(expr), envir = caller_env, inherits = TRUE, ifnotfound = not_found)
      if (!identical(sym_val, not_found))
        return(sym_val)
    }
  }

  val <- .np_try_eval_in_frames(expr, eval_env = eval.env)
  if (isTRUE(val$ok))
    return(val$value)

  if (inherits(val$error, "error"))
    stop(conditionMessage(val$error), call. = FALSE)
  stop(sprintf("unable to evaluate call argument '%s'", arg), call. = FALSE)
}

.np_nn_cache_stats <- function(x) {
  if (is.null(x))
    return(NULL)
  x <- as.numeric(x)
  nms <- c("enabled", "key.length", "visits", "unique", "repeats",
           "raw.evals", "hits", "allocation.failed",
           "objective.enabled", "objective.key.length", "objective.visits",
           "objective.unique", "objective.repeats", "objective.raw.evals",
           "objective.hits", "objective.allocation.failed")
  names(x) <- nms[seq_along(x)]
  x
}

.np_r_nn_cache_new <- function(enabled, key.length = 0L) {
  cache <- new.env(parent = emptyenv(), hash = FALSE)
  cache$enabled <- isTRUE(enabled)
  cache$key.length <- if (isTRUE(cache$enabled)) as.integer(key.length) else 0L
  cache$store <- new.env(parent = emptyenv(), hash = TRUE)
  cache$visits <- 0
  cache$unique <- 0
  cache$repeats <- 0
  cache$raw.evals <- 0
  cache$hits <- 0
  cache$allocation.failed <- 0
  cache
}

.np_r_nn_cache_key <- function(key) {
  paste(as.integer(key), collapse = "\r")
}

.np_r_nn_cache_param_key <- function(doubles = numeric(0), integers = integer(0)) {
  paste(c(sprintf("%.17g", as.double(doubles)), as.integer(integers)), collapse = "\r")
}

.np_r_nn_cache_get_token <- function(cache, token) {
  if (!is.environment(cache) || !isTRUE(cache$enabled))
    return(list(hit = FALSE, token = NULL, value = NULL))
  cache$visits <- cache$visits + 1
  if (exists(token, envir = cache$store, inherits = FALSE)) {
    cache$repeats <- cache$repeats + 1
    cache$hits <- cache$hits + 1
    return(list(
      hit = TRUE,
      token = token,
      value = get(token, envir = cache$store, inherits = FALSE)
    ))
  }
  cache$unique <- cache$unique + 1
  list(hit = FALSE, token = token, value = NULL)
}

.np_r_nn_cache_get <- function(cache, key) {
  .np_r_nn_cache_get_token(cache, .np_r_nn_cache_key(key))
}

.np_r_nn_cache_put <- function(cache, token, value) {
  if (!is.environment(cache) || !isTRUE(cache$enabled) || is.null(token))
    return(invisible(FALSE))
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value))
    return(invisible(FALSE))
  assign(token, as.numeric(value), envir = cache$store)
  cache$raw.evals <- cache$raw.evals + 1
  invisible(TRUE)
}

.np_r_nn_cache_stats <- function(cache) {
  if (!is.environment(cache))
    return(NULL)
  c(
    enabled = if (isTRUE(cache$enabled)) 1 else 0,
    key.length = as.numeric(cache$key.length),
    visits = cache$visits,
    unique = cache$unique,
    repeats = cache$repeats,
    raw.evals = cache$raw.evals,
    hits = cache$hits,
    allocation.failed = cache$allocation.failed
  )
}

.np_r_nn_cache_combine_stats <- function(stats) {
  stats <- Filter(Negate(is.null), stats)
  if (!length(stats))
    return(NULL)
  nms <- c("enabled", "key.length", "visits", "unique", "repeats",
           "raw.evals", "hits", "allocation.failed",
           "objective.enabled", "objective.key.length", "objective.visits",
           "objective.unique", "objective.repeats", "objective.raw.evals",
           "objective.hits", "objective.allocation.failed")
  mat <- do.call(rbind, lapply(stats, function(x) {
    x <- as.numeric(x)
    names(x) <- nms[seq_along(x)]
    x[nms]
  }))
  out <- colSums(mat, na.rm = TRUE)
  out["enabled"] <- as.numeric(any(mat[, "enabled"] > 0))
  out["key.length"] <- if (all(is.na(mat[, "key.length"]))) {
    0
  } else {
    max(mat[, "key.length"], na.rm = TRUE)
  }
  if ("objective.enabled" %in% names(out))
    out["objective.enabled"] <- as.numeric(any(mat[, "objective.enabled"] > 0, na.rm = TRUE))
  if ("objective.key.length" %in% names(out))
    out["objective.key.length"] <- if (all(is.na(mat[, "objective.key.length"]))) {
      0
    } else {
      max(mat[, "objective.key.length"], na.rm = TRUE)
    }
  out
}

.np_objective_exact_cache_key <- function(x) {
  paste(sprintf("%a", as.double(x)), collapse = "\r")
}

.np_objective_exact_cache_new <- function(enabled) {
  cache <- new.env(parent = emptyenv(), hash = FALSE)
  cache$enabled <- isTRUE(enabled)
  cache$store <- new.env(parent = emptyenv(), hash = TRUE)
  cache$visits <- 0
  cache$unique <- 0
  cache$repeats <- 0
  cache$raw.evals <- 0
  cache$hits <- 0
  cache
}

.np_objective_exact_cache_get <- function(cache, x) {
  if (!is.environment(cache) || !isTRUE(cache$enabled))
    return(list(hit = FALSE, token = NULL, value = NULL))
  token <- .np_objective_exact_cache_key(x)
  cache$visits <- cache$visits + 1
  if (exists(token, envir = cache$store, inherits = FALSE)) {
    cache$repeats <- cache$repeats + 1
    cache$hits <- cache$hits + 1
    return(list(
      hit = TRUE,
      token = token,
      value = get(token, envir = cache$store, inherits = FALSE)
    ))
  }
  cache$unique <- cache$unique + 1
  list(hit = FALSE, token = token, value = NULL)
}

.np_objective_exact_cache_put <- function(cache, token, value) {
  if (!is.environment(cache) || !isTRUE(cache$enabled) || is.null(token))
    return(invisible(FALSE))
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value))
    return(invisible(FALSE))
  assign(token, as.numeric(value), envir = cache$store)
  cache$raw.evals <- cache$raw.evals + 1
  invisible(TRUE)
}
