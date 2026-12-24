# Keep the original grid and failure policy. Only the zero-ridge first
# attempt uses the bounded batch. Exceptional cells re-enter the scalar
# owner, including its retry order and exhausted-grid result.
.np_iv_factor_at <- function(grams, grid, identity) {
  d <- dim(grams)
  batch <- is.double(grams) && length(d)==3L && d[1L]==d[2L] &&
    d[1L]>=2L && d[1L]<=16L && isTRUE(grid[1L]==0)
  first <- 0L
  inverse <- NULL
  function(i) {
    if (batch) {
      if (i<first || i-first>=length(inverse)) {
        first <<- i
        inverse <<- .Call(C_np_iv_gram_inverses, grams, i)
      }
      value <- inverse[[i-first+1L]]
      if (!is.null(value)) return(list(inverse=value,ridge=0))
    }
    .np_iv_glp_inverse(grams[,,i],grid,identity)
  }
}
.np_iv_glp_inverse <- function(gram, grid, identity) {
  for (ridge in grid) {
    inverse <- tryCatch(chol2inv(chol(gram + ridge*identity)), error=function(e) NULL)
    if (!is.null(inverse)) return(list(inverse=inverse, ridge=ridge))
  }
  NULL
}

# A raw intercept/slope Gram can lose precision when nearly all kernel mass
# falls on one distant observation. Preserve the selected unregularized fit
# and evaluate its linear response weights in centered coordinates.
.np_iv_glp_sensitive <- function(grams) {
  a <- grams[1L, 1L, ]
  b <- grams[1L, 2L, ]
  c <- grams[2L, 2L, ]
  scale <- pmax(abs(a), abs(b), abs(c))
  usable <- is.finite(scale) & scale > 0
  scale[!usable] <- 1
  a <- a / scale
  b <- b / scale
  c <- c / scale
  which(usable & a > 0 & c > 0 &
          a * c - b * b <= sqrt(.Machine$double.eps) * (a + c)^2)
}

.np_iv_glp_centered_row <- function(x, at, kernel) {
  if (any(!is.finite(kernel)) || any(kernel < 0)) return(NULL)
  mass <- max(kernel)
  if (mass < .Machine$double.xmin) return(NULL)
  kernel <- kernel / mass
  w <- kernel / sum(kernel)
  origin <- x[which.max(w)]
  dx <- x - origin
  # Unitless offsets avoid squaring a very small or very large unit.
  span <- max(abs(dx[w > 0]))
  if (!is.finite(span) || span == 0) return(NULL)
  dx[w == 0] <- 0
  dx <- dx / span
  mu <- sum(w * dx)
  centered <- dx - mu
  variance <- sum(w * centered^2)
  if (!is.finite(variance) || variance < .Machine$double.xmin) return(NULL)
  slope <- w * centered / variance
  level <- w + ((at - origin) / span - mu) * slope
  slope <- slope / span
  if (!all(is.finite(level)) || !all(is.finite(slope))) return(NULL)
  list(level = level, slope = slope)
}

# Replace only successfully resolved zero-ridge rows. The same kernel-weight
# units and scalar moment row define the fitted curve, CV and AIC leverage.
.np_iv_glp_repair_fit <- function(fit, ridge, grams, x, ex, y, h, kernel,
                                 slope = NULL, leverage = NULL, loo = FALSE) {
  sites <- .np_iv_glp_sensitive(grams)
  sites <- sites[ridge[sites] == 0]
  changed <- FALSE
  if (length(sites)) {
    n <- nrow(x)
    size <- max(1L, min(64L, floor(262144 / n)))
    for (first in seq.int(1L, length(sites), by = size)) {
      ix <- sites[first:min(length(sites), first + size - 1L)]
      weights <- do.call(npksum, c(list(txdat = x, exdat = ex[ix, , drop = FALSE],
        bws = h, return.kernel.weights = TRUE,
        .np.internal.bandwidth.divide.weights = kernel$bandwidth.divide), kernel))$kw
      weights <- matrix(weights, nrow = n)
      if (loo) weights[cbind(ix, seq_along(ix))] <- 0
      for (j in seq_along(ix)) {
        i <- ix[j]
        row <- .np_iv_glp_centered_row(x[[1L]], ex[[1L]][i], weights[, j])
        if (is.null(row)) next
        changed <- TRUE
        fit[i] <- sum(row$level * y)
        if (!is.null(slope)) slope[i] <- sum(row$slope * y)
        if (!is.null(leverage)) leverage[i] <- row$level[i]
      }
    }
  }
  list(fit = fit, slope = slope, leverage = leverage, changed = changed)
}

# The centered identity needs precisely the intercept and one linear
# term. Determine it from the fitted design, independently of spelling.
.np_iv_glp_centerable <- function(x, W, dots, order = 0L) {
  # Deleting a donor from fixed-bandwidth kernel rows is literal LOO.
  # Adaptive weights and signed higher-order kernels keep their own owner.
  ncol(W) == 2L && ncol(x) == 1L && is.numeric(x[[1L]]) && order <= 1L &&
    (is.null(dots[["bwtype"]]) || identical(dots[["bwtype"]], "fixed")) &&
    (is.null(dots[["ckerorder"]]) || isTRUE(dots[["ckerorder"]] == 2L))
}

.np_iv_kernel_activity <- function(total, expr) {
  if (total < 1L || !.np_progress_iv_active() ||
      !isTRUE(.np_progress_enabled(domain = "bandwidth")) ||
      isTRUE(.np_progress_runtime$iv_kernel_activity))
    return(force(expr))

  previous <- .np_progress_runtime$fit_forward
  previous.active <- .np_progress_runtime$iv_kernel_activity
  on.exit({
    .np_progress_runtime$fit_forward <- previous
    .np_progress_runtime$iv_kernel_activity <- previous.active
  }, add = TRUE)
  .np_progress_runtime$iv_kernel_activity <- TRUE
  # Report kernel activity on the IV owner's line, without advancing its
  # outer iteration or changing the numerical call and MPI owner below.
  .np_progress_runtime$fit_forward <- function() .np_progress_iv_activity_step()
  .np_with_compiled_fit_progress(
    label = .np_progress_iv_title(), total = total, expr = expr
  )
}

## This functions accepts the following arguments:

## y: univariate outcome
## z: endogenous predictors
## w: instruments
## x: exogenous predictors

## zeval: optional evaluation data for the endogenous predictors
## xeval: optional evaluation data for the exogenous predictors

## alpha.min: minimum value when conducting 1-dimensional search for
##            optimal Tikhonov regularization parameter alpha

## alpha.max: maximum value when conducting 1-dimensional search for
##            optimal Tikhonov regularization parameter alpha

## regtype: local linear by default. Use degree with local polynomial fits.

## This function returns a list with at least the following elements:

## phi: the IV estimator of phi(z)
## convergence: a character string indicating whether/why iteration terminated

npregiv <- function(y, ...) {
  .np_profile_enabled()
  .np_iv_reject_retired(...names())
  .np_iv_reject_p(...names())
  if ("bws" %in% ...names() && (missing(y) || !inherits(y, "formula"))) {
    if (anyDuplicated(...names())) stop("duplicate IV tuning or replay argument")
    args <- list(...)
    tuning <- args[["bws"]]
    args[["bws"]] <- NULL
    if (missing(y)) return(.np_iv_refit(tuning, "npregiv", args = args, call = match.call()))
    return(.np_iv_refit(tuning, "npregiv", y, args, match.call()))
  }
  .np_iv_native_data_preflight(substitute(y), substitute(list(...))[-1L], parent.frame())
  UseMethod("npregiv")
}

# Retain only realized paths and bounded initial capacity. Subassignment
# remains local to the fitter so unchanged histories are not copied.
.np_iv_history_extend <- function(path, limit) {
  extra <- min(ncol(path), limit - ncol(path))
  cbind(path, matrix(NA_real_, nrow(path), extra))
}

.npregiv_select_stop_index <- function(norm.stop) {
  if(!length(norm.stop))
    stop("norm.stop must contain at least one value", call.=FALSE)

  monotone.failure <- is.monotone.increasing(norm.stop)
  norm.value <- norm.stop/seq_along(norm.stop)
  criterion <- if(monotone.failure) norm.value else norm.stop

  first.candidate <- 1L
  while(first.candidate < length(criterion) &&
        criterion[first.candidate + 1L] > criterion[first.candidate]) {
    first.candidate <- first.candidate + 1L
  }

  candidates <- seq.int(first.candidate, length(criterion))
  selected <- candidates[which.min(criterion[candidates])]

  list(index=as.integer(selected),
       monotone.failure=monotone.failure,
       norm.value=norm.value)
}

.np_iv_partial_orders <- function(dimension, derivative) {
  if(length(dimension) != 1L || !is.numeric(dimension) || is.na(dimension) ||
     dimension != as.integer(dimension) || dimension < 1L)
    stop("dimension must be one positive integer", call.=FALSE)
  if(length(derivative) != 1L || !is.numeric(derivative) ||
     is.na(derivative) || derivative != as.integer(derivative) ||
     derivative < 1L)
    stop("derivative must be one positive integer", call.=FALSE)
  diag(as.integer(derivative), nrow=as.integer(dimension),
       ncol=as.integer(dimension))
}

npregiv.default <- function(y,
                    z,
                    w,
                    x=NULL,
                    zeval=NULL,
                    xeval=NULL,
                    alpha=NULL,
                    bw=NULL,
                    constant=NULL,
                    iterate.max=NULL,
                    method=c("landweber-fridman","tikhonov"),
                    nmulti=NULL,
                    optim.abstol=.Machine$double.eps,
                    optim.maxattempts = 10,
                    optim.maxit=500,
                    optim.method=c("Nelder-Mead", "BFGS", "CG"),
                    optim.reltol=sqrt(.Machine$double.eps),
                    random.seed=42,
                    return.weights.phi=FALSE,
                    return.weights.phi.deriv.1=FALSE,
                    return.weights.phi.deriv.2=FALSE,
                    smooth.residuals=TRUE,
                    start.from=c("Eyz","EEywz"),
                    starting.values=NULL,
                    regtype=c("ll","lc","lp"),
                    degree=NULL,
                    nomad=FALSE,
                    ..., se=FALSE,
                    regularization=c("adaptive","rule-of-thumb")) {
  .np_iv_reject_p(c(names(sys.call()), ...names()))
  if (!missing(se)) se <- npValidateScalarLogical(se, "se")
  .np_reject_native_data(substitute(list(...))[-1L])

  .npRmpi_require_active_slave_pool(where = "npregiv()")
  if (!is.null(bw)) .np_iv_require_fixed_bandwidth(...)
  if (.npRmpi_autodispatch_active()) {
    dispatch.call <- match.call()
    dispatch.call[[1L]] <- quote(npregiv)
    return(.npRmpi_autodispatch_call(dispatch.call, parent.frame(), owner.name = "npregiv.default"))
  }

  .np_iv_reject_retired(...names())
  cl <- match.call()
  cl[[1L]] <- quote(npregiv)
  supplied <- setdiff(names(match.call(expand.dots=FALSE))[-1L],"...")
  .np_iv_ad_call("npregiv",cl,mget(supplied,envir=environment(),inherits=FALSE),list(...))
}

.np_iv_original_level <- function(y,
                    z,
                    w,
                    x=NULL,
                    zeval=NULL,
                    xeval=NULL,
                    alpha=NULL,
                    alpha.iter=NULL,
                    alpha.max=1.0e-01,
                    alpha.min=1.0e-10,
                    alpha.tol=.Machine$double.eps^0.25,
                    bw=NULL,
                    constant=0.5,
                    iterate.diff.tol=1.0e-08,
                    iterate.max=1000,
                    iterate.Tikhonov=TRUE,
                    iterate.Tikhonov.num=1,
                    method=c("Landweber-Fridman","Tikhonov"),
                    nmulti=NULL,
                    optim.abstol=.Machine$double.eps,
                    optim.maxattempts = 10,
                    optim.maxit=500,
                    optim.method=c("Nelder-Mead", "BFGS", "CG"),
                    optim.reltol=sqrt(.Machine$double.eps),
                    penalize.iteration=TRUE,
                    random.seed=42,
                    return.weights.phi=FALSE,
                    return.weights.phi.deriv.1=FALSE,
                    return.weights.phi.deriv.2=FALSE,
                    smooth.residuals=TRUE,
                    start.from=c("Eyz","EEywz"),
                    starting.values=NULL,
                    stop.on.increase=TRUE,
                    regtype=c("ll","lc","lp"),
                    degree=NULL,
                    nomad=FALSE,
                    ..., se=FALSE, .iv.calibrate=FALSE,
                    basis=NULL, bernstein.basis=NULL) {
  .np_iv_reject_p(c(names(sys.call()), ...names()))
  if (!missing(se)) se <- npValidateScalarLogical(se, "se")
  .np_reject_native_data(substitute(list(...))[-1L])

  .npRmpi_require_active_slave_pool(where = "npregiv()")
  if (!.iv.calibrate) .np_iv_require_fixed_bandwidth(...)

  ptm.start <- proc.time()
  cl <- match.call()
  cl[[1L]] <- quote(npregiv)
  if(any(c("data", "newdata", "subset", "na.action") %in% names(cl)))
    stop("data, newdata, subset, and na.action require the formula interface",
         call. = FALSE)
  lp.controls <- list()
  if (!is.null(basis)) lp.controls$basis <- npValidateLpBasis("lp",basis)
  if (!is.null(bernstein.basis))
    lp.controls$bernstein.basis <- npValidateScalarLogical(bernstein.basis,"bernstein.basis")
  design <- .np_iv_design_cache(lp.controls)
  calibration <- .np_iv_calibration_cache()
  mapped <- if (.iv.calibrate) .np_iv_degree_map(degree,z,w,x,basis)
  smoothing.spec <- .np_iv_resolve_npregiv_smoothing(
    regtype = if (missing(regtype)) NULL else regtype,
    degree = if (is.null(mapped)) degree else max(0L,mapped$z),
    nomad = nomad
  )
  p <- smoothing.spec$effective$degree
  smoothing.spec <- .np_iv_degree_spec(smoothing.spec,mapped,lp.controls)
  iterate.Tikhonov <- .np_iv_validate_flag(iterate.Tikhonov, "iterate.Tikhonov")
  penalize.iteration <- .np_iv_validate_flag(penalize.iteration, "penalize.iteration")
  return.weights.phi <- .np_iv_validate_flag(return.weights.phi, "return.weights.phi")
  return.weights.phi.deriv.1 <- .np_iv_validate_flag(
    return.weights.phi.deriv.1, "return.weights.phi.deriv.1")
  return.weights.phi.deriv.2 <- .np_iv_validate_flag(
    return.weights.phi.deriv.2, "return.weights.phi.deriv.2")
  smooth.residuals <- .np_iv_validate_flag(smooth.residuals, "smooth.residuals")
  stop.on.increase <- .np_iv_validate_flag(stop.on.increase, "stop.on.increase")
  constant <- .np_iv_validate_number(constant, "constant", 0, 1, TRUE, TRUE)
  iterate.diff.tol <- .np_iv_validate_number(
    iterate.diff.tol, "iterate.diff.tol", 0)
  iterate.max <- .np_iv_validate_integer(iterate.max, "iterate.max", 2)
  iterate.Tikhonov.num <- .np_iv_validate_integer(
    iterate.Tikhonov.num, "iterate.Tikhonov.num", 1)
  p <- .np_iv_validate_integer(p, "p", 0)
  random.seed <- .np_iv_validate_integer(random.seed, "random.seed", 0)
  alpha.min <- .np_iv_validate_number(alpha.min, "alpha.min", 0, Inf, TRUE)
  alpha.max <- .np_iv_validate_number(alpha.max, "alpha.max", 0, Inf, TRUE)
  alpha.tol <- .np_iv_validate_number(alpha.tol, "alpha.tol", 0, Inf, TRUE)
  if (alpha.min >= alpha.max)
    stop("alpha.min must be less than alpha.max", call. = FALSE)
  if (!is.null(alpha))
    alpha <- .np_iv_validate_number(alpha, "alpha", 0, Inf, TRUE)
  if (!is.null(alpha.iter))
    alpha.iter <- .np_iv_validate_number(alpha.iter, "alpha.iter", 0, Inf, TRUE)
  optim.abstol <- .np_iv_validate_number(optim.abstol, "optim.abstol", 0)
  optim.reltol <- .np_iv_validate_number(optim.reltol, "optim.reltol", 0)
  optim.maxattempts <- .np_iv_validate_integer(
    optim.maxattempts, "optim.maxattempts", 0)
  optim.maxit <- .np_iv_validate_integer(optim.maxit, "optim.maxit", 1)
  trainiseval <- is.null(zeval)
  if(!is.null(nmulti)) nmulti <- npValidateNmulti(nmulti)

  ## This function was constructed initially by Samuele Centorrino
  ## <samuele.centorrino@univ-tlse1.fr> to reproduce illustrations in
  ## the following papers:

  ## A) Econometrica (2011), Volume 79, pp. 1541-1565
  ## "Nonparametric Instrumental Regression"
  ## S. Darolles, Y. Fan, J.P. Florens, E. Renault

  ## B) Econometrics Journal (2010), volume 13, pp. S1-S27. doi:
  ## 10.1111/j.1368-423X.2010.00314.x

  ## "The practice of non-parametric estimation by solving inverse
  ## problems: the example of transformation models"

  ## FREDERIQUE FEVE AND JEAN-PIERRE FLORENS
  ## IDEI and Toulouse School of Economics, Universite de Toulouse
  ## Capitole 21 alle de de Brienne, 31000 Toulouse, France. E-mails:
  ## feve@cict.fr, florens@cict.fr

  ## It was modified by Jeffrey S. Racine <racinej@mcmaster.ca> and all
  ## errors remain my responsibility. I am indebted to Samuele and the
  ## Toulouse School of Economics for their generous hospitality.

  ## First we require two functions, the first that conducts Regularized
  ## Tikhonov Regression' (aka Ridge Regression)

  ## This function conducts regularized Tikhonov regression which
  ## corresponds to (3.9) in Feve & Florens (2010).

  ## This function accepts as arguments

  ## alpha: penalty
  ## CZ:    row-normalized kernel weights for the `independent' variable
  ## CY:    row-normalized kernel weights for the `dependent' variable
  ## Cr:    row-normalized kernel weights for the `instrument/endogenous' variable (see NOTE below)
  ## r:     vector of conditional expectations (z can be E(Z|z) - see NOTE below)

  ## NOTE: for Cr, in the transformation model case treated in Feve &
  ## Florens (2010) this maps Z onto the Y space. In the IV case
  ## (Darrolles, Fan, Florens & Renault (2011, forthcoming Econometrica)
  ## it maps W (the instrument) onto the space of the endogenous
  ## regressor Z.

  ## NOTE: for r, in the transformation model it will be equivalent to
  ## the vector of exogenous covariates, and in the endogenous case r is
  ## the conditional mean of y given the instrument W.

  ## This function returns TBA (need better error checking!)

  ## phi:   the vector of estimated values for the unknown function at the evaluation points

  tikh <- function(alpha,CZ,CY,Cr.r,cholesky=FALSE){
      if(cholesky) {
          return(chol2inv(chol(diag(alpha, nrow(CY)) + CY%*%CZ)) %*% Cr.r)
      } else {
          return(solve(diag(alpha, nrow(CY)) + CY%*%CZ, Cr.r))
      }
  }

  # One solution per ordered stage pair, penalty and response. Keep the
  # initial reversed product and its separately fitted RHS in tikh().
  tikh.solution <- function(alpha, CZ, CY, r) {
    solve(diag(alpha, nrow(CY)) + CZ %*% CY, r)
  }

  ## This function applies the iterated Tikhonov approach which
  ## corresponds to (3.10) in Feve & Florens (2010).

  ## This function accepts as arguments

  ## alpha: penalty
  ## CZ:    row-normalized kernel weights for the `independent' variable
  ## CY:    row-normalized kernel weights for the `dependent' variable
  ## Cr:    row-normalized kernel weights for the `instrument/endogenous' variable (see NOTE below)
  ## r:     vector of conditional expectations (z can be E(Z|z) - see NOTE below)

  ## NOTE: for Cr, in the transformation model case treated in Feve &
  ## Florens (2010) this maps Z onto the Y space. In the IV case
  ## (Darrolles, Fan, Florens & Renault (2011, forthcoming Econometrica)
  ## it maps W (the instrument) onto the space of the endogenous
  ## regressor Z.

  ## NOTE: for r, in the transformation model it will be equivalent to
  ## the vector of exogenous covariates, and in the endogenous case r is
  ## the conditional mean of y given the instrument W.

  ## This function returns TBA (need better error checking!)

  ## phi:   the vector of estimated values for the unknown function at the evaluation points

  ## SSalpha: (scalar) value of the sum of square residuals criterion
  ## which is a function of alpha (see (3.10) of Feve & Florens (2010)

  # Fix the ordered product for one scalar minimization. Only the shift
  # changes. Preserve the order of the two inverse applications.
  criterion <- function(forward, backward) {
    product <- backward %*% forward
    positions <- seq.int(1, length(product), by=nrow(product)+1)
    diagonal <- product[positions]
    function(alpha, CZ, CY, Cr.r, r) {
      M <- product
      M[positions] <- diagonal + alpha
      inverse <- solve(M)
      x <- inverse %*% Cr.r
      phi <- x + alpha * inverse %*% x
      sum((CZ %*% phi - r)^2) / NZD(alpha)
    }
  }

  ## This function returns the weight matrix for a local polynomial,
  ## and was rewritten 14/1/15 in Toulouse while visiting JP. It
  ## supports mixed data types. Basic error checking is
  ## undertaken. deriv = 0, strips off weights for mean, = p partials
  ## up to order 2. No cross-partials in this one. Basically useful
  ## for univariate case when deriv > 0 though could be refined - the
  ## old function was slower but had more capability (that basically
  ## went unused).

  ## Update - from ?npksum, "The option permutation.operator= can be
  ## used to `mix and match' operator strings to create a `hybrid'
  ## kernel, in addition to the kernel sum with no operators applied,
  ## one for each continuous dimension in the data. For example, for a
  ## two-dimensional data frame of numeric datatypes,
  ## permutation.operator=c("derivative") will return the usual kernel
  ## sum as if operator = c("normal","normal") in the ksum member, and
  ## in the p.ksum member, it will return kernel sums for operator =
  ## c("derivative","normal"), and operator =
  ## c("normal","derivative"). This makes the computation of gradients
  ## much easier."

  ## So, the upshot is that I could, for the multivariate case, add
  ## the derivative stuff.

  Kmat.lp <- .np_iv_tikh_rows
  # Historical weight fields remain readable on weak designs. They are
  # explicitly identified when the fit has no numerically reliable hat.
  legacy.weights.warned <- FALSE
  response.weights <- function(...) {
    tryCatch(.np_iv_glp_weights(...), npiv_unresolved_weights = function(e) {
      if (!legacy.weights.warned) {
        warning(conditionMessage(e), "; the historical IV weight fields on this fit ",
                "are unreliable for response tilts", call.=FALSE)
        legacy.weights.warned <<- TRUE
      }
      .np_iv_tikh_rows(...)
    })
  }

  Kmat.lp.partials <- function(deriv,
                               mydata.train,
                               mydata.eval=NULL,
                               ...) {
    training <- as.data.frame(mydata.train)
    numeric.columns <- vapply(seq_len(ncol(training)),
                              function(i) is.numeric(training[,i]),
                              logical(1))
    partials <- lapply(seq_len(sum(numeric.columns)), function(variable) {
      Kmat.lp(deriv=deriv,
              deriv.index=variable,
              mydata.train=mydata.train,
              mydata.eval=mydata.eval,
              ...)
    })
    if(length(partials) > 1L)
      names(partials) <- names(training)[numeric.columns]
    partials
  }

  tikh.partial.values <- function(partials, solution) {
    if (!length(partials)) return(NULL)
    m <- if (matrix.free) partials[[1L]]$m else nrow(partials[[1L]])
    values <- vapply(partials, function(CY.eval) {
      if (matrix.free) return(as.vector(.np_iv_mf_apply(CY.eval,solution)))
      as.vector(CY.eval %*% solution)
    }, numeric(m))
    values <- matrix(values, nrow=m, ncol=length(partials))
    if(length(partials) > 1L) colnames(values) <- names(partials)
    values
  }

  tikh.partial.weights <- function(partials, inverse.operator, response.map) {
    weights <- lapply(partials, function(partial) {
      if (matrix.free) return(.np_iv_mf_weights(partial,inverse.operator,response.map))
      partial%*%inverse.operator%*%response.map
    })
    if(length(weights) == 1L) weights[[1L]] else weights
  }

  glpreg <- function(tydat=NULL,
                     txdat=NULL,
                     exdat=NULL,
                     bws=NULL,
                     degree=NULL,
                     leave.one.out=FALSE,
                     deriv=1,
                     bandwidth.divide=TRUE,
                     ukertype="liracine",
                     okertype="liracine",
                     # Bandwidth search owns these controls. Keep them out of kernel sums.
                     bwmethod, debug, bw.init,
                     ...) {

    ## Don't think this error checking is robust

    if(is.null(tydat)) stop("Error: You must provide y data")
    if(is.null(txdat)) stop("Error: You must provide X data")
    if(is.null(bws)) stop("Error: You must provide a bandwidth object")
    if(is.null(degree) || any(degree < 0)) stop(paste("Error: degree vector must contain non-negative integers\ndegree is (", degree, ")\n",sep=""))
    if(is.null(mapped) && p>0 && (any(deriv < 0) || any(deriv > degree)))
      stop("deriv must lie between 0 and degree")

    miss.ex = missing(exdat)
    if (ranked && miss.ex && !leave.one.out)
      return(list(mean=projection$mean(txdat,tydat,bws)))

    if (miss.ex){
      exdat <- txdat
    }

    txdat <- as.data.frame(txdat)
    exdat <- as.data.frame(exdat)

    txdat.numeric <- vapply(seq_len(ncol(txdat)),
                            function(i) is.numeric(txdat[,i]),
                            logical(1))
    num.numeric <- sum(txdat.numeric)

    maxPenalty <- sqrt(.Machine$double.xmax)

    n.train <- nrow(txdat)
    n.eval <- nrow(exdat)

    ## Check whether it appears that training and evaluation data are
    ## conformable

    if(ncol(txdat)!=ncol(exdat))
      stop("Error: training and evaluation data have unequal number of columns\n")

    if(all(degree == 0)) {

      ## Local constant using only one call to npksum

      if(leave.one.out == TRUE) {

        ## exdat not supported with leave.one.out, but this is only used
        ## for cross-validation hence no exdat

        tww <- .np_iv_kernel_activity(NROW(txdat), npksum(txdat = txdat,
                      weights = as.matrix(data.frame(1,tydat)),
                      tydat = rep(1,length(tydat)),
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      leave.one.out = leave.one.out,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

      } else {

        tww <- .np_iv_kernel_activity(max(NROW(txdat), NROW(exdat)), npksum(txdat = txdat,
                      exdat = exdat,
                      weights = as.matrix(data.frame(1,tydat)),
                      tydat = rep(1,length(tydat)),
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      leave.one.out = leave.one.out,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum
      }

      ## Note that as bandwidth approaches zero the local constant
      ## estimator undersmooths and approaches each sample realization,
      ## so use the convention that when the sum of the kernel weights
      ## equals 0, return y. This is unique to this code.

      mhat <- tww[2,]/NZD(tww[1,])

      grad <- matrix(numeric(), nrow=n.eval, ncol=0L)
      if (num.numeric && is.null(mapped)) {
        grad <- gradients(.npreg_complete(tydat=tydat,
                                txdat=txdat,
                                exdat = exdat,
                                bws = bws,
                                ukertype=ukertype,
                                okertype=okertype,
                                gradients=TRUE,
                                ...))
        grad <- matrix(as.numeric(grad), nrow=n.eval, ncol=num.numeric)
      }
      if(num.numeric > 1L && is.null(mapped)) colnames(grad) <- names(txdat)[txdat.numeric]

      return(list(mean = mhat,
                  grad = grad))

    } else {

      W <- design(xdat=txdat,
                       degree=degree)

      W.eval <- design(xdat=txdat,
                            exdat=exdat,
                            degree=degree)

      partial.orders <- .np_iv_partial_orders(num.numeric, deriv)
      W.eval.deriv <- lapply(seq_len(num.numeric), function(variable) {
        if (!is.null(mapped) && deriv > degree[variable])
          return(matrix(0,n.eval,ncol(W)))
        design(xdat=txdat,
             exdat=exdat,
             degree=degree,
             gradient.vec=partial.orders[,variable])
      })

      ## Local polynomial via smooth coefficient formulation and one
      ## call to npksum

      if(leave.one.out == TRUE) {

        ## exdat not supported with leave.one.out, but this is only used
        ## for cross-validation hence no exdat

        tww <- .np_iv_kernel_activity(NROW(txdat), npksum(txdat = txdat,
                      tydat = as.matrix(cbind(tydat,W)),
                      weights = W,
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      leave.one.out = leave.one.out,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

      } else {

        tww <- .np_iv_kernel_activity(max(NROW(txdat), NROW(exdat)), npksum(txdat = txdat,
                      exdat = exdat,
                      tydat = as.matrix(cbind(tydat,W)),
                      weights = W,
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      leave.one.out = leave.one.out,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

      }

      tww.array <- array(tww, dim=c(ncol(W),ncol(W)+1,n.eval))
      tyw <- matrix(tww.array[,1,,drop=FALSE],
                    nrow=ncol(W), ncol=n.eval)
      tww <- tww.array[,-1,,drop=FALSE]

      nc <- ncol(W)
      I.nc <- diag(nc)
      coef.mat <- matrix(0, nc, n.eval)
      ridge.grid <- npRidgeSequenceAdditive(n.train=NROW(txdat), cap=1.0)
      ridge <- numeric(n.eval)
      polish <- if (.iv.calibrate && !ranked && identical(txdat,exdat) && deriv==1L)
        calibration(txdat,W,list(bandwidth.divide=bandwidth.divide,
          ukertype=ukertype,okertype=okertype,...))
      if (!is.null(polish)) refine <- logical(n.eval)
      ridge.lc.mean <- tyw[1,] / NZD(as.numeric(tww[1,1,]))
      factor.at <- .np_iv_factor_at(tww,ridge.grid,I.nc)
for (i in seq_len(n.eval)) {
        factor <- factor.at(i)
        if (is.null(factor))
          stop("IV local polynomial exhausted its ridge sequence at evaluation row ", i)
        ridge[i] <- factor$ridge
        if (!is.null(polish) && !factor$ridge)
          refine[i] <- max(abs(tww[,,i])) * max(abs(factor$inverse)) >=
            1/sqrt(.Machine$double.eps)
        coef.mat[,i] <- factor$inverse %*% tyw[,i]
      }

      ridge.alpha <- pmin(1.0, ridge)
      mhat <- sapply(seq_len(n.eval), function(i) {
        (1 - ridge.alpha[i]) * W.eval[i,, drop = FALSE] %*% coef.mat[,i] +
          ridge.alpha[i] * ridge.lc.mean[i]
      })

      # A single non-intercept term gives a one-product derivative.
      # Use the fitted derivative basis, including its scaling.
      grad <- if (num.numeric == 1L && nc == 2L) {
        W.eval.deriv[[1L]][, 2L] * coef.mat[2L, ]
      } else {
        vapply(seq_len(num.numeric), function(variable) {
          vapply(seq_len(n.eval), function(i) {
            W.eval.deriv[[variable]][i,-1,drop=FALSE] %*% coef.mat[-1,i]
          }, numeric(1))
        }, numeric(n.eval))
      }
      grad <- matrix(grad, nrow=n.eval, ncol=num.numeric)
      if(num.numeric > 1L) colnames(grad) <- names(txdat)[txdat.numeric]

      if (deriv == 1L && .np_iv_glp_centerable(txdat, W, list(...), deriv)) {
        updated <- .np_iv_glp_repair_fit(mhat, ridge, tww, txdat, exdat, tydat, bws,
          list(bandwidth.divide = bandwidth.divide, ukertype = ukertype,
               okertype = okertype, ...), slope = grad, loo = leave.one.out)
        mhat <- updated$fit
        grad <- updated$slope
      } else if (!is.null(polish) && any(refine)) {
        # Only means enter the subsequent bandwidth objectives.
        mhat[refine] <- polish(bws,tydat,which(refine),loo=leave.one.out)$fit
      }

      return(list(mean = mhat,
                  grad = grad))

    }

  }

  minimand.cv.ls <- function(bws=NULL,
                             ydat=NULL,
                             xdat=NULL,
                             degree=NULL,
                             W=NULL,
                             bandwidth.divide=TRUE,
                             ukertype="liracine",
                             okertype="liracine",
                             ..., polish=NULL) {

    if (ranked) return(.np_iv_rank_cv(xdat,ydat,bws,p,"cv.ls",projection$cv))

    ## Don't think this error checking is robust

    if(is.null(ydat)) stop("Error: You must provide y data")
    if(is.null(xdat)) stop("Error: You must provide X data")
    if(is.null(W)) stop("Error: You must provide a weighting matrix W")
    if(is.null(bws)) stop("Error: You must provide a bandwidth object")
    if(is.null(degree) || any(degree < 0)) stop(paste("Error: degree vector must contain non-negative integers\ndegree is (", degree, ")\n",sep=""))

    xdat <- as.data.frame(xdat)

    n <- length(ydat)

    maxPenalty <- sqrt(.Machine$double.xmax)

    if(any(bws<=0)) {

      return(maxPenalty)

    } else {

      if(all(degree == 0)) {

        ## Local constant via one call to npksum

        tww <- .np_iv_kernel_activity(NROW(xdat), npksum(txdat = xdat,
                      weights = as.matrix(data.frame(1,ydat)),
                      tydat = rep(1,n),
                      bws = bws,
                      leave.one.out = TRUE,
                      bandwidth.divide=bandwidth.divide,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

        mean.loo <- tww[2,]/NZD(tww[1,])

        if (!any(is.nan(mean.loo)) && !any(mean.loo == maxPenalty)){
          fv <- mean((ydat-mean.loo)^2)
        } else {
          fv <- maxPenalty
        }

        return(if (is.finite(fv)) fv else maxPenalty)

      } else {

        ## Generalized local polynomial via smooth coefficient
        ## formulation and one call to npksum

        tww <- .np_iv_kernel_activity(NROW(xdat), npksum(txdat = xdat,
                      tydat = as.matrix(cbind(ydat,W)),
                      weights = W,
                      bws = bws,
                      leave.one.out = TRUE,
                      bandwidth.divide=bandwidth.divide,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

        tyw <- matrix(tww[,1,,drop=FALSE], nrow=ncol(W), ncol=n)
        tww <- tww[,-1,,drop=FALSE]

        centerable <- .np_iv_glp_centerable(xdat, W, list(...))
        if (centerable) ridge.used <- numeric(n)
        if (!is.null(polish)) refine <- logical(n)
        ridge.grid <- npRidgeSequenceAdditive(n.train=n, cap=1.0)
        I.nc <- diag(ncol(W))
        mean.loo <- numeric(n)
        factor.at <- .np_iv_factor_at(tww,ridge.grid,I.nc)
for (i in seq_len(n)) {
          factor <- factor.at(i)
          if (is.null(factor)) return(maxPenalty)
          if (centerable) ridge.used[i] <- factor$ridge
          if (!is.null(polish) && !factor$ridge)
            refine[i] <- max(abs(tww[,,i])) * max(abs(factor$inverse)) >=
              1/sqrt(.Machine$double.eps)
          mean.i <- W[i,,drop=FALSE] %*% (factor$inverse %*% tyw[,i])
          alpha.i <- min(1, factor$ridge)
          mean.loo[i] <- (1-alpha.i)*mean.i + alpha.i*tyw[1,i]/NZD(tww[1,1,i])
        }

        if (centerable) {
          updated <- .np_iv_glp_repair_fit(mean.loo, ridge.used, tww, xdat, xdat, ydat, bws,
            list(bandwidth.divide = bandwidth.divide, ukertype = ukertype,
                 okertype = okertype, ...), loo = TRUE)
          mean.loo <- updated$fit
        } else if (!is.null(polish) && any(refine)) {
          mean.loo[refine] <- polish(bws,ydat,which(refine),loo=TRUE)$fit
        }

        if (!any(is.nan(mean.loo)) && !any(mean.loo == maxPenalty)){
          fv <- mean((ydat-mean.loo)^2)
        } else {
          fv <- maxPenalty
        }

        return(if (is.finite(fv)) fv else maxPenalty)

      }

    }

  }

  minimand.cv.aic <- function(bws=NULL,
                              ydat=NULL,
                              xdat=NULL,
                              degree=NULL,
                              W=NULL,
                              bandwidth.divide=TRUE,
                              ukertype="liracine",
                              okertype="liracine",
                              ..., polish=NULL) {

    if (ranked) return(.np_iv_rank_cv(xdat,ydat,bws,p,"cv.aic",projection$cv))

    ## Don't think this error checking is robust

    if(is.null(ydat)) stop("Error: You must provide y data")
    if(is.null(xdat)) stop("Error: You must provide X data")
    if(!all(degree==0)) if(is.null(W)) stop("Error: You must provide a weighting matrix W")
    if(is.null(bws)) stop("Error: You must provide a bandwidth object")
    if(is.null(degree) || any(degree < 0)) stop(paste("Error: degree vector must contain non-negative integers\ndegree is (", degree, ")\n",sep=""))

    xdat <- as.data.frame(xdat)

    n <- length(ydat)

    maxPenalty <- sqrt(.Machine$double.xmax)

    if(any(bws<=0)) {

      return(maxPenalty)

    } else {

      ## This computes the kernel function when i=j (i.e., K(0))

      kernel.i.eq.j <- .np_iv_kernel_activity(NROW(xdat[1,]), npksum(txdat = xdat[1,],
                              weights = as.matrix(data.frame(1,ydat)[1,]),
                              tydat = 1,
                              bws = bws,
                              bandwidth.divide=bandwidth.divide,
                              ukertype=ukertype,
                              okertype=okertype,
                              ...))$ksum[1,1]

      if(all(degree == 0)) {

        ## Local constant via one call to npksum

        tww <- .np_iv_kernel_activity(NROW(xdat), npksum(txdat = xdat,
                      weights = as.matrix(data.frame(1,ydat)),
                      tydat = rep(1,n),
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

        ghat <- tww[2,]/NZD(tww[1,])

        trH <- kernel.i.eq.j*sum(1/NZD(tww[1,]))

        aic.penalty <- (1+trH/n)/(1-(trH+2)/n)

        if (!any(ghat == maxPenalty) && (aic.penalty > 0)){
          fv <- log(mean((ydat-ghat)^2)) + aic.penalty
        } else {
          fv <- maxPenalty
        }

        return(if (is.finite(fv)) fv else maxPenalty)

      } else {

        ## Generalized local polynomial via smooth coefficient
        ## formulation and one call to npksum

        tww <- .np_iv_kernel_activity(NROW(xdat), npksum(txdat = xdat,
                      tydat = as.matrix(cbind(ydat,W)),
                      weights = W,
                      bws = bws,
                      bandwidth.divide=bandwidth.divide,
                      ukertype=ukertype,
                      okertype=okertype,
                      ...))$ksum

        tyw <- matrix(tww[,1,,drop=FALSE], nrow=ncol(W), ncol=n)
        tww <- tww[,-1,,drop=FALSE]

        centerable <- .np_iv_glp_centerable(xdat, W, list(...))
        if (centerable) ridge.used <- numeric(n)
        if (!is.null(polish)) refine <- logical(n)
        ridge.grid <- npRidgeSequenceAdditive(n.train=n, cap=1.0)
        I.nc <- diag(ncol(W))
        ghat <- trH.comp <- numeric(n)
        factor.at <- .np_iv_factor_at(tww,ridge.grid,I.nc)
for (i in seq_len(n)) {
          factor <- factor.at(i)
          if (is.null(factor)) return(maxPenalty)
          if (centerable) ridge.used[i] <- factor$ridge
          if (!is.null(polish) && !factor$ridge)
            refine[i] <- max(abs(tww[,,i])) * max(abs(factor$inverse)) >=
              1/sqrt(.Machine$double.eps)
          inverse <- factor$inverse
          alpha.i <- min(1, factor$ridge)
          ghat.i <- W[i,,drop=FALSE] %*% (inverse %*% tyw[,i])
          ghat[i] <- (1-alpha.i)*ghat.i + alpha.i*tyw[1,i]/NZD(tww[1,1,i])
          trH.comp[i] <- (1-alpha.i)*W[i,,drop=FALSE] %*% inverse %*%
            t(W[i,,drop=FALSE]) + alpha.i/NZD(tww[1,1,i])
        }

        if (centerable) {
          updated <- .np_iv_glp_repair_fit(ghat, ridge.used, tww, xdat, xdat, ydat, bws,
            list(bandwidth.divide = bandwidth.divide, ukertype = ukertype,
                 okertype = okertype, ...), leverage = kernel.i.eq.j * trH.comp)
          ghat <- updated$fit
        } else if (!is.null(polish) && any(refine)) {
          resolved <- polish(bws,ydat,which(refine),trace=TRUE)
          ghat[refine] <- resolved$fit
          trH.comp[refine] <- resolved$lev/kernel.i.eq.j
        }

        if (any(ghat == maxPenalty))
          return(maxPenalty)

        if (any(trH.comp == maxPenalty))
          return(maxPenalty)
        trH <- if (centerable && updated$changed)
          sum(updated$leverage) else kernel.i.eq.j * sum(trH.comp)

        aic.penalty <- (1+trH/n)/(1-(trH+2)/n)

        if (!any(ghat == maxPenalty) && (aic.penalty > 0)){
          fv <- log(mean((ydat-ghat)^2)) + aic.penalty
        } else {
          fv <- maxPenalty
        }

        return(if (is.finite(fv)) fv else maxPenalty)

      }

    }

  }

  glpcv <- function(ydat=NULL,
                    xdat=NULL,
                    degree=NULL,
                    bwmethod=c("cv.ls","cv.aic"),
                    nmulti=nmulti,
                    random.seed=42,
                    optim.maxattempts = 10,
                    optim.method=c("Nelder-Mead", "BFGS", "CG"),
                    optim.reltol=sqrt(.Machine$double.eps),
                    optim.abstol=.Machine$double.eps,
                    optim.maxit=500,
                    debug=FALSE,
                    bw.init=NULL,
                    bandwidth.divide=TRUE,
                    ukertype="liracine",
                    okertype="liracine",
                    ...) {

    ## Save seed prior to setting
    seed.state <- .np_rng_scope_capture(collective = .npRmpi_rng_scope_collective())
    on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
    .np_rng_scope_seed(seed.state, random.seed)

    if(debug) {
      debug.dir <- tempfile("npregiv_debug_")
      dir.create(debug.dir, showWarnings = FALSE, recursive = TRUE)
      debug.file.optim <- file.path(debug.dir, "optim.debug")
      debug.file.bandwidth <- file.path(debug.dir, "bandwidth.out")
      debug.file.summary <- file.path(debug.dir, "optim.out")
    }

    ## Don't think this error checking is robust

    if(is.null(ydat)) stop("Error: You must provide y data")
    if(is.null(xdat)) stop("Error: You must provide X data")
    if(is.null(degree) || any(degree < 0)) stop(paste("Error: degree vector must contain non-negative integers\ndegree is (", degree, ")\n",sep=""))
    if(!is.null(nmulti)) nmulti <- npValidateNmulti(nmulti)

    bwmethod = match.arg(bwmethod)
    ukertype <- match.arg(ukertype, c("aitchisonaitken", "liracine"))
    okertype <- match.arg(okertype,
                         c("liracine", "wangvanryzin", "racineliyan",
                           "nliracine"))
    if(length(bandwidth.divide) != 1L || !is.logical(bandwidth.divide) ||
       is.na(bandwidth.divide)) {
      stop("bandwidth.divide must be TRUE or FALSE", call.=FALSE)
    }

    optim.method <- match.arg(optim.method)
    optim.control <- list(abstol = optim.abstol,
                          reltol = optim.reltol,
                          maxit = optim.maxit)

    maxPenalty <- sqrt(.Machine$double.xmax)

    xdat <- as.data.frame(xdat)

    num.bw <- ncol(xdat)

    if(is.null(nmulti)) nmulti <- npDefaultNmulti(num.bw)

    ## Which variables are categorical, which are discrete...

    xdat.numeric <- vapply(seq_len(ncol(xdat)), function(i) is.numeric(xdat[,i]), logical(1))

    bandwidth.upper <- rep(Inf, ncol(xdat))
    for(i in seq_len(ncol(xdat))) {
      if(!xdat.numeric[i]) {
        bandwidth.upper[i] <- if(is.ordered(xdat[,i])) {
          oMaxL(nlevels(xdat[,i]), okertype)
        } else {
          uMaxL(nlevels(xdat[,i]), ukertype)
        }
      }
    }

    random.search.start <- function() {
      start <- runif(ncol(xdat), 0, 1)
      for(i in seq_len(ncol(xdat))) {
        if(xdat.numeric[i]) {
          start[i] <- runif(1, .5, 1.5)*EssDee(xdat[,i])*
            nrow(xdat)^{-1/(4+num.numeric)}
        } else {
          start[i] <- start[i]*bandwidth.upper[i]
        }
      }
      # Collective objectives must visit the same bandwidths even when
      # different ranks entered the fit with different RNG kinds.
      if (isTRUE(seed.state$collective))
        start <- mpi.bcast(start, type = 2L, rank = 0L, comm = 1L)
      start
    }

    ## First initialize initial search values of the vector of
    ## bandwidths to lie in [0,1]

    if(debug) write(c("cv",paste(rep("x",num.bw),seq_len(num.bw),sep="")),file=debug.file.optim,ncolumns=(num.bw+1))

    ## Pass in the local polynomial weight matrix rather than
    ## recomputing with each iteration.

    W <- design(xdat=xdat,
                     degree=degree)
    polish <- if (.iv.calibrate && !ranked) calibration(xdat,W,list(
      bandwidth.divide=bandwidth.divide,ukertype=ukertype,okertype=okertype,...))
    objective.cache.enabled <- npObjectiveCacheEnabled() && !isTRUE(debug)
    lscv.cache <- .np_objective_exact_cache_new(objective.cache.enabled)
    aicc.cache <- .np_objective_exact_cache_new(objective.cache.enabled)
    profile.cv <- if (method=="Tikhonov" && !num.w.numeric && !num.z.numeric &&
        !any(xdat.numeric) && all(degree==0) && !debug && bandwidth.divide &&
        identical(ukertype,"liracine") && identical(okertype,"liracine") &&
        !length(list(...)))
      .np_iv_profile_cv(xdat,ydat,bwmethod,maxPenalty)

    sum.lscv <- function(bw.gamma,...) {
      .np_progress_iv_activity_step()
      cache.hit <- .np_objective_exact_cache_get(lscv.cache, bw.gamma)
      if (isTRUE(cache.hit$hit))
        return(cache.hit$value)

      ## Note - we set the kernel for unordered and ordered regressors
      ## to the liracine kernel (0<=lambda<=1) and test for proper
      ## bounds in sum.lscv.

      if(all(bw.gamma>=0)&&
         all(bw.gamma[!xdat.numeric]<=bandwidth.upper[!xdat.numeric])) {
        lscv <- if (!is.null(profile.cv)) profile.cv(bw.gamma) else
          minimand.cv.ls(bws=bw.gamma,polish=polish,ydat=ydat,xdat=xdat,
                               bandwidth.divide=bandwidth.divide,
                               ukertype=ukertype,okertype=okertype,...)
      } else {
        lscv <- maxPenalty
      }

      if(debug) write(c(lscv,bw.gamma),file=debug.file.optim,ncolumns=(num.bw+1),append=TRUE)
      .np_objective_exact_cache_put(lscv.cache, cache.hit$token, lscv)
      return(lscv)
    }

    sum.aicc <- function(bw.gamma,...) {
      .np_progress_iv_activity_step()
      cache.hit <- .np_objective_exact_cache_get(aicc.cache, bw.gamma)
      if (isTRUE(cache.hit$hit))
        return(cache.hit$value)

      ## Note - we set the kernel for unordered and ordered regressors
      ## to the liracine kernel (0<=lambda<=1) and test for proper
      ## bounds in sum.lscv.

      if(all(bw.gamma>=0)&&
         all(bw.gamma[!xdat.numeric]<=bandwidth.upper[!xdat.numeric])) {
        aicc <- if (!is.null(profile.cv)) profile.cv(bw.gamma) else
          minimand.cv.aic(bws=bw.gamma,polish=polish,ydat=ydat,xdat=xdat,
                                bandwidth.divide=bandwidth.divide,
                                ukertype=ukertype,okertype=okertype,...)
      } else {
        aicc <- maxPenalty
      }

      if(debug) write(c(aicc,bw.gamma),file=debug.file.optim,ncolumns=(num.bw+1),append=TRUE)
      .np_objective_exact_cache_put(aicc.cache, cache.hit$token, aicc)
      return(aicc)
    }

    ## Multistarting

    fv.vec <- numeric(nmulti)

    ## Pass in the W matrix rather than recomputing it each time

    for(iMulti in seq_len(nmulti)) {

      num.numeric <- ncol(as.data.frame(xdat[,xdat.numeric]))

      if(iMulti == 1 && !is.null(bw.init)) {
        init.search.vals <- bw.init
      } else {

        ## First initialize to values for factors (`liracine' kernel)

        init.search.vals <- random.search.start()
      }

      ## Initialize `best' values prior to search

      if(iMulti == 1) {
        fv <- maxPenalty
        numimp <- 0
        bw.opt <- init.search.vals
        best <- 1
      }

      if(bwmethod == "cv.ls" ) {

        suppressWarnings(optim.return <- optim(init.search.vals,
                                               fn=sum.lscv,
                                               method=optim.method,
                                               control=optim.control,
                                               degree=degree,
                                               W=W,
                                               ...))

        attempts <- 0
        while((optim.return$convergence != 0) && (attempts <= optim.maxattempts)) {
          init.search.vals <- random.search.start()
          attempts <- attempts + 1
          optim.control$abstol <- optim.control$abstol * 10.0
          optim.control$reltol <- optim.control$reltol * 10.0
  #        optim.control <- lapply(optim.control, '*', 10.0) ## Perhaps do not want to keep increasing maxit??? Jan 31 2011
          suppressWarnings(optim.return <- optim(init.search.vals,
                                                 fn=sum.lscv,
                                                 method=optim.method,
                                                 control=optim.control,
                                                 degree=degree,
                                                 W=W,
                                                 ...))
        }

      } else {

        suppressWarnings(optim.return <- optim(init.search.vals,
                                               fn=sum.aicc,
                                               method=optim.method,
                                               control=optim.control,
                                               degree=degree,
                                               W=W,
                                               ...))

        attempts <- 0
        while((optim.return$convergence != 0) && (attempts <= optim.maxattempts)) {
          init.search.vals <- random.search.start()
          attempts <- attempts + 1
          optim.control$abstol <- optim.control$abstol * 10.0
          optim.control$reltol <- optim.control$reltol * 10.0
  #        optim.control <- lapply(optim.control, '*', 10.0) ## Perhaps do not want to keep increasing maxit??? Jan 31 2011
          suppressWarnings(optim.return <- optim(init.search.vals,
                                                 fn = sum.aicc,
                                                 method=optim.method,
                                                 control = optim.control,
                                                 degree=degree,
                                                 W=W,
                                                 ...))
        }
      }

      if(optim.return$convergence != 0) .np_warning(" optim failed to converge")

      fv.vec[iMulti] <- optim.return$value

      if(optim.return$value < fv) {
        bw.opt <- optim.return$par
        fv <- optim.return$value
        numimp <- numimp + 1
        best <- iMulti
        if(debug) {
          if(iMulti==1) {
            write(cbind(iMulti,t(bw.opt)),debug.file.bandwidth,ncolumns=(1+length(bw.opt)))
            write(cbind(iMulti,fv),debug.file.summary,ncolumns=2)
          } else {
            write(cbind(iMulti,t(bw.opt)),debug.file.bandwidth,ncolumns=(1+length(bw.opt)),append=TRUE)
            write(cbind(iMulti,fv),debug.file.summary,ncolumns=2,append=TRUE)
          }
        }
      }

    }

    if (.iv.calibrate && !numimp) {
      fn <- if (bwmethod=="cv.ls") sum.lscv else sum.aicc
      evaluate <- function(par) fn(par,degree=degree,W=W,...)
      repaired <- .np_iv_recover_bw(bw.opt,xdat.numeric,!is.null(bw.init),evaluate,
        optim.maxattempts,maxPenalty,optim.method,optim.control,iv.search$stage)
      iv.search$recovery <- c(iv.search$recovery,list(repaired))
      bw.opt <- repaired$bw
      fv <- repaired$criterion
      best <- length(fv.vec)+1L
      fv.vec <- c(fv.vec,fv)
      numimp <- 1L
    }
    return(list(bw=bw.opt,
                fv=fv,
                numimp=numimp,
                best=best,
                fv.vec=fv.vec))

  }

  ## Here is where the function `npregiv' really begins:

  ## Basic error checking

  if(!is.logical(penalize.iteration)) stop("penalize.iteration must be logical (TRUE/FALSE)")
  if(!is.logical(smooth.residuals)) stop("smooth.residuals must be logical (TRUE/FALSE)")
  if(!is.logical(stop.on.increase)) stop("stop.on.increase must be logical (TRUE/FALSE)")
  if(!is.logical(iterate.Tikhonov)) stop("iterate.Tikhonov must be logical (TRUE/FALSE)")
  if(iterate.Tikhonov.num < 1) stop("iterate.Tikhonov.num must be a positive integer")  

  if(missing(y)) stop("You must provide y")
  if(missing(z)) stop("You must provide z")
  if(missing(w)) stop("You must provide w")
  if(NCOL(y) > 1) stop("y must be univariate")
  if(NROW(y) != NROW(z) || NROW(y) != NROW(w)) stop("y, z, and w have differing numbers of rows")
  if(!is.null(x) && NROW(y) != NROW(x)) stop("y and x have differing numbers of rows")
  if(is.null(x) && !is.null(xeval))
    stop("xeval requires exogenous training data x", call. = FALSE)
  record <- .np_iv_record(y, z, w, x, zeval, xeval,
    list(method = match.arg(method), constant = constant, smooth.residuals = smooth.residuals,
         start.from = match.arg(start.from), starting.values = starting.values,
         penalize.iteration = penalize.iteration, iterate.diff.tol = iterate.diff.tol,
         iterate.Tikhonov = iterate.Tikhonov, iterate.Tikhonov.num = iterate.Tikhonov.num,
         alpha.min = alpha.min, alpha.max = alpha.max), list(...))
  if (length(lp.controls)) record$dots <- c(record$dots,lp.controls)
  if(!is.null(x)) {
    if(is.null(zeval) && !is.null(xeval)) zeval <- z
    if(!is.null(zeval) && is.null(xeval)) {
      if(NROW(zeval) != NROW(x))
        stop("xeval must be supplied when zeval has a different number of rows than x",
             call. = FALSE)
      xeval <- x
    }
    if(!is.null(zeval) && NROW(zeval) != NROW(xeval))
      stop("zeval and xeval have differing numbers of rows", call. = FALSE)
  }
  if(return.weights.phi.deriv.1 && !return.weights.phi) stop("must use return.weights.phi=TRUE when using return.weights.phi.deriv.1=TRUE")
  if(return.weights.phi.deriv.2 && !return.weights.phi) stop("must use return.weights.phi=TRUE when using return.weights.phi.deriv.2=TRUE")
  if(return.weights.phi.deriv.2 && p<2) stop("must use p >= 2 when using return.weights.phi.deriv.2=TRUE")

  start.from <- match.arg(start.from)
  method <- match.arg(method)
  matrix.free <- FALSE

  if (.iv.calibrate) iv.search <- new.env(parent=emptyenv())
  iv_set_stage <- function(label, iteration = NULL) {
    if (.iv.calibrate) iv.search$stage <- label
    .np_progress_iv_set_object(label = label, iteration = iteration)
  }

  iv_start_label <- function() {
    if (identical(start.from, "Eyz")) "E[y|z]" else "E[E[y|w]|z]"
  }

  iv_residual_stage_label <- function(smooth.residuals) {
    if (smooth.residuals) "E[y-phi(z)|w]" else "E[phi(z)|w]"
  }

  iv_adjoint_stage_label <- function(smooth.residuals) {
    if (smooth.residuals) {
      "E[E[y-phi(z)|w]|z]"
    } else {
      "E[E[y|w]-E[phi(z)|w]|z]"
    }
  }

  ## Need to determine how many x, w, z are numeric

  z <- data.frame(z)
  w <- data.frame(w)
  if(!is.null(x)) {
      z <- data.frame(z,x)
      ## JP points out that, with exogenous predictors, they must be
      ## part of both z and the instruments. The line below was added
      ## 20/1/15 in Toulouse.
      w <- data.frame(w,x)
      ## Obviously, if you have exogenous variables that are only in
      ## the instrument set, you can trivially accommodate this
      ## (append to w before invoking the function - added to man
      ## page)
      if(!is.null(zeval)&&!is.null(xeval)) zeval <- data.frame(zeval,xeval)
  }

  if (!is.null(starting.values) && method == "Landweber-Fridman") {
    if(!is.numeric(starting.values) || length(starting.values) != nrow(z) ||
       anyNA(starting.values) || any(!is.finite(starting.values))) {
      stop("starting.values must be a finite numeric vector with one value per training row",
           call.=FALSE)
    }
    if (.iv.calibrate) {
      # Adding a single-valued pilot cannot split a repeated (Z, X) row.
      repeated <- duplicated(z)
      if (any(repeated)) {
        profiles <- z
        profiles[[ncol(z)+1L]] <- as.numeric(starting.values)
        if (any(repeated & !duplicated(profiles)))
          stop("starting.values must agree for identical structural predictors (z and any x). ",
               "Supply one common level for all rows in each profile.", call.=FALSE)
      }
    }
  }

  nmulti.loop <- if(!is.null(nmulti)) nmulti else 1
  nmulti <- if(!is.null(nmulti)) nmulti else npDefaultNmulti(max(NCOL(z), NCOL(w)))

  z.numeric <- vapply(seq_len(NCOL(z)), function(i) is.numeric(z[,i]), logical(1))
  num.z.numeric <- NCOL(as.data.frame(z[,z.numeric]))

  w.numeric <- vapply(seq_len(NCOL(w)), function(i) is.numeric(w[,i]), logical(1))
  num.w.numeric <- NCOL(as.data.frame(w[,w.numeric]))
  deg.z <- .np_iv_stage_degree(smoothing.spec,"z",num.z.numeric)
  deg.w <- .np_iv_stage_degree(smoothing.spec,"w",num.w.numeric)
  if (.iv.calibrate && is.null(mapped) && !is.null(basis)) {
    .np_iv_check_terms(deg.z,basis,NROW(z))
    .np_iv_check_terms(deg.w,basis,NROW(w))
  }
  if (.iv.calibrate && .np_iv_neighbour(record$dots)) {
    other <- grep("^optim[.]",names(match.call(expand.dots=FALSE)),value=TRUE)
    if (length(other))
      stop("The optim.* controls apply only to fixed IV bandwidth selection",call.=FALSE)
    return(.np_progress_select_iv(.np_progress_iv_title(),
      .np_iv_local_calibrate(record,smoothing.spec,nmulti,z,w,random.seed)))
  }

  if (.iv.calibrate) {
    bounds <- .np_iv_bound_map(record$dots,z,w)
    if (!is.null(bounds)) {
      record$stage.bounds <- bounds
      glpcv <- .np_iv_bound_calibration(glpcv,"xdat",bounds,names(z),names(w))
      glpreg <- .np_iv_bound_calibration(glpreg,"txdat",bounds,names(z),names(w))
    }
  }

  # The documented bw=fit form carries the same projection history
  # as bws=npregivbw(fit). A bare list supplies only the tuning values.
  ranked <- (.iv.calibrate || method == "Tikhonov") && !isTRUE(bw[[".iv.legacy",exact=TRUE]]) &&
    (!inherits(bw,"npregiv") || .np_iv_ranked(bw[["iv.record"]])) &&
    (is.null(mapped) || identical(deg.z,deg.w)) &&
    (is.null(basis) || identical(lp.controls$basis,"glp")) &&
    !identical(lp.controls$bernstein.basis,FALSE) && .np_iv_rank_scope(z,w,p,list(...))
  if (ranked) {
    record$projection <- "ranked"
    projection <- .np_iv_rank_owner(p)
    Kmat.lp <- projection$rows
  }

  result <- .np_progress_select_iv(.np_progress_iv_title(), {
  if(method=="Tikhonov") {
    if (num.z.numeric == 0L && (return.weights.phi.deriv.1 || return.weights.phi.deriv.2))
      stop("IV derivative weights require a continuous structural predictor", call. = FALSE)

    ## Now y=phi(z) + u, hence E(y|w)=E(phi(z)|w) so we need two
    ## bandwidths, one for y on w and one for phi(z) on w (in the
    ## first step we use E(y|w) as a proxy for phi(z) and use
    ## bandwidths for y on w).

    ## Convergence value returned for Landweber-Fridman but value
    ## required

    ## convergence <- NULL

    iv_set_stage("E[y|w]")
    if(is.null(bw)) {
        hyw <- .np_progress_with_legacy_suppressed(glpcv(ydat=y,
                                                        xdat=w,
                                                        degree=rep(p, num.w.numeric),
                                                        nmulti=nmulti,
                                                        random.seed=random.seed,
                                                        optim.maxattempts=optim.maxattempts,
                                                        optim.method=optim.method,
                                                        optim.reltol=optim.reltol,
                                                        optim.abstol=optim.abstol,
                                                        optim.maxit=optim.maxit,
                                                        ...))

        bw.E.y.w <- hyw$bw
    } else {
        bw.E.y.w <- bw$bw.E.y.w
    }

    E.y.w <- .np_progress_with_legacy_suppressed(glpreg(tydat=y,
                                                        txdat=w,
                                                        bws=bw.E.y.w,
                                                        degree=rep(p, num.w.numeric),
                                                        ...))$mean

    compact <- if (!is.null(bw) && ((ncol(w)==1L &&
        (is.factor(w[[1L]]) || p==0L)) || (!num.w.numeric && !num.z.numeric)))
      tryCatch(.np_iv_profile_fit(w,z,p,list(...),bw,iterate.Tikhonov),
               warning=function(w) NULL)
    if (!is.null(compact)) {
      reps <- compact$profiles$index
      if (!identical(as.numeric(E.y.w),as.numeric(E.y.w[reps][compact$profiles$group])))
        compact <- NULL
    }
    # Preserve exact reductions when the repeated-site system is eligible.
    searching <- is.null(bw) && (is.null(alpha) ||
      (iterate.Tikhonov && is.null(alpha.iter)))
    matrix.free <- is.null(compact) && .np_iv_mf_needed(length(y), searching, p, !num.w.numeric)
    if (matrix.free) {
      Kmat.lp <- if (ranked) function(...)
        .np_iv_mf_stage(...,.iv.owner=projection) else .np_iv_mf_stage
      ittik <- .np_iv_mf_objective
      solve.initial.mf <- function(alpha,CZ,CY,Cr.r)
        .np_iv_mf_solve(.np_iv_mf_system(CY,CZ,alpha),Cr.r)
      tikh <- solve.initial.mf
      tikh.solution <- function(alpha,CZ,CY,r)
        .np_iv_mf_solve(.np_iv_mf_system(CZ,CY,alpha),r)
    }
    if (!is.null(compact)) {
      # In this branch KYW and KPHIW contain only representative rows.
      # All structural targets, including partials, have contracted donors.
      profile.rows <- function(mydata.train,mydata.eval=NULL,bws,p,deriv=0L,
                          deriv.index=1L,...) {
        if (is.null(mydata.eval)) mydata.eval <- mydata.train
        .np_iv_profile_rows(mydata.train,mydata.eval,bws,p,list(...),compact$profiles,deriv)
      }
      Kmat.lp <- profile.rows
    }
    KYW <- if (!is.null(compact)) compact$first$V else Kmat.lp(mydata.train=data.frame(w),
                   bws=bw.E.y.w,
                   p=rep(p, num.w.numeric),
                   ...)

    ## We conduct local polynomial kernel regression of E(y|w) on z

    iv_set_stage("E[E[y|w]|z]")
    if(is.null(bw)) {
        hywz <- .np_progress_with_legacy_suppressed(glpcv(ydat=E.y.w,
                                                         xdat=z,
                                                         degree=rep(p, num.z.numeric),
                                                         nmulti=nmulti,
                                                         random.seed=random.seed,
                                                         optim.maxattempts=optim.maxattempts,
                                                         optim.method=optim.method,
                                                         optim.reltol=optim.reltol,
                                                         optim.abstol=optim.abstol,
                                                         optim.maxit=optim.maxit,
                                                         ...))

        bw.E.E.y.w.z <- hywz$bw
    } else {
        bw.E.E.y.w.z <- bw$bw.E.E.y.w.z
    }

    E.E.y.w.z <- .np_progress_with_legacy_suppressed(glpreg(tydat=E.y.w,
                                                            txdat=z,
                                                            bws=bw.E.E.y.w.z,
                                                            degree=rep(p, num.z.numeric),
                                                            ...))$mean

    KYWZ <- if (!is.null(compact)) compact$first$R else Kmat.lp(mydata.train=data.frame(z),
                    bws=bw.E.E.y.w.z,
                    p=rep(p, num.z.numeric),
                    ...)

    ## Next, we minimize the function ittik to obtain the optimal value
    ## of alpha (here we use the iterated Tikhonov function) to
    ## determine the optimal alpha for the non-iterated scheme. Note
    ## that the function `optimize' accepts bounds on the search (in
    ## this case alpha.min to alpha.max))

    ## E(r|z)=E(E(phi(z)|w)|z)
    ## \phi^\alpha = (\alpha I+CzCw)^{-1}Cr x r

    if(!is.null(bw)) alpha <- bw$alpha

    if(is.null(alpha)&&is.null(bw)) {
      iv_set_stage("alpha")
      alpha.cache <- .np_objective_exact_cache_new(npObjectiveCacheEnabled())
      alpha.objective <- function(alpha, ...) {
          cache.hit <- .np_objective_exact_cache_get(alpha.cache, alpha)
          if (isTRUE(cache.hit$hit))
              return(cache.hit$value)
          value <- ittik(alpha, ...)
          .np_objective_exact_cache_put(alpha.cache, cache.hit$token, value)
          value
      }
      if (!matrix.free) ittik <- criterion(KYW, KYWZ)
      alpha <- optimize(alpha.objective, c(alpha.min, alpha.max), tol = alpha.tol, CZ = KYW, CY = KYWZ, Cr.r = E.E.y.w.z, r = E.y.w)$minimum
      if (!matrix.free) ittik <- NULL
    }

    ## Finally, we conduct regularized Tikhonov regression using this
    ## optimal alpha.

    iv_set_stage("phi(z)")
    phi <- if (!is.null(compact)) {
        correction <- solve(compact$first$D,KYW %*% E.E.y.w.z)
        as.vector((E.E.y.w.z-KYWZ %*% correction)/alpha)
    } else as.vector(tikh(alpha, CZ = KYW, CY = KYWZ, Cr.r = E.E.y.w.z))
    phi.mat <- phi
    
    phi.eval.mat <- NULL
    if(!is.null(zeval)) {
        ## If there is evaluation data, KPHIWZ and KPHIWZ.eval will
        ## differ...
        
        KPHIWZ.eval <- Kmat.lp(mydata.train=data.frame(z),
                               mydata.eval=data.frame(z=zeval),
                               bws=bw.E.E.y.w.z,
                               p=rep(p, num.z.numeric),
                               ...)
        
        first.solution <- if (!is.null(compact)) solve(compact$first$D,E.y.w[reps]) else
          tikh.solution(alpha, KYW, KYWZ, E.y.w)
        phi.eval <- if (matrix.free) as.vector(.np_iv_mf_apply(KPHIWZ.eval,first.solution)) else
          as.vector(KPHIWZ.eval %*% first.solution)
        phi.eval.mat <- cbind(phi.eval.mat,phi.eval)
    }    

    bw.E.phi.w <- NULL
    bw.E.E.phi.w.z <- NULL

    if (return.weights.phi) {
      response.map <- if (ranked) {
        if (matrix.free) projection$stage(w,w,bw.E.y.w,0L,list(remaining=0L)) else KYW
      } else if (matrix.free) {
        .np_iv_glp_stage(w,w,bw.E.y.w,p,0L,1L,list(...),list(remaining=0L))
      } else if (!is.null(compact)) {
        response.weights(mydata.train=w, mydata.eval=w[reps,,drop=FALSE],
                         bws=bw.E.y.w, p=0L, ...)
      } else if (p == 0L && all(vapply(w,is.numeric,logical(1))) && !...length()) {
        KYW
      } else {
        response.weights(mydata.train=data.frame(w), bws=bw.E.y.w,
                         p=rep(p,num.w.numeric), ...)
      }
    }
    rm(KYW, KYWZ)
    cycles <- vector("list", iterate.Tikhonov.num)
    for(i in 1:iterate.Tikhonov.num) {
      cycle <- bw[["cycles"]][[i]]
      iter.label <- if (iterate.Tikhonov.num > 1) i else NULL
      iv_set_stage("E[phi(z)|w]", iteration = iter.label)

      if(is.null(bw)) {
          hphiw <- .np_progress_with_legacy_suppressed(glpcv(ydat=phi, ## 23/1/15 phi is sample
                                                            xdat=w,
                                                            degree=rep(p, num.w.numeric),
                                                            nmulti=nmulti.loop,
                                                            random.seed=random.seed,
                                                            optim.maxattempts=optim.maxattempts,
                                                            optim.method=optim.method,
                                                            optim.reltol=optim.reltol,
                                                            optim.abstol=optim.abstol,
                                                            optim.maxit=optim.maxit,
                                                            bw.init=bw.E.phi.w,
                                                            ...))

          bw.E.phi.w <- hphiw$bw
      } else {
          bw.E.phi.w <- if (is.null(cycle)) bw$bw.E.phi.w else cycle[["bw.E.phi.w"]]
      }

      E.phi.w <- .np_progress_with_legacy_suppressed(glpreg(tydat=phi,
                                                            txdat=w,
                                                            bws=bw.E.phi.w,
                                                            degree=rep(p, num.w.numeric),
                                                            ...))$mean

      # Neither of the intervening z fits changes the instrument rows.
      # If the first construction signalled a warning, repeat it at its
      # original position to preserve ridge diagnostics and their order.
      repeat.rows <- FALSE
      instrument.rows <- function()
        Kmat.lp(mydata.train=data.frame(w), bws=bw.E.phi.w,
                p=rep(p,num.w.numeric), ...)
      KPHIW <- if (!is.null(compact)) compact$last$V else
        withCallingHandlers(instrument.rows(),warning=function(w) repeat.rows <<- TRUE)

      iv_set_stage("E[E[phi(z)|w]|z]", iteration = iter.label)
      if(is.null(bw)) {
          hphiwz <- .np_progress_with_legacy_suppressed(glpcv(ydat=E.phi.w,
                                                             xdat=z,
                                                             degree=rep(p, num.z.numeric),
                                                             nmulti=nmulti.loop,
                                                             random.seed=random.seed,
                                                             optim.maxattempts=optim.maxattempts,
                                                             optim.method=optim.method,
                                                             optim.reltol=optim.reltol,
                                                             optim.abstol=optim.abstol,
                                                             optim.maxit=optim.maxit,
                                                             bw.init=bw.E.E.phi.w.z,
                                                             ...))

          bw.E.E.phi.w.z <- hphiwz$bw
      } else {
          bw.E.E.phi.w.z <- if (is.null(cycle)) bw$bw.E.E.phi.w.z else cycle[["bw.E.E.phi.w.z"]]
      }

      ## The updated bandwidth is selected from E[phi(z)|w], but the
      ## Tikhonov right-hand side remains T* r with r = E[y|w].
      iv_set_stage("T*E[y|w]", iteration = iter.label)
      T.star.r <- .np_progress_with_legacy_suppressed(glpreg(tydat=E.y.w,
                                                             txdat=z,
                                                             bws=bw.E.E.phi.w.z,
                                                             degree=rep(p, num.z.numeric),
                                                             ...))$mean
      
      if (repeat.rows) KPHIW <- instrument.rows()

      KPHIWZ <- if (!is.null(compact)) compact$last$R else Kmat.lp(mydata.train=data.frame(z),
                        bws=bw.E.E.phi.w.z,
                        p=rep(p, num.z.numeric),
                        ...)

      ## Next, we minimize the function ittik to obtain the optimal value
      ## of alpha (here we use the iterated Tikhonov approach) to
      ## determine the optimal alpha for the non-iterated scheme.

      if(!is.null(bw)) alpha.iter <- if (is.null(cycle)) bw$alpha.iter else cycle$alpha.iter

      if(!iterate.Tikhonov) {
          alpha.iter <- alpha
      } else {

          if(is.null(alpha.iter)&&is.null(bw)) {
              iv_set_stage("alpha", iteration = iter.label)
              alpha.iter.cache <- .np_objective_exact_cache_new(npObjectiveCacheEnabled())
              alpha.iter.objective <- function(alpha, ...) {
                  cache.hit <- .np_objective_exact_cache_get(alpha.iter.cache, alpha)
                  if (isTRUE(cache.hit$hit))
                      return(cache.hit$value)
                  value <- ittik(alpha, ...)
                  .np_objective_exact_cache_put(alpha.iter.cache, cache.hit$token, value)
                  value
              }
              if (!matrix.free) ittik <- criterion(KPHIW, KPHIWZ)
              alpha.iter <- optimize(alpha.iter.objective, c(alpha.min, alpha.max), tol = alpha.tol, CZ = KPHIW, CY = KPHIWZ, Cr.r = T.star.r, r = E.y.w)$minimum
              if (!matrix.free) ittik <- NULL
          }
      }

      ## Finally, we conduct regularized Tikhonov regression using this
      ## optimal alpha and the updated bandwidths.

      iv_set_stage("phi(z)", iteration = iter.label)
      if (matrix.free) {
          inverse.operator <- .np_iv_mf_system(KPHIW,KPHIWZ,alpha.iter)
          solution <- .np_iv_mf_solve(inverse.operator,E.y.w)
      } else if (!is.null(compact)) {
          solution <- solve(compact$last$D,E.y.w[reps])
      } else {
          solution <- tikh.solution(alpha.iter, KPHIW, KPHIWZ, E.y.w)
      }
      phi <- if (matrix.free) as.vector(.np_iv_mf_apply(KPHIWZ,solution)) else
        as.vector(KPHIWZ %*% solution)
      cycles[[i]] <- list(bw.E.phi.w = bw.E.phi.w, bw.E.E.phi.w.z = bw.E.E.phi.w.z,
                          alpha.iter = alpha.iter)
      phi.mat <- cbind(phi.mat,phi)

      H <- NULL
      if (return.weights.phi && matrix.free) {
          H <- .np_iv_mf_weights(KPHIWZ,inverse.operator,response.map)
      } else if(return.weights.phi) {
          inverse.operator <- if (!is.null(compact)) solve(compact$last$D) else
            solve(alpha.iter*diag(nrow(KPHIWZ)) + KPHIW%*%KPHIWZ)
          H <- KPHIWZ%*%inverse.operator%*%response.map
      }
      
      rm(KPHIW, KPHIWZ)
      ## First derivative
      
      KPHIWZ.deriv.1 <- Kmat.lp.partials(deriv=1,
                                         mydata.train=data.frame(z),
                                         bws=bw.E.E.phi.w.z,
                                         p=rep(p, num.z.numeric),
                                         ...)
      
      phi.deriv.1 <- tikh.partial.values(KPHIWZ.deriv.1, solution)
      
      H.deriv.1 <- NULL
      if(return.weights.phi.deriv.1) {
          H.deriv.1 <- tikh.partial.weights(KPHIWZ.deriv.1,
                                            inverse.operator,
                                            response.map)
      }
      
      rm(KPHIWZ.deriv.1)
      ## Second derivative
      
      phi.deriv.2 <- NULL
      H.deriv.2 <- NULL
      
      if(p >= 2) {
          
          KPHIWZ.deriv.2 <- Kmat.lp.partials(deriv=2,
                                             mydata.train=data.frame(z),
                                             bws=bw.E.E.phi.w.z,
                                             p=rep(p, num.z.numeric),
                                             ...)
          
          phi.deriv.2 <- tikh.partial.values(KPHIWZ.deriv.2, solution)
          
          
          if(return.weights.phi.deriv.2) {
              H.deriv.2 <- tikh.partial.weights(KPHIWZ.deriv.2,
                                                inverse.operator,
                                                response.map)
          }
          
      }
      
      if (p>=2L) rm(KPHIWZ.deriv.2)
      ## If evaluation data are provided...
      
      phi.eval <- NULL
      phi.deriv.eval.1 <- NULL
      phi.deriv.eval.2 <- NULL
      H.eval <- NULL
      H.deriv.eval.1 <- NULL
      H.deriv.eval.2 <- NULL
      
      if(!is.null(zeval)) {
          ## If there is evaluation data, KPHIWZ and KPHIWZ.eval will
          ## differ...
          
          KPHIWZ.eval <- Kmat.lp(mydata.train=data.frame(z),
                                 mydata.eval=data.frame(z=zeval),
                                 bws=bw.E.E.phi.w.z,
                                 p=rep(p, num.z.numeric),
                                 ...)
          
          phi.eval <- if (matrix.free) as.vector(.np_iv_mf_apply(KPHIWZ.eval,solution)) else
            as.vector(KPHIWZ.eval %*% solution)
          phi.eval.mat <- cbind(phi.eval.mat,phi.eval)
          
          if(return.weights.phi) {
              if (matrix.free) {
                H.eval <- .np_iv_mf_weights(KPHIWZ.eval,inverse.operator,response.map)
              } else {
                H.eval <- KPHIWZ.eval%*%inverse.operator%*%response.map
              }
          }
          
          KPHIWZ.eval.deriv.1 <- Kmat.lp.partials(deriv=1,
                                                  mydata.train=data.frame(z),
                                                  mydata.eval=data.frame(z=zeval),
                                                  bws=bw.E.E.phi.w.z,
                                                  p=rep(p, num.z.numeric),
                                                  ...)
          
          phi.deriv.eval.1 <- tikh.partial.values(KPHIWZ.eval.deriv.1, solution)
          
          if(return.weights.phi.deriv.1) {
              H.deriv.eval.1 <- tikh.partial.weights(KPHIWZ.eval.deriv.1,
                                                     inverse.operator,
                                                     response.map)
          }
          
          if(p >= 2) {
              
              KPHIWZ.eval.deriv.2 <- Kmat.lp.partials(deriv=2,
                                                      mydata.train=data.frame(z),
                                                      mydata.eval=data.frame(z=zeval),
                                                      bws=bw.E.E.phi.w.z,
                                                      p=rep(p, num.z.numeric),
                                                      ...)
              
              phi.deriv.eval.2 <- tikh.partial.values(KPHIWZ.eval.deriv.2, solution)
              
              if(return.weights.phi.deriv.2) {
                  H.deriv.eval.2 <- tikh.partial.weights(KPHIWZ.eval.deriv.2,
                                                        inverse.operator,
                                                        response.map)
              }
              
          }
      }
      
    }

    if((alpha.iter-alpha.min)/NZD(alpha.min) < 0.01) .np_warning(paste("Tikhonov parameter alpha (",formatC(alpha.iter,digits=4,format="f"),") is close to the search minimum (",alpha.min,")",sep=""))
    if((alpha.max-alpha.iter)/NZD(alpha.max) < 0.01) .np_warning(paste("Tikhonov parameter alpha (",formatC(alpha.iter,digits=4,format="f"),") is close to the search maximum (",alpha.max,")",sep=""))

    ret <- list(phi=phi,
                phi.eval=phi.eval,
                phi.mat=phi.mat,
                phi.eval.mat=phi.eval.mat,
                phi.deriv.1=phi.deriv.1,
                phi.deriv.eval.1=if(!is.null(phi.deriv.eval.1)){as.matrix(phi.deriv.eval.1)}else{NULL},
                phi.deriv.2=if(!is.null(phi.deriv.2)){as.matrix(phi.deriv.2)}else{NULL},
                phi.deriv.eval.2=if(!is.null(phi.deriv.eval.2)){as.matrix(phi.deriv.eval.2)}else{NULL},
                phi.weights=H,
                phi.deriv.1.weights=H.deriv.1,
                phi.deriv.2.weights=H.deriv.2,
                phi.eval.weights=H.eval,
                phi.deriv.eval.1.weights=H.deriv.eval.1,
                phi.deriv.eval.2.weights=H.deriv.eval.2,
                alpha=alpha,
                alpha.iter=alpha.iter,
                cycles=cycles,
                bw.E.y.w=bw.E.y.w,
                bw.E.E.y.w.z=bw.E.E.y.w.z,
                bw.E.phi.w=bw.E.phi.w,
                bw.E.E.phi.w.z=bw.E.E.phi.w.z,
                call=cl,
                y=y,
                z=z,
                w=w,
                x=x,
                zeval=zeval,
                xeval=xeval,
                p=p,
                bws=list(E.y.w=bw.E.y.w,
                         E.E.y.w.z=bw.E.E.y.w.z,
                         E.phi.w=bw.E.phi.w,
                         E.E.phi.w.z=bw.E.E.phi.w.z),
                smoothing.spec=smoothing.spec,
                stage.specs=list(
                  w=.np_iv_stage_spec("w", smoothing.spec, w),
                  z=.np_iv_stage_spec("z", smoothing.spec, z)),
                trainiseval=trainiseval,
                nmulti=nmulti,
                method=method,
                ptm=proc.time() - ptm.start)
    class(ret) <- "npregiv"
    ret

  } else {

    ## Landweber-Fridman

    if (return.weights.phi) {
      cache <- new.env(parent=emptyenv())
      cache$remaining <- 65536L
      Kmat.lp <- function(...) {
        # Repeated stages can share the same immutable, bounded row factory.
        args <- list(...)
        key <- if (is.null(args[["deriv"]])) "instrument" else
          paste0("z", args[["deriv"]], if (!is.null(args[["mydata.eval"]])) ".eval")
        previous <- cache[[key]]
        if (!is.null(previous) && identical(previous$args,args)) return(previous$action)
        action <- tryCatch(.np_iv_weight_stage(...,cache=cache),npiv_unresolved_weights=function(e) {
          if (!legacy.weights.warned) {
            warning(conditionMessage(e), "; the historical IV weight fields on this fit ",
                    "are unreliable for response tilts", call.=FALSE)
            legacy.weights.warned <<- TRUE
          }
          .np_iv_weight_stage(...,cache=cache,legacy=TRUE)
        })
        cache[[key]] <- list(args=args,action=action)
        action
      }
      weight.targets <- function(bandwidth, ...) {
        force(bandwidth)
        prepare <- function(order, external, ...)
          Kmat.lp(deriv=order,mydata.train=data.frame(z),
                  mydata.eval=if (external) data.frame(z=zeval),
                  bws=bandwidth,p=rep(p,num.z.numeric),...)
        ext <- !is.null(zeval)
        list(level=prepare(0L,FALSE,...),
             eval=if (ext) prepare(0L,TRUE,...),
             d1=if (return.weights.phi.deriv.1) prepare(1L,FALSE,...),
             eval.d1=if (ext && return.weights.phi.deriv.1) prepare(1L,TRUE,...),
             d2=if (return.weights.phi.deriv.2) prepare(2L,FALSE,...),
             eval.d2=if (ext && return.weights.phi.deriv.2) prepare(2L,TRUE,...))
      }
      weight.start <- NULL
      weight.steps <- list()
    }
    norm.stop <- numeric()

    if(!is.null(bw)) {
      replay.iterations <- .np_iv_validate_integer(
        bw[["norm.index"]], "bw$norm.index", 1)
      iterate.max <- replay.iterations
    }

    iv_set_stage("E[y|w]")
    if(is.null(bw)) {
        h <- .np_progress_with_legacy_suppressed(glpcv(ydat=y,
                                                      xdat=w,
                                                      degree=deg.w,
                                                      nmulti=nmulti,
                                                      random.seed=random.seed,
                                                      optim.maxattempts=optim.maxattempts,
                                                      optim.method=optim.method,
                                                      optim.reltol=optim.reltol,
                                                      optim.abstol=optim.abstol,
                                                      optim.maxit=optim.maxit,
                                                      ...))
        bw.E.y.w <- h$bw
    } else {
        bw.E.y.w <- bw$bw.E.y.w
    }

    E.y.w <- .np_progress_with_legacy_suppressed(glpreg(tydat=y,
                                                        txdat=w,
                                                        bws=bw.E.y.w,
                                                        degree=deg.w,
                                                        ...))$mean

    ## State N is the complete state after exactly N Landweber-Fridman
    ## updates. Evaluate its stopping residual with the residual bandwidth
    ## selected for update N so norm.stop[N], phi.mat[, N], and the returned
    ## estimate all identify that same state.

    lf_stopping_residual <- function(phi.state, bws) {
      if(smooth.residuals) {
        return(.np_progress_with_legacy_suppressed(glpreg(
          tydat=y-phi.state,
          txdat=w,
          bws=bws,
          degree=deg.w,
          ...))$mean)
      }

      E.y.w - .np_progress_with_legacy_suppressed(glpreg(
        tydat=phi.state,
        txdat=w,
        bws=bws,
        degree=deg.w,
        ...))$mean
    }

    if(return.weights.phi) {

        if(p<0) stop("glp return weights not supported")
        if(NCOL(z) > 1) stop("dimension of z must be one for currently supported return weights")

        T.mat.r <- Kmat.lp(mydata.train=data.frame(w),
                           bws=bw.E.y.w,
                           p=rep(p, num.w.numeric),
                           ...)

    }

    ## We begin the iteration computing phi.0 and phi.1 directly, then
    ## iterate.

    if(is.null(starting.values)) {
      iv_set_stage(iv_start_label())

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=if(start.from=="Eyz") y else E.y.w,
                                                        xdat=z,
                                                        degree=deg.z,
                                                        nmulti=nmulti,
                                                        random.seed=random.seed,
                                                        optim.maxattempts=optim.maxattempts,
                                                        optim.method=optim.method,
                                                        optim.reltol=optim.reltol,
                                                        optim.abstol=optim.abstol,
                                                        optim.maxit=optim.maxit,
                                                        ...))
          bw.E.y.z <- h$bw
      } else {
          bw.E.y.z <- bw$bw.E.y.z
      }

      g <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                      txdat=z,
                                                      bws=bw.E.y.z,
                                                      degree=deg.z,
                                                      ...))

      phi.0 <- g$mean
      phi.0.deriv.1 <- g$grad
      if(!.iv.calibrate && p >= 2 && is.null(mapped)) {
          phi.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                                      txdat=z,
                                                                      bws=bw.E.y.z,
                                                                      degree=deg.z,
                                                                      deriv=2,
                                                                      ...))$grad
      }

      if(!is.null(zeval)) {
          g <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                          txdat=z,
                                                          exdat=zeval,
                                                          bws=bw.E.y.z,
                                                          degree=deg.z,
                                                          ...))

          phi.eval.0 <- g$mean
          phi.eval.0.deriv.1 <- g$grad
          if(!.iv.calibrate && p >= 2 && is.null(mapped)) {
              phi.eval.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                                               txdat=z,
                                                                               exdat=zeval,
                                                                               bws=bw.E.y.z,
                                                                               degree=deg.z,
                                                                               deriv=2,
                                                                               ...))$grad
          }
      } else {
          phi.eval.0 <- NULL
          phi.eval.0.deriv.1 <- NULL
          phi.eval.0.deriv.2 <- NULL
      }

      if (return.weights.phi) weight.start <- weight.targets(bw.E.y.z,...)

    } else {

      ## Starting values input by user

      phi.0 <- as.numeric(starting.values)

      ## A supplied curve still needs derivative states for LL/LP iteration.
      ## Differentiate its local-polynomial interpolant using the same
      ## smoothing contract used for automatically constructed starts.

      iv_set_stage("starting values")
      if(is.null(bw)) {
        h <- .np_progress_with_legacy_suppressed(glpcv(
          ydat=phi.0,
          xdat=z,
          degree=deg.z,
          nmulti=nmulti,
          random.seed=random.seed,
          optim.maxattempts=optim.maxattempts,
          optim.method=optim.method,
          optim.reltol=optim.reltol,
          optim.abstol=optim.abstol,
          optim.maxit=optim.maxit,
          ...))
        bw.E.y.z <- h$bw
      } else {
        bw.E.y.z <- bw$bw.E.y.z
      }

      g <- .np_progress_with_legacy_suppressed(glpreg(
        tydat=phi.0,
        txdat=z,
        bws=bw.E.y.z,
        degree=deg.z,
        ...))
      phi.0.deriv.1 <- g$grad
      if(!.iv.calibrate && p >= 2 && is.null(mapped)) {
        phi.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(
          tydat=phi.0,
          txdat=z,
          bws=bw.E.y.z,
          degree=deg.z,
          deriv=2,
          ...))$grad
      }

      if(!is.null(zeval)) {
        g.eval <- .np_progress_with_legacy_suppressed(glpreg(
          tydat=phi.0,
          txdat=z,
          exdat=zeval,
          bws=bw.E.y.z,
          degree=deg.z,
          ...))
        phi.eval.0 <- g.eval$mean
        phi.eval.0.deriv.1 <- g.eval$grad
        if(!.iv.calibrate && p >= 2 && is.null(mapped)) {
          phi.eval.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(
            tydat=phi.0,
            txdat=z,
            exdat=zeval,
            bws=bw.E.y.z,
            degree=deg.z,
            deriv=2,
            ...))$grad
        }
      } else {
        phi.eval.0 <- NULL
        phi.eval.0.deriv.1 <- NULL
        phi.eval.0.deriv.2 <- NULL
      }

    }

    starting.values.phi <- phi.0

    iv_set_stage(iv_residual_stage_label(smooth.residuals), iteration = 1L)

    if(smooth.residuals) {

      resid <- y - phi.0

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=resid,
                                                        xdat=w,
                                                        degree=deg.w,
                                                        nmulti=nmulti,
                                                        random.seed=random.seed,
                                                        optim.maxattempts=optim.maxattempts,
                                                        optim.method=optim.method,
                                                        optim.reltol=optim.reltol,
                                                        optim.abstol=optim.abstol,
                                                        optim.maxit=optim.maxit,
                                                        ...))
          bw.resid.w <- h$bw
      } else {
          bw.resid.w <- bw$bw.resid.w[1,]
      }

      resid.fitted <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid,
                                                                 txdat=w,
                                                                 bws=bw.resid.w,
                                                                 degree=deg.w,
                                                                 ...))$mean

    } else {

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=phi.0,
                                                        xdat=w,
                                                        degree=deg.w,
                                                        nmulti=nmulti,
                                                        random.seed=random.seed,
                                                        optim.maxattempts=optim.maxattempts,
                                                        optim.method=optim.method,
                                                        optim.reltol=optim.reltol,
                                                        optim.abstol=optim.abstol,
                                                        optim.maxit=optim.maxit,
                                                        ...))
          bw.resid.w <- h$bw
      } else {
          bw.resid.w <- bw$bw.resid.w[1,]
      }

      resid.fitted <- E.y.w - .np_progress_with_legacy_suppressed(glpreg(tydat=phi.0,
                                                                         txdat=w,
                                                                         bws=bw.resid.w,
                                                                         degree=deg.w,
                                                                         ...))$mean

    }

    if(return.weights.phi) {

        T.mat <- Kmat.lp(mydata.train=data.frame(w),
                         bws=bw.resid.w,
                         p=rep(p, num.z.numeric),
                         ...)

    }

    iv_set_stage(iv_adjoint_stage_label(smooth.residuals), iteration = 1L)

    if(is.null(bw)) {
        h <- .np_progress_with_legacy_suppressed(glpcv(ydat=resid.fitted,
                                                      xdat=z,
                                                      degree=deg.z,
                                                      nmulti=nmulti,
                                                      random.seed=random.seed,
                                                      optim.maxattempts=optim.maxattempts,
                                                      optim.method=optim.method,
                                                      optim.reltol=optim.reltol,
                                                      optim.abstol=optim.abstol,
                                                      optim.maxit=optim.maxit,
                                                      ...))
        bw.resid.fitted.w.z <- h$bw
    } else {
        bw.resid.fitted.w.z <- bw$bw.resid.fitted.w.z[1,]
    }

    if (.iv.calibrate && length(iv.search$recovery))
      record$search.recovery <- iv.search$recovery
    if (.iv.calibrate)
      return(.np_iv_ad_calibration(record,"npregiv",smoothing.spec,nmulti,z,w,
        list(bw.E.y.w=bw.E.y.w,bw.E.y.z=bw.E.y.z,
          bw.resid.w=matrix(bw.resid.w,nrow=1L),
          bw.resid.fitted.w.z=matrix(bw.resid.fitted.w.z,nrow=1L))))

    g <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                    txdat=z,
                                                    bws=bw.resid.fitted.w.z,
                                                    degree=rep(p, num.z.numeric),
                                                    ...))

    phi.deriv.1.list <- vector(mode="list", length=iterate.max)
    phi.deriv.eval.1.list <- vector(mode="list", length=iterate.max)

    phi <- phi.0 + constant*g$mean
    phi.deriv.1 <- phi.0.deriv.1 + constant*g$grad

    phi.mat <- matrix(NA_real_, length(phi), min(32L, iterate.max))
    phi.mat[,1] <- phi
    phi.deriv.1.list[[1]] <- phi.deriv.1

    phi.deriv.2.list <- vector(mode="list", length=iterate.max)
    phi.deriv.eval.2.list <- vector(mode="list", length=iterate.max)
    phi.deriv.2 <- NULL
    phi.deriv.eval.2 <- NULL

    if(p >= 2) {
        phi.deriv.2 <- phi.0.deriv.2 + constant*.np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                                                            txdat=z,
                                                                                            bws=bw.resid.fitted.w.z,
                                                                                            degree=rep(p, num.z.numeric),
                                                                                            deriv=2,
                                                                                            ...))$grad
        phi.deriv.2.list[[1]] <- phi.deriv.2
    }

    stopping.residual <- lf_stopping_residual(phi, bw.resid.w)
    norm.stop[1] <- sum(stopping.residual^2)/NZD_pos(sum(E.y.w^2))

    if(!is.null(zeval)) {
        g <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                        txdat=z,
                                                        exdat=zeval,
                                                        bws=bw.resid.fitted.w.z,
                                                        degree=rep(p, num.z.numeric),
                                                        ...))
        phi.eval <- phi.eval.0 + constant*g$mean
        phi.eval.mat <- matrix(NA_real_, length(phi.eval), min(32L, iterate.max))
        phi.eval.mat[,1] <- phi.eval

        phi.deriv.eval.1 <- phi.eval.0.deriv.1 + constant*g$grad
        phi.deriv.eval.1.list[[1]] <- phi.deriv.eval.1

        if(p >= 2) {
            phi.deriv.eval.2 <- phi.eval.0.deriv.2 + constant*.np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                                                                          txdat=z,
                                                                                                          bws=bw.resid.fitted.w.z,
                                                                                                          exdat=zeval,
                                                                                                          degree=rep(p, num.z.numeric),
                                                                                                          deriv=2,
                                                                                                          ...))$grad
            phi.deriv.eval.2.list[[1]] <- phi.deriv.eval.2
        }



    } else {
        phi.eval <- NULL
        phi.eval.mat <- NULL
        phi.deriv.eval.1 <- NULL
        phi.deriv.eval.1.list <- NULL
    }

    ## Pre-allocate bandwidth matrices
    bw.resid.w.mat <- matrix(NA, iterate.max, length(bw.resid.w))
    bw.resid.w.mat[1,] <- bw.resid.w
    bw.resid.fitted.w.z.mat <- matrix(NA, iterate.max, length(bw.resid.fitted.w.z))
    bw.resid.fitted.w.z.mat[1,] <- bw.resid.fitted.w.z

    if (return.weights.phi)
      weight.steps[[1L]] <- list(W=T.mat,Z=weight.targets(bw.resid.fitted.w.z,...))

    iterations.evaluated <- 1L

    ## In what follows we rbind() bandwidths to return and are careful
    ## about which ones are used when fed in, so we use h$bw below
    ## (but above all are named).

    if(iterate.max >= 2L) for(j in seq.int(2L, iterate.max)) {
      iv_set_stage(iv_residual_stage_label(smooth.residuals), iteration = j)

      if(smooth.residuals) {

        resid <- y - phi

        if(is.null(bw)) {
            h <- .np_progress_with_legacy_suppressed(glpcv(ydat=resid,
                                                          xdat=w,
                                                          degree=rep(p, num.w.numeric),
                                                          nmulti=nmulti.loop,
                                                          random.seed=random.seed,
                                                          optim.maxattempts=optim.maxattempts,
                                                          optim.method=optim.method,
                                                          optim.reltol=optim.reltol,
                                                          optim.abstol=optim.abstol,
                                                          optim.maxit=optim.maxit,
                                                          bw.init=bw.resid.w.mat[j-1,],
                                                          ...))
        } else {
            h <- NULL
            h$bw <- bw$bw.resid.w[j,]
        }

        resid.fitted <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid,
                                                                   txdat=w,
                                                                   bws=h$bw,
                                                                   degree=rep(p, num.w.numeric),
                                                                   ...))$mean


      } else {

        if(is.null(bw)) {
            h <- .np_progress_with_legacy_suppressed(glpcv(ydat=phi,
                                                          xdat=w,
                                                          degree=rep(p, num.w.numeric),
                                                          nmulti=nmulti.loop,
                                                          random.seed=random.seed,
                                                          optim.maxattempts=optim.maxattempts,
                                                          optim.method=optim.method,
                                                          optim.reltol=optim.reltol,
                                                          optim.abstol=optim.abstol,
                                                          optim.maxit=optim.maxit,
                                                          bw.init=bw.resid.w.mat[j-1,],
                                                          ...))
        } else {
            h <- NULL
            h$bw <- bw$bw.resid.w[j,]
        }

        resid.fitted <- E.y.w - .np_progress_with_legacy_suppressed(glpreg(tydat=phi,
                                                                           txdat=w,
                                                                           bws=h$bw,
                                                                           degree=rep(p, num.w.numeric),
                                                                           ...))$mean

      }

      bw.resid.w.mat[j,] <- h$bw

      if(return.weights.phi) {

          T.mat <- Kmat.lp(mydata.train=data.frame(w),
                           bws=h$bw,
                           p=rep(p, num.w.numeric),
                           ...)

      }

      iv_set_stage(iv_adjoint_stage_label(smooth.residuals), iteration = j)

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=resid.fitted,
                                                        xdat=z,
                                                        degree=rep(p, num.z.numeric),
                                                        nmulti=nmulti.loop,
                                                        random.seed=random.seed,
                                                        optim.maxattempts=optim.maxattempts,
                                                        optim.method=optim.method,
                                                        optim.reltol=optim.reltol,
                                                        optim.abstol=optim.abstol,
                                                        optim.maxit=optim.maxit,
                                                        bw.init=bw.resid.fitted.w.z.mat[j-1,],
                                                        ...))
      } else {
          h$bw <- bw$bw.resid.fitted.w.z[j,]
      }

      g <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                      txdat=z,
                                                      bws=h$bw,
                                                      degree=rep(p, num.z.numeric),
                                                      ...))

      phi <- phi + constant*g$mean
      if (j > ncol(phi.mat)) {
        phi.mat <- .np_iv_history_extend(phi.mat, iterate.max)
        if (!is.null(phi.eval.mat))
          phi.eval.mat <- .np_iv_history_extend(phi.eval.mat, iterate.max)
      }
      phi.mat[,j] <- phi
      phi.deriv.1 <- phi.deriv.1 + constant*g$grad
      phi.deriv.1.list[[j]] <- phi.deriv.1

      if(p >= 2) {
          phi.deriv.2 <- phi.deriv.2 + constant*.np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                                                            txdat=z,
                                                                                            bws=h$bw,
                                                                                            degree=rep(p, num.z.numeric),
                                                                                            deriv=2,
                                                                                            ...))$grad
          phi.deriv.2.list[[j]] <- phi.deriv.2
      }

      stopping.residual <- lf_stopping_residual(phi, bw.resid.w.mat[j,])
      norm.stop[j] <- if(penalize.iteration) {
        j*sum(stopping.residual^2)/NZD_pos(sum(E.y.w^2))
      } else {
        sum(stopping.residual^2)/NZD_pos(sum(E.y.w^2))
      }

      if(!is.null(zeval)) {
          g <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                          txdat=z,
                                                          exdat=zeval,
                                                          bws=h$bw,
                                                          degree=rep(p, num.z.numeric),
                                                          ...))
          phi.eval <- phi.eval + constant*g$mean
          phi.eval.mat[,j] <- phi.eval

          phi.deriv.eval.1 <- phi.deriv.eval.1 + constant*g$grad
          phi.deriv.eval.1.list[[j]] <- phi.deriv.eval.1
          if(p >= 2) {
              phi.deriv.eval.2 <- phi.deriv.eval.2 + constant*.np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                                                                          txdat=z,
                                                                                                          exdat=zeval,
                                                                                                          bws=h$bw,
                                                                                                          degree=rep(p, num.z.numeric),
                                                                                                          deriv=2,
                                                                                                          ...))$grad
              phi.deriv.eval.2.list[[j]] <- phi.deriv.eval.2
          }

      }

      bw.resid.fitted.w.z.mat[j,] <- h$bw

      if (return.weights.phi)
        weight.steps[[j]] <- list(W=T.mat,Z=weight.targets(h$bw,...))

      iterations.evaluated <- j

      ## The number of iterations in LF is asymptotically equivalent
      ## to 1/alpha (where alpha is the regularization parameter in
      ## Tikhonov).  Plus the criterion function we use is increasing
      ## for very small number of iterations. So we need a threshold
      ## after which we can pretty much confidently say that the
      ## stopping criterion is decreasing.  In Darolles et al. (2011)
      ## \alpha ~ O(N^(-1/(min(beta,2)+2)), where beta is the so
      ## called qualification of your regularization method. Take the
      ## worst case in which beta = 0 and then the number of
      ## iterations is ~ N^0.5.

      if(is.null(bw))  {

          if(j > round(sqrt(nrow(z))) && !is.monotone.increasing(norm.stop)) {

              ## If stopping rule criterion increases or we are below stopping
              ## tolerance then break

              if(stop.on.increase && norm.stop[j] > norm.stop[j-1]) {
                  convergence <- "STOP_ON_INCREASE"
                  break()
              }
              if(abs(norm.stop[j-1]-norm.stop[j]) < iterate.diff.tol) {
                  convergence <- "ITERATE_DIFF_TOL"
                  break()
              }

          }

          convergence <- "ITERATE_MAX"

      }

    }

    j <- iterations.evaluated

    ## Trim matrices and lists to the actual number of iterations performed
    if(j < iterate.max) {
        phi.mat <- phi.mat[, 1:j, drop=FALSE]
        if(!is.null(phi.eval.mat)) phi.eval.mat <- phi.eval.mat[, 1:j, drop=FALSE]
        norm.stop <- norm.stop[1:j]
        phi.deriv.1.list <- phi.deriv.1.list[1:j]
        phi.deriv.2.list <- phi.deriv.2.list[1:j]
        if(!is.null(phi.deriv.eval.1.list)) phi.deriv.eval.1.list <- phi.deriv.eval.1.list[1:j]
        if(!is.null(phi.deriv.eval.2.list)) phi.deriv.eval.2.list <- phi.deriv.eval.2.list[1:j]
        bw.resid.w.mat <- bw.resid.w.mat[1:j, , drop=FALSE]
        bw.resid.fitted.w.z.mat <- bw.resid.fitted.w.z.mat[1:j, , drop=FALSE]
    }

    bw.resid.w <- bw.resid.w.mat
    bw.resid.fitted.w.z <- bw.resid.fitted.w.z.mat

    ## Extract minimum, and check for monotone increasing function and
    ## then decreasing (and potentially increasing thereafter) portion
    ## of the stopping function, ignore the initial increasing portion,
    ## and take the min from where the initial inflection point occurs
    ## to the length of norm.stop

    phi.weights <- NULL
    phi.deriv.1.weights <- NULL
    phi.deriv.2.weights <- NULL
    
    phi.eval.weights <- NULL
    phi.deriv.eval.1.weights <- NULL
    phi.deriv.eval.2.weights <- NULL

    if(is.null(bw))  {

      stop.pick <- .npregiv_select_stop_index(norm.stop)
      norm.value <- stop.pick$norm.value
      j <- stop.pick$index

      if(stop.pick$monotone.failure) {
          .np_warning("Stopping rule increases monotonically (consult model$norm.stop):\nThis could be the result of an inspired initial value (unlikely)\nNote: we suggest manually choosing phi.0 and restarting (e.g. instead set `starting.values' to E[E(Y|w)|z])")
          convergence <- "FAILURE_MONOTONE_INCREASING"
      }

      phi <- phi.mat[,j]
      if(num.z.numeric > 0L) phi.deriv.1 <- phi.deriv.1.list[[j]]
      if(p>=2) phi.deriv.2 <- phi.deriv.2.list[[j]]
      if(!is.null(zeval)) {
          phi.eval <- phi.eval.mat[,j]
          if(num.z.numeric > 0L) phi.deriv.eval.1 <- phi.deriv.eval.1.list[[j]]
          if(p>=2) phi.deriv.eval.2 <- phi.deriv.eval.2.list[[j]]
      }
      if(j == iterate.max) .np_warning("iterate.max reached: increase iterate.max or inspect norm.stop vector")      
    } else {
        ## bw passed in, set j to norm.index, push out weights etc.
        j <- bw$norm.index
        phi <- phi.mat[,j]
        if(num.z.numeric > 0L) phi.deriv.1 <- phi.deriv.1.list[[j]]
        if(p>=2) phi.deriv.2 <- phi.deriv.2.list[[j]]
        if(!is.null(zeval)) {
            phi.eval <- phi.eval.mat[,j]
            if(num.z.numeric > 0L) phi.deriv.eval.1 <- phi.deriv.eval.1.list[[j]]
            if(p>=2) phi.deriv.eval.2 <- phi.deriv.eval.2.list[[j]]
        }
        norm.value <- norm.stop/seq_along(norm.stop)
        convergence <- "BANDWIDTH_REPLAY"
    }
    
    if (return.weights.phi) {
      maps <- .np_iv_weight_replay(length(y),NROW(zeval),T.mat.r,weight.start,
        weight.steps,j,start.from=="EEywz",smooth.residuals,constant,
        return.weights.phi.deriv.1,return.weights.phi.deriv.2)
      phi.weights <- maps[[1L]]
      phi.deriv.1.weights <- maps[[2L]]
      phi.deriv.2.weights <- maps[[3L]]
      phi.eval.weights <- maps[[4L]]
      phi.deriv.eval.1.weights <- maps[[5L]]
      phi.deriv.eval.2.weights <- maps[[6L]]
    }

    ret <- list(phi=phi,
                phi.mat=phi.mat,
                phi.deriv.1=as.matrix(phi.deriv.1),
                phi.deriv.2=if(!is.null(phi.deriv.2)){as.matrix(phi.deriv.2)}else{NULL},
                phi.weights=phi.weights,
                phi.deriv.1.weights=phi.deriv.1.weights,
                phi.deriv.2.weights=phi.deriv.2.weights,
                phi.eval=phi.eval,
                phi.eval.mat=phi.eval.mat,
                phi.deriv.eval.1=if(!is.null(phi.deriv.eval.1)){as.matrix(phi.deriv.eval.1)}else{NULL},
                phi.deriv.eval.2=if(!is.null(phi.deriv.eval.2)){as.matrix(phi.deriv.eval.2)}else{NULL},
                phi.eval.weights=phi.eval.weights,
                phi.deriv.eval.1.weights=phi.deriv.eval.1.weights,
                phi.deriv.eval.2.weights=phi.deriv.eval.2.weights,
                norm.index=j,
                norm.stop=norm.stop,
                norm.value=norm.value,
                convergence=convergence,
                starting.values.phi=starting.values.phi,
                return.weights.phi=return.weights.phi,
                bw.E.y.w=bw.E.y.w,
                bw.E.y.z=bw.E.y.z,
                bw.resid.w=as.matrix(bw.resid.w),
                bw.resid.fitted.w.z=as.matrix(bw.resid.fitted.w.z),
                call=cl,
                y=y,
                z=z,
                w=w,
                x=x,
                zeval=zeval,
                xeval=xeval,
                p=p,
                bws=list(E.y.w=bw.E.y.w,
                         E.y.z=bw.E.y.z,
                         resid.w=as.matrix(bw.resid.w),
                         resid.fitted.w.z=as.matrix(bw.resid.fitted.w.z)),
                smoothing.spec=smoothing.spec,
                stage.specs=list(
                  w=.np_iv_stage_spec("w", smoothing.spec, w),
                  z=.np_iv_stage_spec("z", smoothing.spec, z)),
                trainiseval=trainiseval,
                nmulti=nmulti,
                method=method,
                ptm=proc.time() - ptm.start)
    class(ret) <- "npregiv"
    ret

  }
  })
  if (identical(result$method, "Landweber-Fridman") && isTRUE(result$p == 0L) &&
      result$norm.index < length(result$norm.stop))
    record$reported.slope.index <- result$norm.index
  result$iv.record <- record
  if (se) {
    # Only the final equation belongs to the fixed-tuning influence map.
    # Its projection is local to this fit, never part of the saved object.
    system <- if (matrix.free && .np_iv_mf_needed(length(y))) inverse.operator
    result <- .np_iv_fit_se(result, system, if (ranked) projection)
  }
  return(result)

}

print.npregiv <- function(x, ...) {
  print(summary.npregiv(x, ...))
  invisible(x)
}

summary.npregiv <- function(object, ...) {
  ans <- .np_iv_summary_payload(object, derivative = FALSE)
  support <- object[["iv.record"]][["effects"]][["support"]]
  if (!is.null(support)) ans$effect.support <- support
  class(ans) <- "summary.npregiv"
  ans
}

.np_iv_interval_errors <- function(errors) {
  identical(errors, "asymptotic") || identical(errors, "bootstrap")
}

# Interval controls never select a method implicitly.
.np_iv_plot_inference <- function(supplied) {
  if (identical(supplied, list(errors = "none"))) return(list())
  if (length(supplied) && !.np_iv_interval_errors(supplied[["errors"]]))
    stop("IV interval controls require asymptotic or bootstrap errors", call. = FALSE)
  supplied
}

# Resolve omissions without adding controls to the recorded user call.
.np_iv_estimate_center <- function(supplied) {
  !"center" %in% names(supplied) || identical(supplied[["center"]], "estimate")
}

.np_iv_bootstrap_law <- function(supplied) {
  if ("bootstrap" %in% names(supplied)) supplied[["bootstrap"]] else "inid"
}

# Match the analytic provider before checking eligibility. Factor levels
# and factor contrasts have their own exact center requirements.
.np_iv_analytic_center <- function(supplied) {
  if (!"center" %in% names(supplied)) return("estimate")
  center <- supplied[["center"]]
  if (!is.character(center) || is.object(center) || !is.null(dim(center)) ||
      length(center) != 1L || is.na(center))
    stop("center must specify one value", call. = FALSE)
  match.arg(center[[1L]], c("estimate", "bias-corrected"))
}

.np_plot_validate_npregiv_call <- function(call,
                                           method_args,
                                           context,
                                           dots_call = NULL,
                                           interval.errors = NULL) {
  call.args <- as.list(call)[-1L]
  arg.names <- names(call.args)
  if (is.null(arg.names))
    arg.names <- rep.int("", length(call.args))

  dot.names <- .np_plot_dot_names(dots_call)
  if (any(!nzchar(dot.names)))
    stop(sprintf("unnamed plot arguments are not supported for %s", context),
         call. = FALSE)
  duplicate.names <- unique(dot.names[duplicated(dot.names)])
  if (length(duplicate.names))
    stop(sprintf("plot argument supplied more than once: %s",
                 paste(duplicate.names, collapse = ", ")),
         call. = FALSE)

  supplied <- unique(c(arg.names[nzchar(arg.names)],
                       dot.names[nzchar(dot.names)]))
  if ("plot.data" %in% supplied)
    stop("plot.data has been removed; use data.overlay", call. = FALSE)
  if ("deriv" %in% supplied)
    stop("deriv has been removed; use gradients", call. = FALSE)
  if ("phi" %in% supplied) {
    replacement <- if (identical(context, "plot.npregivderiv"))
      "; use gradients = FALSE" else ""
    stop(paste0("phi is not a supported IV plot argument", replacement),
         call. = FALSE)
  }

  allowed <- unique(c("x", method_args, .np_plot_graphics_arg_names()))
  bad <- setdiff(arg.names[nzchar(arg.names)], allowed)
  # Only interval-capable callers opt in. Check raw and expanded names before forcing the
  # errors promise. Already accepted calls (including wrappers) stay lazy.
  if (identical(bad, "legend") && "errors" %in% dot.names &&
      sum(dot.names == "legend") == 1L &&
      all(dot.names %in% c(allowed, "legend")) &&
      .np_iv_interval_errors(interval.errors))
    return(invisible(NULL))
  .np_plot_stop_unused_args(bad, allowed)
  invisible(NULL)
}

plot.npregiv <- function(x,
                         gradients = FALSE,
                         data.overlay = TRUE,
                         data.rug = FALSE,
                         output = c("plot", "data", "plot-data"),
                         ..., plot.vars = NULL, neval = NULL, slope.method = "reported") {
  .np_plot_check_public_names(.np_plot_dot_names(substitute(list(...))[-1L]))
  inference.args <- .np_iv_continuous_controls()
  matched.call <- match.call(expand.dots = FALSE)
  .np_plot_validate_npregiv_call(
    sys.call(),
    method_args = c("gradients", "data.overlay", "data.rug", "output", "plot.vars", "neval", "slope.method", inference.args),
    context = "plot.npregiv",
    dots_call = matched.call[["..."]],
    interval.errors = ...elt(match("errors", names(matched.call[["..."]])))
  )
  dots <- list(...)
  supplied <- .np_iv_plot_inference(dots[names(dots) %in% inference.args])
  graphics <- dots[!names(dots) %in% inference.args]
  if (!length(graphics)) graphics <- list()
  if (!identical(slope.method, "reported") && !identical(slope.method, "differentiated"))
    stop('slope.method must be "reported" or "differentiated".', call. = FALSE)
  continuous <- FALSE
  if (length(supplied)) {
    axis <- if (is.null(plot.vars)) 1L else plot.vars
    z <- as.data.frame(x[["z"]])
    continuous <- length(axis) == 1L && !is.na(axis) &&
      ((is.numeric(axis) && axis >= 1 && axis <= ncol(z) && axis == floor(axis)) ||
       (is.character(axis) && axis %in% names(z))) && is.numeric(z[[axis]])
  }
  analytic <- continuous && identical(supplied$errors, "asymptotic")
  difference <- slope.method == "differentiated" && !length(supplied)
  if (difference && !is.null(x[["iv.shape.display"]]))
    stop("The saved IV shape certificate does not apply to a differentiated curve.",call.=FALSE)
  if (difference && !isTRUE(gradients))
    stop("Differentiating a continuous IV level requires gradients=TRUE.",call.=FALSE)
  if (!difference && slope.method == "differentiated" &&
      !(continuous && (identical(supplied$bootstrap, "inid") ||
          .np_iv_estimate_center(supplied) && identical(supplied$errors,"bootstrap"))) && !analytic)
    stop("The differentiated slope requires continuous IV independent pairs bands.", call. = FALSE)
  if (analytic && .np_iv_analytic_center(supplied) == "bias-corrected")
    stop("Analytic bands for the moment-corrected continuous IV curve are unavailable: weaker-instrument validation failed. Use center = \"estimate\" for the regularized fit.", call. = FALSE)
  explicit.slope <- !missing(slope.method)
  run <- function() {
    if (continuous && !analytic)
      return(.np_iv_continuous_bands(x, "npregiv", gradients, supplied, graphics,
        match.arg(output, c("plot", "data", "plot-data")), data.overlay, data.rug, neval, plot.vars,
        if (explicit.slope) slope.method))
    spec <- .np_iv_plot_spec(
      object = x,
      family = "npregiv",
      gradients = gradients,
      data_overlay = data.overlay,
      data_rug = data.rug,
      dots = graphics, plot.vars = plot.vars, neval = neval,
      keep.sites = length(supplied) > 0L
    )
    output <- match.arg(output, c("plot", "data", "plot-data"))
    contrast <- !is.null(spec[["contrast"]])
    if (contrast && (explicit.slope ||
        ("center" %in% names(supplied) && !identical(supplied$center, "estimate"))))
      stop("IV factor contrasts refer to the regularized fit. Use center = 'estimate' without slope.method.", call.=FALSE)
    # A level slice and a first difference have different comparison
    # families. Only a typed slice carries its complete evaluation profile.
    slice <- !contrast && !is.null(spec$sites) && .np_iv_estimate_center(supplied)
    if (slice && identical(supplied$errors,"bootstrap"))
      return(.np_iv_ordinary_bands(x,"npregiv",gradients,supplied,graphics,output,
        data.overlay,data.rug,neval,plot.vars,if (explicit.slope) slope.method,spec))
    if (contrast && identical(supplied$errors,"bootstrap"))
      return(.np_iv_effect_boot(x, spec, supplied, graphics, output))
    if (identical(supplied$errors, "asymptotic") && (isTRUE(spec$continuous) || contrast || slice)) {
      if (!analytic && !contrast && .np_iv_analytic_center(supplied) == "bias-corrected")
        stop("Analytic bands for the moment-corrected continuous IV curve are unavailable: weaker-instrument validation failed. Use center = \"estimate\" for the regularized fit.", call. = FALSE)
      return(.np_iv_asymptotic_bands(x, spec, supplied, graphics, output,
        if (explicit.slope) slope.method))
    }
    if (length(supplied)) return(.np_iv_factor_bands(x, spec, supplied, graphics, output))
    if (difference) {
      s <- .np_iv_tuning(x,"npregiv")
      at <- spec$curve.args$x
      h <- .np_iv_difference_step(s,at,gradients)
      spec$curve.args$y <- .np_iv_ordinary_value(s,at,TRUE,step=h)
    }
    result <- .np_iv_saved_slice(spec)
    if (difference) {
      result$request$slope_method <- slope.method
      result$request$supplied <- unique(c(result$request$supplied,"slope.method"))
      result$request$argument_origin$supplied <- result$request$supplied
      result$targets$label <- "Differentiated regularized IV level"
    }
    if (contrast) {
      result$panels[[1L]]$display <- .np_iv_effect_display(spec, graphics)
      if (!identical(output, "data")) plot(result)
      if (identical(output, "plot")) return(invisible(NULL))
      return(result)
    }
    if (!identical(output, "data")) .np_iv_plot_render(spec)
    if (identical(output, "plot")) invisible(NULL) else result
  }
  if (!length(supplied)) return(run())
  .np_iv_plot_progress(supplied$errors, run())
}

# One invocation owns its training designs. The response and bandwidth
# do not enter the basis. Cache only the training roles and derivative
# orders used in this invocation. External evaluation remains streamed.
.np_iv_design_cache <- function(controls) {
  force(controls)
  saved <- list()
  function(xdat,degree,exdat=NULL,gradient.vec=NULL) {
    if (!is.null(exdat) && !identical(xdat,exdat))
      return(.np_iv_level_design(controls,xdat=xdat,exdat=exdat,
                                  degree=degree,gradient.vec=gradient.vec))
    key <- list(xdat,degree,gradient.vec)
    for (entry in saved)
      if (identical(entry$key,key)) return(entry$W)
    W <- .np_iv_level_design(controls,xdat=xdat,degree=degree,gradient.vec=gradient.vec)
    saved[[length(saved)+1L]] <<- list(key=key,W=W)
    W
  }
}

# Use the same zero-ridge fitted space for the search and the estimate.
# Reweight the original observations, dropping only the requested LOO
# occurrence. The original positive-ridge equation remains untouched.
.np_iv_polynomial_repair <- function(x, W, kernel) {
  if (ncol(W)<3L || ncol(x)!=1L || !is.numeric(x[[1L]]) ||
      (!is.null(kernel[["bwtype"]]) && !identical(kernel$bwtype,"fixed")) ||
      (!is.null(kernel[["ckerorder"]]) && kernel$ckerorder!=2L) ||
      (!is.null(kernel[["ckertype"]]) && kernel$ckertype!="gaussian") ||
      (!is.null(kernel[["ckerbound"]]) && kernel$ckerbound!="none")) return(NULL)
  # Stage preparation stays lazy. A regularized row must never require
  # an independently identifiable full-rank unregularized system.
  compute <- NULL
  function(h,y,at,loo=FALSE,trace=FALSE) {
    if (!length(at)) return(NULL)
    if (is.null(compute)) compute <<- .np_iv_calibration_frame(x,W,kernel)
    compute(h,y,at,loo,trace)
  }
}

.np_iv_calibration_frame <- function(x,W,kernel) {
  n <- nrow(W)
  p <- ncol(W)-1L
  z <- x[[1L]]
  span <- diff(range(z))
  if (!is.finite(span) || span<=0)
    .np_iv_unresolved("Unresolved IV polynomial basis")
  # Precondition the unpenalised complete univariate span only. Scaling
  # by the training range avoids cancellation from a distant origin.
  t <- (z-mean(range(z)))*(2/span)
  # Three-term Chebyshev recurrence, followed by a discrete QR.
  # This is an internal coordinate change in the complete scalar span.
  Z <- matrix(1,n,p+1L)
  Z[,2L] <- t
  for (k in 2:p) Z[,k+1L] <- 2*t*Z[,k]-Z[,k-1L]
  frame <- .np_iv_glp_frame(Z)
  rm(Z)
  X <- frame$X
  # Pack just the distinct upper triangle once. BLAS can then form
  # a full panel of transformed moments at once, without changing
  # the original rank decision. Rank-sensitive cells use weighted QR.
  q <- ncol(X)
  tri <- which(upper.tri(matrix(FALSE,q,q),diag=TRUE),arr.ind=TRUE)
  id <- matrix(0L,q,q)
  id[tri] <- seq_len(nrow(tri))
  id[lower.tri(id)] <- t(id)[lower.tri(id)]
  packed <- if (as.double(n)*nrow(tri)<=524288)
    X[,tri[,1L],drop=FALSE]*X[,tri[,2L],drop=FALSE]
  schema <- list(xdati=untangle(x),xnames=names(x),ydati=untangle(as.data.frame(W)))
  kernel.args <- c(schema,kernel[setdiff(names(kernel),"bandwidth.divide")])
  function(h,y,at,loo,trace) {
    fit <- numeric(length(at))
    lev <- if (trace) numeric(length(at))
    if (!is.null(packed)) rhs <- X*drop(y)
    bw <- do.call(kbandwidth,c(list(bw=h),kernel.args))
    for (i in .np_iv_chunks(seq_along(at),.np_iv_mf_width(n))) {
      ix <- at[i]
      K <- npksum.default(txdat=x,exdat=x[ix,,drop=FALSE],bws=bw,
        return.kernel.weights=TRUE,bandwidth.divide=kernel$bandwidth.divide,
        .np.internal.bandwidth.divide.weights=kernel$bandwidth.divide)$kw
      K <- matrix(K,n)
      if (loo) K[cbind(ix,seq_along(i))] <- 0
      need <- rep(TRUE,length(i))
      local <- logical(length(i))
      B <- matrix(0,q,length(i))
      if (!is.null(packed)) {
        G <- array(crossprod(packed,K)[id,,drop=FALSE],c(q,q,length(i)))
        b <- crossprod(rhs,K)
        get <- .np_iv_factor_at(G,0,diag(q))
        for (j in seq_along(i)) {
          f <- get(j)
          size <- if (is.null(f)) Inf else max(abs(G[,,j]))*max(abs(f$inverse))*q*q
          if (size>=1/(n*.Machine$double.eps)) local[j] <- TRUE
          if (size>=1/sqrt(.Machine$double.eps)) next
          need[j] <- FALSE
          B[,j] <- f$inverse%*%b[,j]
          if (trace) lev[i[j]] <- K[ix[j],j]*drop(X[ix[j],]%*%f$inverse%*%X[ix[j],])
        }
      }
      if (is.null(packed)) {
        # Without the product bank check one small Gram at a time.
        for (j in seq_along(i)) {
          rc <- rcond(crossprod(X,X*K[,j]))
          local[j] <- !isTRUE(rc>n*.Machine$double.eps)
        }
      }
      need[local] <- FALSE
      if (any(need)) {
        B[,need] <- .Call(C_np_iv_case_qr,X,K[,need,drop=FALSE],as.double(y),rep(FALSE,sum(need)))
        if (trace) for (j in which(need)) {
          b <- qr(X*sqrt(K[,j]),LAPACK=TRUE)
          lev[i[j]] <- sum(qr.Q(b)[ix[j],]^2)
        }
      }
      fit[i] <- rowSums(X[ix,,drop=FALSE]*t(B))
      # The requested scalar span is unchanged. Use exactly the local
      # pivots and independent rank checks used for influence rows.
      for (j in which(local)) {
        cell <- .np_iv_rank_local(z,z[ix[j]],K[,j],p)
        row <- cell$sw*cell$dual[,1L]
        fit[i[j]] <- sum(row*y)
        if (trace) lev[i[j]] <- row[ix[j]]
      }
      .np_iv_hat_pulse()
    }
    list(fit=fit,lev=lev)
  }
}

# Share the preconditioner and distinct products across all calibration
# objectives on this design. Do not retain responses or fitted systems.
.np_iv_calibration_cache <- function() {
  frames <- list()
  function(x,W,kernel) {
    key <- list(x,W,kernel)
    for (entry in frames)
      if (identical(key,entry$key)) return(entry$fn)
    fn <- .np_iv_polynomial_repair(x,W,kernel)
    frames[[length(frames)+1L]] <<- list(key=key,fn=fn)
    fn
  }
}
