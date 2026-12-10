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

## p: order of the local polynomial kernel estimator (p=0 is local
##    constant, p=1 local linear etc.)

## This function returns a list with at least the following elements:

## phi: the IV estimator of phi(z)
## convergence: a character string indicating whether/why iteration terminated

npregiv <- function(y, ...) {
  if ("bws" %in% ...names() && (missing(y) || !inherits(y, "formula"))) {
    args <- list(...)
    tuning <- args[["bws"]]
    args[["bws"]] <- NULL
    if (missing(y)) return(.np_iv_refit(tuning, "npregiv", args = args, call = match.call()))
    return(.np_iv_refit(tuning, "npregiv", y, args, match.call()))
  }
  .np_iv_native_data_preflight(substitute(y), substitute(list(...))[-1L], parent.frame())
  UseMethod("npregiv")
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
                    p=1,
                    penalize.iteration=TRUE,
                    random.seed=42,
                    return.weights.phi=FALSE,
                    return.weights.phi.deriv.1=FALSE,
                    return.weights.phi.deriv.2=FALSE,
                    smooth.residuals=TRUE,
                    start.from=c("Eyz","EEywz"),
                    starting.values=NULL,
                    stop.on.increase=TRUE,
                    regtype=NULL,
                    degree=NULL,
                    nomad=FALSE,
                    ...) {
  .np_reject_native_data(substitute(list(...))[-1L])

  .npRmpi_require_active_slave_pool(where = "npregiv()")
  .np_iv_require_fixed_bandwidth(...)
  if (.npRmpi_autodispatch_active()) {
    dispatch.call <- match.call()
    dispatch.call[[1L]] <- quote(npregiv)
    return(.npRmpi_autodispatch_call(dispatch.call, parent.frame(), owner.name = "npregiv.default"))
  }

  ptm.start <- proc.time()
  p.missing <- missing(p)
  cl <- match.call()
  cl[[1L]] <- quote(npregiv)
  if(any(c("data", "newdata", "subset", "na.action") %in% names(cl)))
    stop("data, newdata, subset, and na.action require the formula interface",
         call. = FALSE)
  smoothing.spec <- .np_iv_resolve_npregiv_smoothing(
    p = p,
    p.missing = p.missing,
    regtype = regtype,
    degree = degree,
    nomad = nomad
  )
  p <- smoothing.spec$p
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

  ## Samuele indicates alternate form for estimator (visit to SUNY
  ## Stony Brook Feb 24 2015) that can be used with evaluation
  ## data. There is no need to carry around two versions of the same
  ## function, so with some thought we could jettison the above and
  ## use this throughout.

  tikh.eval <- function(alpha,CZ,CY,CY.eval,r,cholesky=FALSE){
    if(cholesky) {
        return(CY.eval%*%chol2inv(chol(diag(alpha, nrow(CY)) + CZ%*%CY)) %*% r)
    } else {
        return(CY.eval%*%solve(diag(alpha, nrow(CY)) + CZ%*%CY, r))
    }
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

  ittik <- function(alpha,CZ,CY,Cr.r,r,cholesky=FALSE) {
      if(cholesky) {
          invmat <- chol2inv(chol(diag(alpha, nrow(CY)) + CY%*%CZ))
      } else {
          invmat <- solve(diag(alpha, nrow(CY)) + CY%*%CZ)
      }
      invmat.Cr.r <- invmat %*% Cr.r
      phi <- invmat.Cr.r + alpha * invmat %*% invmat.Cr.r
      return(sum((CZ%*%phi - r)^2)/NZD(alpha))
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

  Kmat.lp <- function(deriv=0,
                      deriv.index=1L,
                      mydata.train=NULL,
                      mydata.eval=NULL,
                      bws=NULL,
                      p=0,
                      shrink=TRUE,
                      warning.immediate=TRUE,
                      # Bandwidth search owns these controls. Keep them out of kernel sums.
                      bwmethod, debug, bw.init,
                      ...) {

      ## 14/1/15, Toulouse - note that the weights herein ** DO NOT **
      ## shrink towards the lc estimator (neither for the function nor
      ## derivatives), unlike the function returned in
      ## glpreg(). However, they all appear to agree with the previous
      ## Kmat.lp with ** also ** did not shrink towards the lc
      ## estimator. This is noticeably faster, which ought to render
      ## Tikhonov faster as well.

      ## Basic error checking...

      if(is.null(mydata.train)) stop("You must provide training data")
      if(is.null(mydata.eval)) mydata.eval <- mydata.train
      if(is.null(bws)) stop("You must provide bandwidths")

      n.train=nrow(mydata.train)
      n.eval=nrow(mydata.eval)

      X.train <- as.data.frame(mydata.train)
      X.eval <- as.data.frame(mydata.eval)

      ## Check whether it appears that training and evaluation data are
      ## conformable...

      if(ncol(X.train)!=ncol(X.eval))
          stop("Error: training and evaluation data have unequal number of columns\n")

      X.col.numeric <- vapply(seq_len(ncol(X.train)), function(i) is.numeric(X.train[,i]), logical(1))

      ## k represents the number of numeric regressors, this will return
      ## zero if there are none

      k <- ncol(as.data.frame(X.train[,X.col.numeric]))

      if(deriv > 0 &&
         (length(deriv.index) != 1L || !is.numeric(deriv.index) ||
          is.na(deriv.index) || deriv.index != as.integer(deriv.index) ||
          deriv.index < 1L || deriv.index > k)) {
          stop("deriv.index must identify one continuous predictor")
      }

      derivative.order <- if(deriv > 0) {
        .np_iv_partial_orders(k, deriv)[, as.integer(deriv.index)]
      } else {
        integer(k)
      }

      if(k > 0) {
          X.train.numeric <- as.data.frame(X.train[,X.col.numeric])
          X.eval.numeric <- as.data.frame(X.eval[,X.col.numeric])
      }

      if(deriv<0||deriv>2)
          stop(paste("Error: deriv= (integer) is invalid\n[min = ", 0, ", max = ",  p, "]\n",sep=""))

      if(length(p) != 1) {
          p <- p[1]
      }

      if(p < 0)
          stop(paste("Error: p (order of polynomial) must be a non-negative integer\np is (", p, ")\n",sep=""))

      K.x <- .np_iv_kernel_activity(max(NROW(X.train), NROW(X.eval)), npksum(txdat=X.train,
                    exdat=X.eval,
                    bws=bws,
                    return.kernel.weights=TRUE,
                    ...))$kw

      if(p==0) {

          ## No shrinking necessary for local constant estimator

          if(deriv==0) {

              Kmat <- t(K.x)/NZD(rowSums(t(K.x)))

          } else if(deriv==1) {

              derivative.operator <- rep.int("normal", ncol(X.train))
              target.column <- which(X.col.numeric)[as.integer(deriv.index)]
              derivative.operator[target.column] <- "derivative"
              K.x.deriv <- .np_iv_kernel_activity(max(NROW(X.train), NROW(X.eval)), npksum(txdat=X.train,
                                  exdat=X.eval,
                                  bws=bws,
                                  return.kernel.weights=TRUE,
                                  operator=derivative.operator,
                                  ...))$kw/NZD(bws[target.column])

              rSk <- NZD(rowSums(t(K.x)))

              Kmat <- t(K.x.deriv)/NZD(rSk)-t(K.x)/NZD(rSk)*(rowSums(t(K.x.deriv))/NZD(rSk))

          }

      }

      if(p > 0) {

          ## Re-use this matrix, shrinking occurs here

          W.z <- W.lp(xdat=X.train.numeric,
                             degree=rep(p,NCOL(X.train.numeric)))

          if(is.null(mydata.eval)) {
              ## Guess we could avoid copy with conditional statement below using either W.z or W.z.eval
              W.z.eval <- W.z
          } else {
              W.z.eval <- W.lp(xdat=X.train.numeric,
                                      exdat=as.data.frame(X.eval.numeric),
                                      degree=rep(p,NCOL(X.train.numeric)))
          }

          nc <- ncol(W.z)

          WzkWz.inv <- list()

          for(i in seq_len(ncol(K.x))) {

              WzkWz.inv.try <- tryCatch(as.matrix(chol2inv(chol(t(W.z)%*%(K.x[,i]*W.z)))),
                                        error = function(e){
                                            return(matrix(FALSE,nc,nc))
                                        })

              if(WzkWz.inv.try[1,1]!=FALSE) {
                  WzkWz.inv[[i]] <- WzkWz.inv.try
              } else {

                  if(shrink==FALSE) {

                      ## If we do not explicitly engage ridging then we do not fail
                      ## and terminate, rather, we return NA when Wmat.sum is
                      ## singular

                      Kmat <- NA

                  } else {

                      ## Ridging

                      epsilon <- 1/n.train
                      ridge <- 0

                      while(tryCatch(as.matrix(chol2inv(chol((chol(t(W.z)%*%(K.x[,i]*W.z)+diag(rep(ridge,nc))))))),
                                     error = function(e){
                                         return(matrix(FALSE,nc,nc))
                                     })[1,1]==FALSE) {
                          ridge <- ridge + epsilon
                      }

                      WzkWz.inv[[i]] <- as.matrix(chol2inv(chol(t(W.z)%*%(K.x[,i]*W.z)+diag(rep(ridge,nc)))))

                      .np_warning(paste("Ridging obs. ", i, ", ridge = ", signif(ridge,6),sep=""),
                              immediate.=warning.immediate,
                              call.=!warning.immediate)

                  }

              }

          }
      }

      if(p==1) {

          if(deriv==0) {
              Kmat <- matrix(NA, n.eval, n.train)
              for(i in seq_len(n.eval)) {
                  Kmat[i,] <- W.z.eval[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%t(W.z)*K.x[,i]
              }
          }
          if(deriv==1) {
              W.z.deriv.1 <- W.lp(xdat=X.train.numeric,
                                         exdat=as.matrix(X.eval.numeric),
                                         degree=rep(p,NCOL(X.train.numeric)),
                                         gradient.vec=derivative.order)

              Kmat <- matrix(NA, n.eval, n.train)
              for(i in seq_len(n.eval)) {
                  Kmat[i,] <- W.z.deriv.1[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%t(W.z)*K.x[,i]
              }
          }

      }

      if(p >= 2) {

          Kmat <- matrix(NA, n.eval, n.train)
          if(deriv==0) {
              for(i in seq_len(n.eval)) {
                  Kmat[i,] <- W.z.eval[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%t(W.z)*K.x[,i]
              }
          }


          if(deriv==1) {

              W.z.deriv.1 <- W.lp(xdat=X.train.numeric,
                                         exdat=as.matrix(X.eval.numeric),
                                         degree=rep(p,NCOL(X.train.numeric)),
                                         gradient.vec=derivative.order)

              for(i in seq_len(n.eval)) {
                  Kmat[i,] <- W.z.deriv.1[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%t(W.z)*K.x[,i]
              }

          }

          if(deriv==2) {

              W.z.deriv.2 <- W.lp(xdat=X.train.numeric,
                                         exdat=as.matrix(X.eval.numeric),
                                         degree=rep(p,NCOL(X.train.numeric)),
                                         gradient.vec=derivative.order)

              for(i in seq_len(n.eval)) {
                  Kmat[i,] <- W.z.deriv.2[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%t(W.z)*K.x[,i]
              }

          }

      }

      return(Kmat)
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

  tikh.partial.values <- function(partials, alpha, CZ, CY, r) {
    values <- vapply(partials, function(CY.eval) {
      as.vector(tikh.eval(alpha, CZ=CZ, CY=CY, CY.eval=CY.eval, r=r))
    }, numeric(nrow(partials[[1L]])))
    values <- matrix(values, nrow=nrow(partials[[1L]]), ncol=length(partials))
    if(length(partials) > 1L) colnames(values) <- names(partials)
    values
  }

  tikh.partial.weights <- function(partials, inverse.operator, response.map) {
    weights <- lapply(partials, function(partial) {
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
    if(p>0 && (any(deriv < 0) || any(deriv > degree)))
      stop("deriv must lie between 0 and degree")

    miss.ex = missing(exdat)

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

      grad <- gradients(.npreg_complete(tydat=tydat,
                              txdat=txdat,
                              exdat = exdat,
                              bws = bws,
                              ukertype=ukertype,
                              okertype=okertype,
                              gradients=TRUE,
                              ...))
      grad <- matrix(as.numeric(grad), nrow=n.eval, ncol=num.numeric)
      if(num.numeric > 1L) colnames(grad) <- names(txdat)[txdat.numeric]

      return(list(mean = mhat,
                  grad = grad))

    } else {

      W <- W.lp(xdat=txdat,
                       degree=degree)

      W.eval <- W.lp(xdat=txdat,
                            exdat=exdat,
                            degree=degree)

      partial.orders <- .np_iv_partial_orders(num.numeric, deriv)
      W.eval.deriv <- lapply(seq_len(num.numeric), function(variable) {
        W.lp(xdat=txdat,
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

      coef.mat <- matrix(maxPenalty, ncol(W), n.eval)
      ridge.grid <- npRidgeSequenceAdditive(n.train = n.eval, cap = 1.0)
      ridge <- rep.int(ridge.grid[1L], n.eval)
      ridge.idx <- rep.int(1L, n.eval)
      ridge.lc.mean <- double(n.eval)
      doridge <- rep.int(TRUE, n.eval)

      nc <- dim(tww)[1L]
      I.nc <- diag(nc)

      ## Test for singularity of the local polynomial (regtype = "lp")
      ## estimator, shrink the mean towards the local constant mean.

      while(any(doridge)){
        iloo <- seq_len(n.eval)[doridge]
        for(i in iloo) {
          doridge[i] <- FALSE
          ridge.lc.mean[i] <- tyw[1,i][1]/NZD(tww[,,i][1,1])
          coef.mat[,i] <- tryCatch(chol2inv(chol(tww[,,i] + ridge[i]*I.nc))%*%tyw[,i],
                                   error = function(e){
                                     ridge.idx[i] <- ridge.idx[i] + 1L
                                     if (ridge.idx[i] <= length(ridge.grid)) {
                                       ridge[i] <- ridge.grid[ridge.idx[i]]
                                       doridge[i] <- TRUE
                                     }
                                     return(rep(maxPenalty,nc))
                                   })
        }
      }

      ridge.alpha <- pmin(1.0, ridge)
      mhat <- sapply(seq_len(n.eval), function(i) {
        (1 - ridge.alpha[i]) * W.eval[i,, drop = FALSE] %*% coef.mat[,i] +
          ridge.alpha[i] * ridge.lc.mean[i]
      })

      grad <- vapply(seq_len(num.numeric), function(variable) {
        vapply(seq_len(n.eval), function(i) {
          W.eval.deriv[[variable]][i,-1,drop=FALSE] %*% coef.mat[-1,i]
        }, numeric(1))
      }, numeric(n.eval))
      grad <- matrix(grad, nrow=n.eval, ncol=num.numeric)
      if(num.numeric > 1L) colnames(grad) <- names(txdat)[txdat.numeric]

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
                             ...) {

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

        mean.loo <- rep(maxPenalty, n)
        ridge.grid <- npRidgeSequenceAdditive(n.train = n, cap = 1.0)
        ridge <- rep.int(ridge.grid[1L], n)
        ridge.idx <- rep.int(1L, n)
        ridge.lc.mean <- double(n)
        doridge <- rep.int(TRUE, n)

        nc <- ncol(tww[,,1])

        ## Test for singularity of the local polynomial (regtype = "lp")
        ## estimator, shrink the mean towards the local constant mean.

        while(any(doridge)){
          iloo <- seq_len(n)[doridge]
          for(i in iloo) {
            doridge[i] <- FALSE
            ridge.lc.mean[i] <- tyw[1,i][1]/NZD(tww[,,i][1,1])
            mean.i <- W[i,, drop = FALSE] %*% tryCatch(chol2inv(chol(tww[,,i]+diag(rep(ridge[i],nc))))%*%tyw[,i],
                                                       error = function(e){
                                                         ridge.idx[i] <- ridge.idx[i] + 1L
                                                         if (ridge.idx[i] <= length(ridge.grid)) {
                                                           ridge[i] <- ridge.grid[ridge.idx[i]]
                                                           doridge[i] <- TRUE
                                                         }
                                                         return(rep(maxPenalty,nc))
                                                       })
            alpha.i <- min(1.0, ridge[i])
            mean.loo[i] <- (1 - alpha.i) * mean.i + alpha.i * ridge.lc.mean[i]
          }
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
                              ...) {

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

        ghat <- trH.comp <- rep(maxPenalty, n)
        ridge.grid <- npRidgeSequenceAdditive(n.train = n, cap = 1.0)
        ridge <- rep.int(ridge.grid[1L], n)
        ridge.idx <- rep.int(1L, n)
        ridge.lc.mean <- double(n)
        doridge <- rep.int(TRUE, n)

        nc <- ncol(tww[,,1])

        ## Test for singularity of the local polynomial (regtype = "lp")
        ## estimator, shrink the mean towards the local constant mean.

        while(any(doridge)){
          ii <- seq_len(n)[doridge]
          for(i in ii) {
            doridge[i] <- FALSE
            ridge.lc.mean[i] <- tyw[1,i][1]/NZD(tww[,,i][1,1])
            # Use the same inverse for the fit and its diagonal leverage.
            inverse <- NULL
            ghat.i <- W[i,, drop = FALSE] %*% tryCatch({
              inverse <- chol2inv(chol(tww[,,i] + diag(rep(ridge[i], nc))))
              inverse %*% tyw[,i]
            }, error = function(e) {
              ridge.idx[i] <- ridge.idx[i] + 1L
              if (ridge.idx[i] <= length(ridge.grid)) {
                ridge[i] <- ridge.grid[ridge.idx[i]]
                doridge[i] <- TRUE
              }
              rep(maxPenalty, nc)
            })
            alpha.i <- min(1.0, ridge[i])
            ghat[i] <- (1 - alpha.i) * ghat.i + alpha.i * ridge.lc.mean[i]
            if (!is.null(inverse)) {
              trH.comp[i] <- tryCatch(
                (1 - alpha.i) * W[i,, drop = FALSE] %*% inverse %*%
                  t(W[i,, drop = FALSE]) + alpha.i / NZD(tww[,,i][1,1]),
                error = function(e) maxPenalty
              )
            }
          }
        }

        if (any(ghat == maxPenalty))
          return(maxPenalty)

        if (any(trH.comp == maxPenalty))
          return(maxPenalty)
        trH <- kernel.i.eq.j * sum(trH.comp)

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
      start
    }

    ## First initialize initial search values of the vector of
    ## bandwidths to lie in [0,1]

    if(debug) write(c("cv",paste(rep("x",num.bw),seq_len(num.bw),sep="")),file=debug.file.optim,ncolumns=(num.bw+1))

    ## Pass in the local polynomial weight matrix rather than
    ## recomputing with each iteration.

    W <- W.lp(xdat=xdat,
                     degree=degree)
    objective.cache.enabled <- npObjectiveCacheEnabled() && !isTRUE(debug)
    lscv.cache <- .np_objective_exact_cache_new(objective.cache.enabled)
    aicc.cache <- .np_objective_exact_cache_new(objective.cache.enabled)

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
        lscv <- minimand.cv.ls(bws=bw.gamma,ydat=ydat,xdat=xdat,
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
        aicc <- minimand.cv.aic(bws=bw.gamma,ydat=ydat,xdat=xdat,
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

  iv_set_stage <- function(label, iteration = NULL) {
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

  nmulti.loop <- if(!is.null(nmulti)) nmulti else 1
  nmulti <- if(!is.null(nmulti)) nmulti else npDefaultNmulti(max(NCOL(z), NCOL(w)))

  z.numeric <- vapply(seq_len(NCOL(z)), function(i) is.numeric(z[,i]), logical(1))
  num.z.numeric <- NCOL(as.data.frame(z[,z.numeric]))

  w.numeric <- vapply(seq_len(NCOL(w)), function(i) is.numeric(w[,i]), logical(1))
  num.w.numeric <- NCOL(as.data.frame(w[,w.numeric]))

  result <- .np_progress_select_iv(.np_progress_iv_title(), {
  if(method=="Tikhonov") {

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

    KYW <- Kmat.lp(mydata.train=data.frame(w),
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

    KYWZ <- Kmat.lp(mydata.train=data.frame(z),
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
      alpha <- optimize(alpha.objective, c(alpha.min, alpha.max), tol = alpha.tol, CZ = KYW, CY = KYWZ, Cr.r = E.E.y.w.z, r = E.y.w)$minimum
    }

    ## Finally, we conduct regularized Tikhonov regression using this
    ## optimal alpha.

    iv_set_stage("phi(z)")
    phi <- as.vector(tikh(alpha, CZ = KYW, CY = KYWZ, Cr.r = E.E.y.w.z))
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
        
        phi.eval <- as.vector(tikh.eval(alpha, CZ = KYW, CY = KYWZ, CY.eval = KPHIWZ.eval, r = E.y.w))
        phi.eval.mat <- cbind(phi.eval.mat,phi.eval)
    }    

    bw.E.phi.w <- NULL
    bw.E.E.phi.w.z <- NULL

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

      KPHIW <- Kmat.lp(mydata.train=data.frame(w),
                       bws=bw.E.phi.w,
                       p=rep(p, num.w.numeric),
                       ...)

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
      
      KPHIW <- Kmat.lp(mydata.train=data.frame(w),
                       bws=bw.E.phi.w,
                       p=rep(p, num.w.numeric),
                       ...)

      KPHIWZ <- Kmat.lp(mydata.train=data.frame(z),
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
              alpha.iter <- optimize(alpha.iter.objective, c(alpha.min, alpha.max), tol = alpha.tol, CZ = KPHIW, CY = KPHIWZ, Cr.r = T.star.r, r = E.y.w)$minimum
          }
      }

      ## Finally, we conduct regularized Tikhonov regression using this
      ## optimal alpha and the updated bandwidths.

      iv_set_stage("phi(z)", iteration = iter.label)
      phi <- as.vector(tikh.eval(alpha.iter, CZ = KPHIW, CY = KPHIWZ, CY.eval = KPHIWZ, r = E.y.w))
      cycles[[i]] <- list(bw.E.phi.w = bw.E.phi.w, bw.E.E.phi.w.z = bw.E.E.phi.w.z,
                          alpha.iter = alpha.iter)
      phi.mat <- cbind(phi.mat,phi)

      H <- NULL
      if(return.weights.phi) {
          inverse.operator <- solve(alpha.iter*diag(nrow(KPHIWZ)) + KPHIW%*%KPHIWZ)
          H <- KPHIWZ%*%inverse.operator%*%KYW
      }
      
      ## First derivative
      
      KPHIWZ.deriv.1 <- Kmat.lp.partials(deriv=1,
                                         mydata.train=data.frame(z),
                                         bws=bw.E.E.phi.w.z,
                                         p=rep(p, num.z.numeric),
                                         ...)
      
      phi.deriv.1 <- tikh.partial.values(KPHIWZ.deriv.1,
                                         alpha=alpha.iter,
                                         CZ=KPHIW,
                                         CY=KPHIWZ,
                                         r=E.y.w)
      
      H.deriv.1 <- NULL
      if(return.weights.phi.deriv.1) {
          H.deriv.1 <- tikh.partial.weights(KPHIWZ.deriv.1,
                                            inverse.operator,
                                            KYW)
      }
      
      ## Second derivative
      
      phi.deriv.2 <- NULL
      H.deriv.2 <- NULL
      
      if(p >= 2) {
          
          KPHIWZ.deriv.2 <- Kmat.lp.partials(deriv=2,
                                             mydata.train=data.frame(z),
                                             bws=bw.E.E.phi.w.z,
                                             p=rep(p, num.z.numeric),
                                             ...)
          
          phi.deriv.2 <- tikh.partial.values(KPHIWZ.deriv.2,
                                             alpha=alpha.iter,
                                             CZ=KPHIW,
                                             CY=KPHIWZ,
                                             r=E.y.w)
          
          
          if(return.weights.phi.deriv.2) {
              H.deriv.2 <- tikh.partial.weights(KPHIWZ.deriv.2,
                                                inverse.operator,
                                                KYW)
          }
          
      }
      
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
          
          phi.eval <- as.vector(tikh.eval(alpha.iter, CZ = KPHIW, CY = KPHIWZ, CY.eval = KPHIWZ.eval, r = E.y.w))
          phi.eval.mat <- cbind(phi.eval.mat,phi.eval)
          
          if(return.weights.phi) {
              H.eval <- KPHIWZ.eval%*%inverse.operator%*%KYW
          }
          
          KPHIWZ.eval.deriv.1 <- Kmat.lp.partials(deriv=1,
                                                  mydata.train=data.frame(z),
                                                  mydata.eval=data.frame(z=zeval),
                                                  bws=bw.E.E.phi.w.z,
                                                  p=rep(p, num.z.numeric),
                                                  ...)
          
          phi.deriv.eval.1 <- tikh.partial.values(KPHIWZ.eval.deriv.1,
                                                  alpha=alpha.iter,
                                                  CZ=KPHIW,
                                                  CY=KPHIWZ,
                                                  r=E.y.w)
          
          if(return.weights.phi.deriv.1) {
              H.deriv.eval.1 <- tikh.partial.weights(KPHIWZ.eval.deriv.1,
                                                     inverse.operator,
                                                     KYW)
          }
          
          if(p >= 2) {
              
              KPHIWZ.eval.deriv.2 <- Kmat.lp.partials(deriv=2,
                                                      mydata.train=data.frame(z),
                                                      mydata.eval=data.frame(z=zeval),
                                                      bws=bw.E.E.phi.w.z,
                                                      p=rep(p, num.z.numeric),
                                                      ...)
              
              phi.deriv.eval.2 <- tikh.partial.values(KPHIWZ.eval.deriv.2,
                                                      alpha=alpha.iter,
                                                      CZ=KPHIW,
                                                      CY=KPHIWZ,
                                                      r=E.y.w)
              
              if(return.weights.phi.deriv.2) {
                  H.deriv.eval.2 <- tikh.partial.weights(KPHIWZ.eval.deriv.2,
                                                        inverse.operator,
                                                        KYW)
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
                phi.deriv.1=as.matrix(phi.deriv.1),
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
                                                      degree=rep(p, num.w.numeric),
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
                                                        degree=rep(p, num.w.numeric),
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
          degree=rep(p, num.w.numeric),
          ...))$mean)
      }

      E.y.w - .np_progress_with_legacy_suppressed(glpreg(
        tydat=phi.state,
        txdat=w,
        bws=bws,
        degree=rep(p, num.w.numeric),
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
                                                        degree=rep(p, num.z.numeric),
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
                                                      degree=rep(p, num.z.numeric),
                                                      ...))

      phi.0 <- g$mean
      phi.0.deriv.1 <- g$grad
      if(p >= 2) {
          phi.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                                      txdat=z,
                                                                      bws=bw.E.y.z,
                                                                      degree=rep(p, num.z.numeric),
                                                                      deriv=2,
                                                                      ...))$grad
      }

      if(!is.null(zeval)) {
          g <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                          txdat=z,
                                                          exdat=zeval,
                                                          bws=bw.E.y.z,
                                                          degree=rep(p, num.z.numeric),
                                                          ...))

          phi.eval.0 <- g$mean
          phi.eval.0.deriv.1 <- g$grad
          if(p >= 2) {
              phi.eval.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(tydat=if(start.from=="Eyz") y else E.y.w,
                                                                               txdat=z,
                                                                               exdat=zeval,
                                                                               bws=bw.E.y.z,
                                                                               degree=rep(p, num.z.numeric),
                                                                               deriv=2,
                                                                               ...))$grad
          }
      } else {
          phi.eval.0 <- NULL
          phi.eval.0.deriv.1 <- NULL
          phi.eval.0.deriv.2 <- NULL
      }

      if(return.weights.phi) {

          H <- Kmat.lp(mydata.train=data.frame(z),
                       bws=bw.E.y.z,
                       p=rep(p, num.z.numeric),
                       ...)

          if(!is.null(zeval)) H.eval <- Kmat.lp(mydata.train=data.frame(z),
                                                mydata.eval=data.frame(z=zeval),
                                                bws=bw.E.y.z,
                                                p=rep(p, num.z.numeric),
                                                ...)

          if(p==0 || p==1) {

              if(return.weights.phi.deriv.1) {

                  H.deriv.1 <- Kmat.lp(deriv=1,
                                       mydata.train=data.frame(z),
                                       bws=bw.E.y.z,
                                       p=rep(p, num.z.numeric),
                                       ...)

                  if(!is.null(zeval)) H.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                                mydata.train=data.frame(z),
                                                                mydata.eval=data.frame(z=zeval),
                                                                bws=bw.E.y.z,
                                                                p=rep(p, num.z.numeric),
                                                                ...)
              }

          } else {

              if(return.weights.phi.deriv.1) {

                  H.deriv.1 <- Kmat.lp(deriv=1,
                                       mydata.train=data.frame(z),
                                       bws=bw.E.y.z,
                                       p=rep(p, num.z.numeric),
                                       ...)
                  if(!is.null(zeval)) {

                      H.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                mydata.train=data.frame(z),
                                                mydata.eval=data.frame(z=zeval),
                                                bws=bw.E.y.z,
                                                p=rep(p, num.z.numeric),
                                                ...)

                  }

              }

              if(return.weights.phi.deriv.2) {

                  H.deriv.2 <- Kmat.lp(deriv=2,
                                       mydata.train=data.frame(z),
                                       bws=bw.E.y.z,
                                       p=rep(p, num.z.numeric),
                                       ...)

                  if(!is.null(zeval)) {

                      H.deriv.eval.2 <- Kmat.lp(deriv=2,
                                                mydata.train=data.frame(z),
                                                mydata.eval=data.frame(z=zeval),
                                                bws=bw.E.y.z,
                                                p=rep(p, num.z.numeric),
                                                ...)

                  }

              }

          }

          # The nested start smooths the instrument regression on Z.
          # Compose its response map before the first IV update.
          if (start.from == "EEywz") {
              H <- H %*% T.mat.r
              if (!is.null(zeval)) H.eval <- H.eval %*% T.mat.r
              if (return.weights.phi.deriv.1) {
                  H.deriv.1 <- H.deriv.1 %*% T.mat.r
                  if (!is.null(zeval)) H.deriv.eval.1 <- H.deriv.eval.1 %*% T.mat.r
              }
              if (return.weights.phi.deriv.2) {
                  H.deriv.2 <- H.deriv.2 %*% T.mat.r
                  if (!is.null(zeval)) H.deriv.eval.2 <- H.deriv.eval.2 %*% T.mat.r
              }
          }
      }

    } else {

      ## Starting values input by user

      if(!is.numeric(starting.values) || length(starting.values) != nrow(z) ||
         anyNA(starting.values) || any(!is.finite(starting.values))) {
        stop("starting.values must be a finite numeric vector with one value per training row",
             call.=FALSE)
      }
      phi.0 <- as.numeric(starting.values)

      ## A supplied curve still needs derivative states for LL/LP iteration.
      ## Differentiate its local-polynomial interpolant using the same
      ## smoothing contract used for automatically constructed starts.

      iv_set_stage("starting values")
      if(is.null(bw)) {
        h <- .np_progress_with_legacy_suppressed(glpcv(
          ydat=phi.0,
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
        bw.E.y.z <- h$bw
      } else {
        bw.E.y.z <- bw$bw.E.y.z
      }

      g <- .np_progress_with_legacy_suppressed(glpreg(
        tydat=phi.0,
        txdat=z,
        bws=bw.E.y.z,
        degree=rep(p, num.z.numeric),
        ...))
      phi.0.deriv.1 <- g$grad
      if(p >= 2) {
        phi.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(
          tydat=phi.0,
          txdat=z,
          bws=bw.E.y.z,
          degree=rep(p, num.z.numeric),
          deriv=2,
          ...))$grad
      }

      if(!is.null(zeval)) {
        g.eval <- .np_progress_with_legacy_suppressed(glpreg(
          tydat=phi.0,
          txdat=z,
          exdat=zeval,
          bws=bw.E.y.z,
          degree=rep(p, num.z.numeric),
          ...))
        phi.eval.0 <- g.eval$mean
        phi.eval.0.deriv.1 <- g.eval$grad
        if(p >= 2) {
          phi.eval.0.deriv.2 <- .np_progress_with_legacy_suppressed(glpreg(
            tydat=phi.0,
            txdat=z,
            exdat=zeval,
            bws=bw.E.y.z,
            degree=rep(p, num.z.numeric),
            deriv=2,
            ...))$grad
        }
      } else {
        phi.eval.0 <- NULL
        phi.eval.0.deriv.1 <- NULL
        phi.eval.0.deriv.2 <- NULL
      }

      if(return.weights.phi) {
        H <- matrix(0, nrow(z), length(y))
        if(!is.null(zeval)) H.eval <- matrix(0, NROW(zeval), length(y))
        if(return.weights.phi.deriv.1) {
          H.deriv.1 <- matrix(0, nrow(z), length(y))
          if(!is.null(zeval))
            H.deriv.eval.1 <- matrix(0, NROW(zeval), length(y))
        }
        if(p > 1 && return.weights.phi.deriv.2) {
          H.deriv.2 <- matrix(0, nrow(z), length(y))
          if(!is.null(zeval))
            H.deriv.eval.2 <- matrix(0, NROW(zeval), length(y))
        }
      }

    }

    starting.values.phi <- phi.0

    iv_set_stage(iv_residual_stage_label(smooth.residuals), iteration = 1L)

    if(smooth.residuals) {

      resid <- y - phi.0

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=resid,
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
          bw.resid.w <- h$bw
      } else {
          bw.resid.w <- bw$bw.resid.w[1,]
      }

      resid.fitted <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid,
                                                                 txdat=w,
                                                                 bws=bw.resid.w,
                                                                 degree=rep(p, num.w.numeric),
                                                                 ...))$mean

    } else {

      if(is.null(bw)) {
          h <- .np_progress_with_legacy_suppressed(glpcv(ydat=phi.0,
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
          bw.resid.w <- h$bw
      } else {
          bw.resid.w <- bw$bw.resid.w[1,]
      }

      resid.fitted <- E.y.w - .np_progress_with_legacy_suppressed(glpreg(tydat=phi.0,
                                                                         txdat=w,
                                                                         bws=bw.resid.w,
                                                                         degree=rep(p, num.w.numeric),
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
                                                      degree=rep(p, num.z.numeric),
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

    g <- .np_progress_with_legacy_suppressed(glpreg(tydat=resid.fitted,
                                                    txdat=z,
                                                    bws=bw.resid.fitted.w.z,
                                                    degree=rep(p, num.z.numeric),
                                                    ...))

    phi.deriv.1.list <- vector(mode="list", length=iterate.max)
    phi.deriv.eval.1.list <- vector(mode="list", length=iterate.max)

    phi <- phi.0 + constant*g$mean
    phi.deriv.1 <- phi.0.deriv.1 + constant*g$grad

    phi.mat <- matrix(NA, length(phi), iterate.max)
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
        phi.eval.mat <- matrix(NA, length(phi.eval), iterate.max)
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

    ## Need these list even when no weights for return

    phi.weights.list <- vector(mode="list", length=iterate.max)
    phi.deriv.1.weights.list <- vector(mode="list", length=iterate.max)
    phi.deriv.2.weights.list <- vector(mode="list", length=iterate.max)

    phi.eval.weights.list <- vector(mode="list", length=iterate.max)
    phi.deriv.eval.1.weights.list <- vector(mode="list", length=iterate.max)
    phi.deriv.eval.2.weights.list <- vector(mode="list", length=iterate.max)

    ## Pre-allocate bandwidth matrices
    bw.resid.w.mat <- matrix(NA, iterate.max, length(bw.resid.w))
    bw.resid.w.mat[1,] <- bw.resid.w
    bw.resid.fitted.w.z.mat <- matrix(NA, iterate.max, length(bw.resid.fitted.w.z))
    bw.resid.fitted.w.z.mat[1,] <- bw.resid.fitted.w.z

    if(return.weights.phi) {

        T.mat.adjoint <- Kmat.lp(mydata.train=data.frame(z),
                                 bws=bw.resid.fitted.w.z,
                                 p=rep(p, num.z.numeric),
                                 ...)

        if(!is.null(zeval)) T.mat.adjoint.eval <- Kmat.lp(mydata.train=data.frame(z),
                                                          mydata.eval=data.frame(z=zeval),
                                                          bws=bw.resid.fitted.w.z,
                                                          p=rep(p, num.z.numeric),
                                                          ...)
        if(p==0 || p==1) {

            if(return.weights.phi.deriv.1) {

                T.mat.adjoint.deriv.1 <- Kmat.lp(deriv=1,
                                                 mydata.train=data.frame(z),
                                                 bws=bw.resid.fitted.w.z,
                                                 p=rep(p, num.z.numeric),
                                                 ...)

                if(!is.null(zeval)) T.mat.adjoint.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                                          mydata.train=data.frame(z),
                                                                          mydata.eval=data.frame(z=zeval),
                                                                          bws=bw.resid.fitted.w.z,
                                                                          p=rep(p, num.z.numeric),
                                                                          ...)
            }

        } else {

            if(return.weights.phi.deriv.1) {

                T.mat.adjoint.deriv.1 <- Kmat.lp(deriv=1,
                                                 mydata.train=data.frame(z),
                                                 bws=bw.resid.fitted.w.z,
                                                 p=rep(p, num.z.numeric),
                                                 ...)

                if(!is.null(zeval)) {

                    T.mat.adjoint.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                          mydata.train=data.frame(z),
                                                          mydata.eval=data.frame(z=zeval),
                                                          bws=bw.resid.fitted.w.z,
                                                          p=rep(p, num.z.numeric),
                                                          ...)

                }

            }

            if(return.weights.phi.deriv.2) {

                T.mat.adjoint.deriv.2 <- Kmat.lp(deriv=2,
                                                 mydata.train=data.frame(z),
                                                 bws=bw.resid.fitted.w.z,
                                                 p=rep(p, num.z.numeric),
                                                 ...)

                if(!is.null(zeval)) {

                    T.mat.adjoint.deriv.eval.2 <- Kmat.lp(deriv=2,
                                                          mydata.train=data.frame(z),
                                                          mydata.eval=data.frame(z=zeval),
                                                          bws=bw.resid.fitted.w.z,
                                                          p=rep(p, num.z.numeric),
                                                          ...)

                }

            }

        }

        if(smooth.residuals) {
            if(!is.null(zeval)) {
                H.eval <- H.eval + constant*T.mat.adjoint.eval%*%(T.mat-T.mat%*%H)
                if(return.weights.phi.deriv.1) H.deriv.eval.1 <- H.deriv.eval.1 + constant*T.mat.adjoint.deriv.eval.1%*%(T.mat-T.mat%*%H)
                if(p>1 && return.weights.phi.deriv.2) H.deriv.eval.2 <- H.deriv.eval.2 + constant*T.mat.adjoint.deriv.eval.2%*%(T.mat-T.mat%*%H)
            }
            if(return.weights.phi.deriv.1) H.deriv.1 <- H.deriv.1 + constant*T.mat.adjoint.deriv.1%*%(T.mat-T.mat%*%H)
            if(p>1  && return.weights.phi.deriv.2) H.deriv.2 <- H.deriv.2 + constant*T.mat.adjoint.deriv.2%*%(T.mat-T.mat%*%H)
            H <- H + constant*T.mat.adjoint%*%(T.mat-T.mat%*%H)
        } else {
            if(!is.null(zeval)) {
                H.eval <- H.eval + constant*T.mat.adjoint.eval%*%(T.mat.r-T.mat%*%H)
                if(return.weights.phi.deriv.1) H.deriv.eval.1 <- H.deriv.eval.1 + constant*T.mat.adjoint.deriv.eval.1%*%(T.mat.r-T.mat%*%H)
                if(p>1 && return.weights.phi.deriv.2) H.deriv.eval.2 <- H.deriv.eval.2 + constant*T.mat.adjoint.deriv.eval.2%*%(T.mat.r-T.mat%*%H)
            }
            if(return.weights.phi.deriv.1) H.deriv.1 <- H.deriv.1 + constant*T.mat.adjoint.deriv.1%*%(T.mat.r-T.mat%*%H)
            if(p>1 && return.weights.phi.deriv.2) H.deriv.2 <- H.deriv.2 + constant*T.mat.adjoint.deriv.2%*%(T.mat.r-T.mat%*%H)
            H <- H + constant*T.mat.adjoint%*%(T.mat.r-T.mat%*%H)
        }

        phi.weights.list[[1]] <- H
        if(return.weights.phi.deriv.1) phi.deriv.1.weights.list[[1]] <- H.deriv.1
        if(p>1 && return.weights.phi.deriv.2) phi.deriv.2.weights.list[[1]] <- H.deriv.2
        if(!is.null(zeval)) {
            phi.eval.weights.list[[1]] <- H.eval
            if(return.weights.phi.deriv.1) phi.deriv.eval.1.weights.list[[1]] <- H.deriv.eval.1
            if(p>1 && return.weights.phi.deriv.2) phi.deriv.eval.2.weights.list[[1]] <- H.deriv.eval.2
        }

    }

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

      if(return.weights.phi) {

          T.mat.adjoint <- Kmat.lp(mydata.train=data.frame(z),
                                   bws=h$bw,
                                   p=rep(p, num.z.numeric),
                                   ...)

          if(!is.null(zeval)) T.mat.adjoint.eval <- Kmat.lp(mydata.train=data.frame(z),
                                                            mydata.eval=data.frame(z=zeval),
                                                            bws=h$bw,
                                                            p=rep(p, num.z.numeric),
                                                            ...)
          if(p==0 || p==1) {

              if(return.weights.phi.deriv.1) {

                  T.mat.adjoint.deriv.1 <- Kmat.lp(deriv=1,
                                                   mydata.train=data.frame(z),
                                                   bws=h$bw,
                                                   p=rep(p, num.z.numeric),
                                                   ...)

                  if(!is.null(zeval)) T.mat.adjoint.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                                            mydata.train=data.frame(z),
                                                                            mydata.eval=data.frame(z=zeval),
                                                                            bws=h$bw,
                                                                            p=rep(p, num.z.numeric),
                                                                            ...)
              }

          } else {

              if(return.weights.phi.deriv.1) {

                  T.mat.adjoint.deriv.1 <- Kmat.lp(deriv=1,
                                                   mydata.train=data.frame(z),
                                                   bws=h$bw,
                                                   p=rep(p, num.z.numeric),
                                                   ...)

                  if(!is.null(zeval)) {

                      T.mat.adjoint.deriv.eval.1 <- Kmat.lp(deriv=1,
                                                            mydata.train=data.frame(z),
                                                            mydata.eval=data.frame(z=zeval),
                                                            bws=h$bw,
                                                            p=rep(p, num.z.numeric),
                                                            ...)

                  }

              }

              if(return.weights.phi.deriv.2) {

                  T.mat.adjoint.deriv.2 <- Kmat.lp(deriv=2,
                                                   mydata.train=data.frame(z),
                                                   bws=h$bw,
                                                   p=rep(p, num.z.numeric),
                                                   ...)

                  if(!is.null(zeval)) {

                      T.mat.adjoint.deriv.eval.2 <- Kmat.lp(deriv=2,
                                                            mydata.train=data.frame(z),
                                                            mydata.eval=data.frame(z=zeval),
                                                            bws=h$bw,
                                                            p=rep(p, num.z.numeric),
                                                            ...)

                  }

              }

          }

          if(smooth.residuals) {
              if(!is.null(zeval)) {
                  H.eval <- H.eval + constant*T.mat.adjoint.eval%*%(T.mat-T.mat%*%H)
                  if(return.weights.phi.deriv.1) H.deriv.eval.1 <- H.deriv.eval.1 + constant*T.mat.adjoint.deriv.eval.1%*%(T.mat-T.mat%*%H)
                  if(p>1 && return.weights.phi.deriv.2) H.deriv.eval.2 <- H.deriv.eval.2 + constant*T.mat.adjoint.deriv.eval.2%*%(T.mat-T.mat%*%H)
              }
              if(return.weights.phi.deriv.1) H.deriv.1 <- H.deriv.1 + constant*T.mat.adjoint.deriv.1%*%(T.mat-T.mat%*%H)
              if(p>1  && return.weights.phi.deriv.2) H.deriv.2 <- H.deriv.2 + constant*T.mat.adjoint.deriv.2%*%(T.mat-T.mat%*%H)
              H <- H + constant*T.mat.adjoint%*%(T.mat-T.mat%*%H)
          } else {
              if(!is.null(zeval)) {
                  H.eval <- H.eval + constant*T.mat.adjoint.eval%*%(T.mat.r-T.mat%*%H)
                  if(return.weights.phi.deriv.1) H.deriv.eval.1 <- H.deriv.eval.1 + constant*T.mat.adjoint.deriv.eval.1%*%(T.mat.r-T.mat%*%H)
                  if(p>1 && return.weights.phi.deriv.2) H.deriv.eval.2 <- H.deriv.eval.2 + constant*T.mat.adjoint.deriv.eval.2%*%(T.mat.r-T.mat%*%H)
              }
              if(return.weights.phi.deriv.1) H.deriv.1 <- H.deriv.1 + constant*T.mat.adjoint.deriv.1%*%(T.mat.r-T.mat%*%H)
              if(p>1 && return.weights.phi.deriv.2) H.deriv.2 <- H.deriv.2 + constant*T.mat.adjoint.deriv.2%*%(T.mat.r-T.mat%*%H)
              H <- H + constant*T.mat.adjoint%*%(T.mat.r-T.mat%*%H)
          }

          phi.weights.list[[j]] <- H
          if(return.weights.phi.deriv.1) phi.deriv.1.weights.list[[j]] <- H.deriv.1
          if(p>1 && return.weights.phi.deriv.2) phi.deriv.2.weights.list[[j]] <- H.deriv.2
          if(!is.null(zeval)) {
              phi.eval.weights.list[[j]] <- H.eval
              if(return.weights.phi.deriv.1) phi.deriv.eval.1.weights.list[[j]] <- H.deriv.eval.1
              if(p>1 && return.weights.phi.deriv.2) phi.deriv.eval.2.weights.list[[j]] <- H.deriv.eval.2
          }

      }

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
        phi.weights.list <- phi.weights.list[1:j]
        phi.deriv.1.weights.list <- phi.deriv.1.weights.list[1:j]
        phi.deriv.2.weights.list <- phi.deriv.2.weights.list[1:j]
        phi.eval.weights.list <- phi.eval.weights.list[1:j]
        phi.deriv.eval.1.weights.list <- phi.deriv.eval.1.weights.list[1:j]
        phi.deriv.eval.2.weights.list <- phi.deriv.eval.2.weights.list[1:j]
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
      if(p>0) phi.deriv.1 <- phi.deriv.1.list[[j]]
      if(p>=2) phi.deriv.2 <- phi.deriv.2.list[[j]]
      if(return.weights.phi) phi.weights <- phi.weights.list[[j]]
      if(return.weights.phi.deriv.1) phi.deriv.1.weights <- phi.deriv.1.weights.list[[j]]
      if(p>=2 && return.weights.phi.deriv.2) phi.deriv.2.weights <- phi.deriv.2.weights.list[[j]]
      if(!is.null(zeval)) {
          phi.eval <- phi.eval.mat[,j]
          if(p>0) phi.deriv.eval.1 <- phi.deriv.eval.1.list[[j]]
          if(p>=2) phi.deriv.eval.2 <- phi.deriv.eval.2.list[[j]]
          if(return.weights.phi) phi.eval.weights <- phi.eval.weights.list[[j]]
          if(return.weights.phi.deriv.1) phi.deriv.eval.1.weights <- phi.deriv.eval.1.weights.list[[j]]
          if(p>=2 && return.weights.phi.deriv.2) phi.deriv.eval.2.weights <- phi.deriv.eval.2.weights.list[[j]]
      }
      if(j == iterate.max) .np_warning("iterate.max reached: increase iterate.max or inspect norm.stop vector")      
    } else {
        ## bw passed in, set j to norm.index, push out weights etc.
        j <- bw$norm.index
        phi <- phi.mat[,j]
        if(p>0) phi.deriv.1 <- phi.deriv.1.list[[j]]
        if(p>=2) phi.deriv.2 <- phi.deriv.2.list[[j]]
        if(return.weights.phi) phi.weights <- phi.weights.list[[j]]
        if(return.weights.phi.deriv.1) phi.deriv.1.weights <- phi.deriv.1.weights.list[[j]]
        if(p>=2 && return.weights.phi.deriv.2) phi.deriv.2.weights <- phi.deriv.2.weights.list[[j]]
        if(!is.null(zeval)) {
            phi.eval <- phi.eval.mat[,j]
            if(p>0) phi.deriv.eval.1 <- phi.deriv.eval.1.list[[j]]
            if(p>=2) phi.deriv.eval.2 <- phi.deriv.eval.2.list[[j]]
            if(return.weights.phi) phi.eval.weights <- phi.eval.weights.list[[j]]
            if(return.weights.phi.deriv.1) phi.deriv.eval.1.weights <- phi.deriv.eval.1.weights.list[[j]]
            if(p>=2 && return.weights.phi.deriv.2) phi.deriv.eval.2.weights <- phi.deriv.eval.2.weights.list[[j]]    
        }
        norm.value <- norm.stop/seq_along(norm.stop)
        convergence <- "BANDWIDTH_REPLAY"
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
  result$iv.record <- record
  return(result)

}

print.npregiv <- function(x, ...) {
  print(summary.npregiv(x, ...))
  invisible(x)
}

summary.npregiv <- function(object, ...) {
  ans <- .np_iv_summary_payload(object, derivative = FALSE)
  class(ans) <- "summary.npregiv"
  ans
}

.np_plot_validate_npregiv_call <- function(call,
                                           method_args,
                                           context,
                                           dots_call = NULL) {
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
  .np_plot_stop_unused_args(bad, allowed)
  invisible(NULL)
}

plot.npregiv <- function(x,
                         gradients = FALSE,
                         data.overlay = TRUE,
                         data.rug = FALSE,
                         output = c("plot", "data", "plot-data"),
                         ...) {
  .np_plot_check_public_names(.np_plot_dot_names(substitute(list(...))[-1L]))
  matched.call <- match.call(expand.dots = FALSE)
  .np_plot_validate_npregiv_call(
    sys.call(),
    method_args = c("gradients", "data.overlay", "data.rug", "output"),
    context = "plot.npregiv",
    dots_call = matched.call[["..."]]
  )
  spec <- .np_iv_plot_spec(
    object = x,
    family = "npregiv",
    gradients = gradients,
    data_overlay = data.overlay,
    data_rug = data.rug,
    dots = list(...)
  )
  output <- match.arg(output)
  variable <- names(x[["z", exact = TRUE]])[1L]
  if (is.null(variable) || is.na(variable) || !nzchar(variable)) variable <- "z"
  result <- .np_plot_data_from_iv(spec, variable)
  if (!identical(output, "data")) .np_iv_plot_render(spec)
  if (identical(output, "plot")) invisible(NULL) else result
}
