## Function that implements the test for asymmetry applicable to both
## real-values and categorical univariate data described in Maasoumi,
## E. and J.S. Racine (2009), "A Robust Entropy-Based Test of
## Asymmetry for Discrete and Continuous Processes," Econometric
## Reviews, Volume 28, pp 246-261.

npsymtest <- function(data = NULL,
                      method = c("integration","summation"),
                      B = 399,
                      bw = NULL,
                      boot.method = c("iid", "geom"),
                      random.seed = 42,
                      ...) {
  started <- proc.time()[["elapsed"]]

  if (...length())
    npRejectLegacyBootstrapCount(names(list(...)), "npsymtest")

  if(is.data.frame(data)) stop(" you must enter a data vector (not data frame)")
  if(is.null(data)) stop(" you must enter a data vector")
  if(ncol(data.frame(data)) != 1) stop(" data must have one dimension only")
  if(B < 9) stop(" number of bootstrap replications must be >= 9")

  boot.method <- match.arg(boot.method)
  method <- match.arg(method)
  entropy.fast.gaussian <- .np_entropy_uses_default_fixed_gaussian(list(...))

  ## Save seed prior to setting

  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)

  ## If of type ts convert to numeric to handle time series data

  if(is.ts(data)) data <- as.numeric(data)

  ## Remove NAs

  data <- .np_entropy_complete_sample(data)

  ## Note - this function accepts numeric and factors/ordered,
  ## however, factors must be integers.

  if(is.numeric(data)) {
    ## Numerical stability - integrate does best centered around zero,
    ## so standardize numeric data - this affects nothing else.
    data <- (data-mean(data))/sd(data)
    data.rotate <- -(data-mean(data))+mean(data)
    if(is.null(bw)) bw <- .np_progress_activity_run("Computing bandwidths", bw.SJ(data))
  } else {
    data.rotate <- .np_entropy_reflect_factor(data)
    ## Optimal bandwidth for factor (unordered) used for both
    ## (plug-in).
    support <- .np_entropy_factor_support(data, data.rotate)
    data <- support$x
    data.rotate <- support$y
    discrete.evaluation <- support$evaluation
    if(is.null(bw))
      bw <- .np_entropy_discrete_plugin_bw(data, "data", ...)
  }
	
  ##  Impose the null and generate a data of resampled statistics

  if(is.numeric(data)) {
    data.null <- c(data,data.rotate)
  } else {
    if(is.ordered(data)) {
      data.null <- ordered(c(as.character(data),as.character(data.rotate)),
                           levels = levels(data))
    } else {
      data.null <- factor(c(as.character(data),as.character(data.rotate)),
                          levels = levels(data))
    }
  }

  ## Hellinger distance (Srho) between the densities for the data and
  ## the rotated data. This function accepts numeric and
  ## factor/ordered.
  
  Srho.sym <- function(data,
                       data.rotate,
                       bw,
                       method=c("integration","summation")) {
    
    if(ncol(data.frame(data)) != 1)  stop(" data must have one dimension only") 

    if(is.numeric(data)) {
      if(method=="summation") {
        ## Summation version uses
        ##  0.5\sum_i(1-sqrt(f.data.rotate/f.data)^2). Note that here
        ##  we must evaluate on common sample, so we use `data' for
        ##  the evaluation points. We could also combine both data and
        ##  data.rotate for the evaluation points if we chose (would
        ##  this improve power?).
        if(entropy.fast.gaussian) {
          return(.np_entropy_symmetric_gaussian_summation(data, bw))
        }
        f.data <- fitted(npudens(tdat=data,edat=data,bws=bw,...))
        f.data.rotate <- fitted(npudens(tdat=data.rotate,edat=data,bws=bw,...))
        ## In summation version we divide densities which can lead to
        ## numerical instability issues not present in the integrand
        ## version (which uses differences instead). We check for this
        ## case, remove offending points, and warn. This traps -Inf,
        ## Inf, and NaN.
        summand <- f.data.rotate/f.data
        if(!all(is.finite(summand))) {
          .np_warning(" non-finite value in summation-based statistic: integration recommended")
          summand <- summand[is.finite(summand)]
        }
        return(0.5*mean((1-sqrt(summand))**2))
      } else {
        ## Integration version
        if(entropy.fast.gaussian) {
          return(.np_entropy_symmetric_gaussian_integral(data, bw))
        } else {
          h <- function(x,data,data.rotate) {
            f.data <- fitted(npudens(tdat=data,edat=x,bws=bw,...))
            f.data.rotate <- fitted(npudens(tdat=data.rotate,edat=x,bws=bw,...))
            return(0.5*(sqrt(f.data)-sqrt(f.data.rotate))**2)
          }
          return.integrate <- integrate(h,-Inf,Inf,subdivisions=1e+05,stop.on.error=FALSE,data=data,data.rotate=data.rotate)
          if(return.integrate$message != "OK") .np_warning(return.integrate$message)
          return(return.integrate$value)
        }
      }
    } else {
      return(.np_entropy_discrete_distance(
        data, data.rotate, bw, bw, discrete.evaluation, ...))
    }
  }
  
  ## Compute the test statistic

  test.stat <- .np_progress_activity_run("Computing entropy statistic",
    Srho.sym(data,data.rotate,bw,method=method))

  ## Function to be fed to boot - accepts data that gets
  ## permuted/rearranged to define resampled data. The sole difference
  ## between boot.fun.boot and boot.fun.tsboot is the order of
  ## arguments.

  boot.state <- new.env(parent = emptyenv())
  boot.state$counter <- -1L
  boot.state$progress <- .np_progress_activity_begin(B, "Bootstrap replications", detail = NULL)
  on.exit(.np_progress_activity_end(boot.state$progress), add = TRUE)

  ## Function to be fed to tsboot - accepts a vector of integers
  ## corresponding to all observations in the sample (1,2,...) that
  ## get permuted/rearranged to define resampled data.

	boot.fun <- function(ii,data.null,bw) {
    boot.state$counter <- boot.state$counter + 1L
    null.sample1 <- data.null[ii]
    if(is.numeric(data.null)) {
      null.sample2 <- -(null.sample1-mean(null.sample1))+mean(null.sample1)
    } else {
      null.sample2 <- .np_entropy_reflect_factor(null.sample1)
    }
    value <- Srho.sym(null.sample1,null.sample2,bw,method=method)
    .np_progress_activity_step(boot.state$progress, done = boot.state$counter)
    value
	}

  ## Need to bootstrap integers for data.null to accommodate both
  ## numeric and factor/ordered.

  tseries.idx <- seq_len(2L * length(data))

  if(boot.method == "iid")  {

    ## data.null is of length 2*n - if we use boot() we automatically
    ## get resamples of length 2*n - however, we want resamples from
    ## data.null of length n. Solution here is to use the block
    ## bootstrap with a block length of 1 which is presumed to
    ## generate an iid bootstrap.

    boot.blocklen <- 1L
    boot.sim <- "fixed"

  } else {

    if(is.numeric(data)) {
      ## Optimal block length is based upon `data' (not data.null).
      boot.blocklen <- b.star(data,round=TRUE)[1,1]
    } else {
      boot.blocklen <- b.star(as.numeric(data.matrix(data)),round=TRUE)[1,1]
    }

    boot.sim <- "geom"

  }

  if (is.numeric(data) && method == "summation" &&
      entropy.fast.gaussian) {
    bootstrap.result <- .np_entropy_symmetric_summation_bootstrap(
      data.null = data.null,
      sample.size = length(data),
      bandwidth = bw,
      boot.num = B,
      blocklen = boot.blocklen,
      sim = boot.sim,
      progress = boot.state$progress
    )
    resampled.stat <- matrix(bootstrap.result$values, ncol = 1L)
    boot.state$progress <- bootstrap.result$progress
  } else {
    resampled.stat <- tsboot(tseries = tseries.idx,
                             statistic = boot.fun,
                             R = B,
                             n.sim = length(data),
                             l = boot.blocklen,
                             sim = boot.sim,
                             data.null = data.null,
                             bw = bw)$t
  }

  .np_progress_activity_end(boot.state$progress, completed = TRUE)

  p.value <- .np_bootstrap_upper_tail_pvalue(resampled.stat, test.stat)

  ## Restore seed

  .np_rng_scope_restore(seed.state)
  
  result <- symtest(Srho = test.stat,
          Srho.bootstrap = resampled.stat,
          P = p.value,
          boot.num = B,
          data.rotate = data.rotate,
          bw = bw)
  result <- .np_profile_describe(result, "Sample", data)
  .np_test_timed_result(result, started)
}
