## Function that implements the univariate test for equality of
## densities described in Maasoumi, E.~and J.S.~Racine (2002),
## "Entropy and Predictability of Stock Market Returns," Journal of
## Econometrics, March, Volume 107, Issue 2, pp 291-312.

npunitest <- function(data.x = NULL,
                      data.y = NULL,
                      method = c("integration","summation"),
                      bootstrap = TRUE,
                      B = 399,
                      bw.x = NULL,
                      bw.y = NULL,                         
                      random.seed = 42,
                      ...) {
  started <- proc.time()[["elapsed"]]

  if (...length())
    npRejectLegacyBootstrapCount(names(list(...)), "npunitest")

  if(is.null(data.x) || is.null(data.y)) stop(" you must enter data vectors for x and y")
  if(is.data.frame(data.x) || is.data.frame(data.y)) stop(" you must enter data vectors (not data frames)")
  if(!identical(class(data.x), class(data.y))) stop(" data vectors must be of same data type")
  if((ncol(data.frame(data.x)) != 1) ||( ncol(data.frame(data.y)) != 1)) stop(" data vectors must have one dimension only")
  if(B < 9) stop(" number of bootstrap replications must be >= 9")

  method <- match.arg(method)
  entropy.fast.gaussian <- .np_entropy_uses_default_fixed_gaussian(list(...))

  ## Save seed prior to setting

  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)

  ## If of type ts convert to numeric to handle time series data

  if(is.ts(data.x)) data.x <- as.numeric(data.x)
  if(is.ts(data.y)) data.y <- as.numeric(data.y)

  ## Remove NAs

  data.x <- .np_entropy_complete_sample(data.x)
  data.y <- .np_entropy_complete_sample(data.y)
  if(is.numeric(data.x) && (max(data.x) < min(data.y) || max(data.y) < min(data.x)))
    .np_warning("non-overlapping empirical distributions (see `Details' in ?npunitest)")
  if (is.factor(data.x)) {
    support <- .np_entropy_factor_support(data.x, data.y)
    data.x <- support$x
    data.y <- support$y
    discrete.evaluation <- support$evaluation
  }

  ## Note - this function accepts numeric and factors/ordered,
  ## however, factors must be integers.

  if(is.numeric(data.x)) {
    if(is.null(bw.x)) bw.x <- .np_progress_activity_run("Computing bandwidths", bw.SJ(data.x))
    if(is.null(bw.y)) bw.y <- .np_progress_activity_run("Computing bandwidths", bw.SJ(data.y))
  } else {
    ## Optimal bandwidth for factor (unordered) used for both
    ## (plug-in).
    if(is.null(bw.x))
      bw.x <- .np_entropy_discrete_plugin_bw(data.x, "data.x", ...)
    if(is.null(bw.y))
      bw.y <- .np_entropy_discrete_plugin_bw(data.y, "data.y", ...)
  }
	
  ## Hellinger distance (Srho) between the densities. This function
  ## accepts numeric and factor/ordered.
  
  Srho.univar <- function(data.x,
                          data.y,
                          bw.x,
                          bw.y,
                          method=c("integration","summation")) {

    if((ncol(data.frame(data.x)) != 1) || (ncol(data.frame(data.y)) != 1))  stop(" data vectors must have one dimension only") 
    if(is.numeric(data.x)) {
      if(method=="summation") {
        ## Summation - we use positive support data (data.x) when
        ## evaluating. This is proper and avoids division by
        ## zero. Note the difference between integration and summation
        ## in this case when the variables do not share common support.
        if(entropy.fast.gaussian) {
          return(.np_entropy_univariate_gaussian_summation(
            data.x, data.y, bw.x, bw.y
          ))
        }
        f.data.x <- fitted(npudens(tdat=data.x,edat=data.x,bws=bw.x,...))
        f.data.y <- fitted(npudens(tdat=data.y,edat=data.x,bws=bw.y,...))
        summand <- f.data.y/f.data.x
        ## In summation version we divide densities which can lead to
        ## numerical instability issues not present in the integrand
        ## version (which uses differences instead). We check for this
        ## case, remove offending points, and warn. This traps -Inf,
        ## Inf, and NaN.
        if(!all(is.finite(summand))) {
          .np_warning(" non-finite value in summation-based statistic: integration recommended")
          summand <- summand[is.finite(summand)]
        }
        Srho <- 0.5*mean((1-sqrt(summand))**2)
        if(Srho < 0 || Srho > 1) .np_warning(" numerical instability in summation-based statistic: integration recommended")
        return(Srho)
      } else {
        ## Integration
        if(entropy.fast.gaussian) {
          return(.np_entropy_univariate_gaussian_integral(
            data.x, data.y, bw.x, bw.y
          ))
        } else {
          h <- function(x,data.x,data.y) {
            f.data.x <- fitted(npudens(tdat=data.x,edat=x,bws=bw.x,...))
            f.data.y <- fitted(npudens(tdat=data.y,edat=x,bws=bw.y,...))
            return(0.5*(sqrt(f.data.x)-sqrt(f.data.y))**2)
          }
          return.integrate <- integrate(h,-Inf,Inf,subdivisions=1e+05,stop.on.error=FALSE,data.x=data.x,data.y=data.y)
          if(return.integrate$message != "OK") .np_warning(return.integrate$message)
          return(return.integrate$value)
        }
      }
    } else {
      return(.np_entropy_discrete_distance(
        data.x, data.y, bw.x, bw.y, discrete.evaluation, ...))
    }
  }

  
  ## Compute the test statistic


  test.stat <- .np_progress_activity_run("Computing entropy statistic",
    Srho.univar(data.x,data.y,bw.x,bw.y,method=method))

  if(bootstrap) {
    
    if(method == "summation") {
      
      ## For summation since we evaluate Srho at the support data.x
      ## (not data.y) we resample from data.x only
      
      data.null <- data.x
      
    } else {
      
      ##  For integration impose the null by resampling from pooled
      ##  data.x and data.y
      
      if(is.numeric(data.x)) {
        data.null <- c(data.x,data.y)
      } else {
        if(is.ordered(data.x)) {
          data.null <- .np_factor_with_levels(c(as.character(data.x),as.character(data.y)),
                               levels = levels(data.x), ordered = TRUE)
        } else {
          data.null <- .np_factor_with_levels(c(as.character(data.x),as.character(data.y)),
                              levels = levels(data.x))
        }
      }
      
    }
    
    resampled.stat <- numeric(B)
    progress <- .np_progress_activity_begin(B, "Bootstrap replications", detail = NULL)
    on.exit(.np_progress_activity_end(progress), add = TRUE)

    if(method == "integration" && is.numeric(data.x) &&
       entropy.fast.gaussian) {
      bootstrap.result <- .np_entropy_univariate_iid_bootstrap(
        data.null = data.null,
        size.x = length(data.x),
        size.y = length(data.y),
        bw.x = bw.x,
        bw.y = bw.y,
        boot.num = B,
        progress = progress
      )
      resampled.stat <- bootstrap.result$values
      progress <- bootstrap.result$progress
    } else if(method == "summation" && is.numeric(data.x) &&
              entropy.fast.gaussian) {
      bootstrap.result <- .np_entropy_univariate_iid_summation_bootstrap(
        data.null = data.null,
        size.x = length(data.x),
        size.y = length(data.y),
        bw.x = bw.x,
        bw.y = bw.y,
        boot.num = B,
        progress = progress
      )
      resampled.stat <- bootstrap.result$values
      progress <- bootstrap.result$progress
    } else {
      for (b in seq_len(B)) {

        ## Need to think this through... is the null one density? If so
        ## resample from that density for both x and y?

        ## Conduct simple iid bootstrap resamples

        data.null.x <- data.null[sample.int(length(data.null), size = length(data.x), replace = TRUE)]
        data.null.y <- data.null[sample.int(length(data.null), size = length(data.y), replace = TRUE)]

        resampled.stat[b] <- Srho.univar(data.null.x,data.null.y,bw.x,bw.y,method=method)
        .np_progress_activity_step(progress, done = b)
      }
    }

    .np_progress_activity_end(progress, completed = TRUE)
    
    p.value <- .np_bootstrap_upper_tail_pvalue(resampled.stat, test.stat)
    
  }

  ## Restore seed

  .np_rng_scope_restore(seed.state)

  result <- if(bootstrap) {
    unitest(Srho = test.stat,
               Srho.bootstrap = resampled.stat,
               P = p.value,
               bootstrap = bootstrap,
               boot.num = B,
               bw.x = bw.x,
               bw.y = bw.y)
  } else {
    unitest(Srho = test.stat,
               Srho.bootstrap = NULL,
               P = NULL,
               bootstrap = bootstrap,
               boot.num = NULL,
               bw.x = bw.x,
               bw.y = bw.y)
  }
  result <- .np_profile_samples(result, data.x, data.y)
  .np_test_timed_result(result, started)
}
