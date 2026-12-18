## Function that implements the entropy metric test for serial
## dependence described in "A Dependence Metric For Possibly Nonlinear
## Processes By C. W. Granger, E. Maasoumi and J. Racine Journal of
## Time Series Analysis (2004), Vol. 25, No. 5, 649-669.

npsdeptest <- function(data = NULL,
                       lag.num = 1,
                       method=c("integration","summation"),
                       bootstrap = TRUE,
                       B = 399,
                       random.seed = 42) {
  started <- proc.time()[["elapsed"]]
  
  ## Trap fatal errors

  if(is.data.frame(data)) stop(" you must enter a data vector (not data frame)")
  if(is.null(data)) stop(" you must enter a data vector")
  if((lag.num < 1) || (lag.num > length(data))) stop(" lag.num must be a positive integer less than the number of observations")
  if(ncol(data.frame(data)) != 1) stop(" data must have one dimension only")
  if(B < 9) stop(" number of bootstrap replications must be >= 9")
  if (anyNA(data))
    stop("npsdeptest requires a complete time series: NA/NaN values cannot be omitted without changing the lags. Supply a contiguous complete segment explicitly.",
         call. = FALSE)

  method <- match.arg(method)

  ## Save seed prior to setting

  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)


  ## If the variable is a time series convert to type numeric

  if(is.ts(data)) data <- as.numeric(data)

  ## Keep original time adjacency; missing values were rejected before seed
  ## entry and bandwidth selection rather than silently compressing time.

  ## Define the metric entropy function

  Srho.bivar <- function(x.dat = NULL,
                         y.dat = NULL,
                         bw.x = NULL,
                         bw.y = NULL,
                         bw.joint = NULL,
                         method=c("integration","summation"),
                         pointwise = FALSE) {
    
    if(is.null(bw.x)||is.null(bw.y)||is.null(bw.joint)) stop(" you must provide numeric bandwidths for f(x), f(y) and f(x,y)")
    
    method <- match.arg(method)
    
    if(method=="summation") {
      
      ## Summation version:
      ## \sum_i(1-sqrt(f(x_i)f(y_i)/f(x_i,y_i)))^2. The fixed Gaussian
      ## marginal and joint sums share one native, constant-workspace
      ## traversal over their common evaluation points.
      
      return(.np_entropy_bivariate_gaussian_summation(
        x.dat, y.dat, bw.x, bw.y, bw.joint
      ))
      
    } else {
      
      ## Integration version:
      ## \int\int (sqrt(f(x,y))-sqrt(f(x))sqrt(f(y)))^2 dx dy
      
      domain <- .np_entropy_bivariate_domain(
        x.dat, y.dat, bw.x, bw.y, bw.joint
      )
      
      return(.np_entropy_bivariate_integral(
        x.dat = x.dat,
        y.dat = y.dat,
        bw.x = bw.x,
        bw.y = bw.y,
        bw.joint = bw.joint,
        lower = domain$lower,
        upper = domain$upper,
        pointwise = pointwise
      ))
      
    }

  } ## end of Srho.bivar function

  ## Compute the metric entropy for lags 1 through lag.num

  Srho.vec <- numeric()
  Srho.cumulant.vec <- numeric()
  
  bw.y <- numeric()
  bw.y.lag <- numeric()
  bw.joint.y <- numeric()
  bw.joint.y.lag <- numeric()      
  
  ## Save the bandwidths for resampling exercise...
  lag.progress <- .np_progress_activity_begin(lag.num,
    "Computing entropy statistics by lag", detail = NULL)
  on.exit(.np_progress_activity_end(lag.progress), add = TRUE)
  
  for (k in seq_len(lag.num)) {
    ## Create y and y.lag
    
    tmp <- ts.intersect(as.ts(data),lag(as.ts(data),k))
    y <- as.numeric(tmp[,1])
    y.lag <- as.numeric(tmp[,2])
    rm(tmp)

    ## Compute and save bandwidths (save for bootstrapping if
    ## requested)

    bw.y[k] <- .np_progress_select_bandwidth_enhanced("Computing bandwidths", npudensbw(~y))$bw
    bw.y.lag[k] <- .np_progress_select_bandwidth_enhanced("Computing bandwidths", npudensbw(~y.lag))$bw
    bw.joint <- .np_progress_select_bandwidth_enhanced("Computing bandwidths", npudensbw(~y+y.lag))$bw
    bw.joint.y[k] <- bw.joint[1]
    bw.joint.y.lag[k] <- bw.joint[2]
    
    Srho.vec[k] <- Srho.bivar(y,y.lag,bw.y[k],bw.y.lag[k],bw.joint,method=method,pointwise=TRUE)
    .np_progress_activity_step(lag.progress, done = k)

  }

  .np_progress_activity_end(lag.progress, completed = TRUE)

  for (k in seq_len(lag.num)) Srho.cumulant.vec[k] <- sum(Srho.vec[seq_len(k)])

  ## Bootstrap if requested - null is independence so simple iid
  ## index resampling under replacement is sufficient

  if(bootstrap) {

    Srho.vec.boot <- numeric()

    ## Matrix for resamples

    Srho.bootstrap.mat <- matrix(NA,B,(lag.num))
		Srho.cumulant.bootstrap.mat <- matrix(NA,B,(lag.num))
    progress <- .np_progress_activity_begin(B, "Bootstrap replications", detail = NULL)
    on.exit(.np_progress_activity_end(progress), add = TRUE)

    for (b in seq_len(B)) {

      ## Resample under the null

      resampled.ts <- as.ts(data[sample.int(length(data), replace = TRUE)])

      for (k in seq_len(lag.num)) {
        tmp <- ts.intersect(resampled.ts, lag(resampled.ts, k))
        y <- as.numeric(tmp[,1])
        y.lag <- as.numeric(tmp[,2])
        Srho.vec.boot[k] <- Srho.bivar(y, y.lag, bw.y[k], bw.y.lag[k], c(bw.joint.y[k], bw.joint.y.lag[k]), method = method)
      }
      if (method == "integration")
        Srho.vec.boot <- .np_entropy_guard_lag_draw(
          Srho.vec.boot, Srho.vec, resampled.ts, bw.y, bw.y.lag,
          bw.joint.y, bw.joint.y.lag, Srho.bivar)
      Srho.bootstrap.mat[b, ] <- Srho.vec.boot
      for (k in seq_len(lag.num))
        Srho.cumulant.bootstrap.mat[b, k] <- sum(Srho.vec.boot[seq_len(k)])

      .np_progress_activity_step(progress, done = b)

    }

    .np_progress_activity_end(progress, completed = TRUE)

    ## Compute P-values

    P.vec <- numeric()
    P.cumulant.vec <- numeric()
    
    for (k in seq_len(lag.num)) {
      P.vec[k] <- .np_bootstrap_upper_tail_pvalue(Srho.bootstrap.mat[,k], Srho.vec[k])
      P.cumulant.vec[k] <- .np_bootstrap_upper_tail_pvalue(Srho.cumulant.bootstrap.mat[,k], Srho.cumulant.vec[k])
    }

  }

  ## Restore seed
  
  .np_rng_scope_restore(seed.state)
  
  result <- if(bootstrap) {
    
    sdeptest(Srho = Srho.vec,
             Srho.cumulant = Srho.cumulant.vec,
             Srho.bootstrap.mat = Srho.bootstrap.mat,
             Srho.cumulant.bootstrap.mat = Srho.cumulant.bootstrap.mat,
             P = P.vec,
             P.cumulant = P.cumulant.vec,
             bootstrap = bootstrap,
             boot.num = B,
             lag.num = lag.num,
             bw.y = bw.y,
             bw.y.lag = bw.y.lag,
             bw.joint = cbind(bw.joint.y,bw.joint.y.lag))
    
  } else {
    
    sdeptest(Srho = Srho.vec,
             Srho.cumulant = Srho.cumulant.vec,
             Srho.bootstrap.mat = NULL,
             Srho.cumulant.bootstrap.mat = NULL,
             P = NULL,
             P.cumulant = NULL,
             bootstrap = bootstrap,
             boot.num = NULL,
             lag.num = lag.num,
             bw.y = bw.y,
             bw.y.lag = bw.y.lag,
             bw.joint = cbind(bw.joint.y,bw.joint.y.lag))
    
  }
  result <- .np_profile_describe(result, "Series", data)
  .np_test_timed_result(result, started)
}
