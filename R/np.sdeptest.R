## Function that implements the entropy metric test for serial
## dependence described in "A Dependence Metric For Possibly Nonlinear
## Processes By C. W. Granger, E. Maasoumi and J. Racine Journal of
## Time Series Analysis (2004), Vol. 25, No. 5, 649-669.

.npRmpi_sdept_collective_context <- function() {
  isTRUE(.npRmpi_autodispatch_called_from_bcast())
}

.npRmpi_sdept_bootstrap_index_plan <- function(n, boot.num) {
  index <- matrix(NA_integer_, nrow = boot.num, ncol = n)

  for (b in seq_len(boot.num))
    index[b, ] <- sample.int(n, replace = TRUE)

  index
}

.npRmpi_sdept_numeric_chunks <- function(gathered, size) {
  size <- as.integer(size)[1L]
  if (is.na(size) || size < 1L)
    stop("invalid MPI gather size")

  if (is.matrix(gathered)) {
    if (!identical(ncol(gathered), size))
      stop("npsdeptest MPI gather returned malformed matrix output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.array(gathered)) {
    dims <- dim(gathered)
    if (length(dims) < 2L || !identical(dims[[length(dims)]], size))
      stop("npsdeptest MPI gather returned malformed array output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.list(gathered)) {
    if (!identical(length(gathered), size))
      stop("npsdeptest MPI gather returned malformed list output", call. = FALSE)
    return(gathered)
  }

  chunks <- as.list(gathered)
  if (!identical(length(chunks), size))
    stop("npsdeptest MPI gather returned malformed atomic output", call. = FALSE)
  chunks
}

.npRmpi_sdept_collective_bootstrap <- function(plan,
                                               data,
                                               lag.num,
                                               bw.y,
                                               bw.y.lag,
                                               bw.joint.y,
                                               bw.joint.y.lag,
                                               Srho.bivar,
                                               method,
                                               progress = NULL,
                                               comm = 1L, observed = NULL) {
  boot.num <- nrow(plan)
  size <- mpi.comm.size(comm)
  rank <- mpi.comm.rank(comm)

  local.idx <- seq_len(boot.num)
  local.idx <- local.idx[(local.idx - 1L) %% size == rank]
  .npRmpi_bootstrap_transport_trace(
    what = "npsdeptest",
    event = "fanout.collective.start",
    fields = list(rank = rank, size = size, B = boot.num, local = length(local.idx))
  )

  parts <- .npRmpi_bootstrap_collective_apply(
    boot.num, 1L, function(ids, pos) {
      resampled.ts <- as.ts(data[plan[ids, ]])
      values <- numeric(lag.num)
      for (k in seq_len(lag.num)) {
        tmp <- ts.intersect(resampled.ts, lag(resampled.ts, k))
        values[k] <- .npRmpi_with_local_regression(Srho.bivar(
          as.numeric(tmp[, 1]), as.numeric(tmp[, 2]),
          bw.y[k], bw.y.lag[k], c(bw.joint.y[k], bw.joint.y.lag[k]),
          method = method))
      }
      if (method == "integration")
        values <- .npRmpi_with_local_regression(.np_entropy_guard_lag_draw(
          values, observed, resampled.ts, bw.y, bw.y.lag, bw.joint.y,
          bw.joint.y.lag, Srho.bivar))
      c(values, vapply(seq_len(lag.num),
        function(k) sum(values[seq_len(k)]), numeric(1)))
    }, progress = progress, comm = comm)
  rows <- matrix(unlist(parts, use.names = FALSE), ncol = 2L * lag.num,
                 byrow = TRUE)
  local.Srho <- rows[, seq_len(lag.num), drop = FALSE]
  local.cumulant <- rows[, lag.num + seq_len(lag.num), drop = FALSE]

  invisible(gc(FALSE))

  payload <- c(as.numeric(local.idx), as.vector(local.Srho), as.vector(local.cumulant))
  gathered <- mpi.gather.Robj(payload, root = 0L, comm = comm)

  if (rank == 0L) {
    chunks <- .npRmpi_sdept_numeric_chunks(gathered, size = size)
    Srho.bootstrap.mat <- matrix(NA_real_, boot.num, lag.num)
    Srho.cumulant.bootstrap.mat <- matrix(NA_real_, boot.num, lag.num)

    for (rr in seq_len(size)) {
      vals <- as.numeric(chunks[[rr]])
      if (!length(vals))
        next
      denom <- 1L + 2L * lag.num
      if ((length(vals) %% denom) != 0L)
        stop("npsdeptest MPI gather returned malformed bootstrap chunk", call. = FALSE)
      n.local <- length(vals) / denom
      idx <- as.integer(vals[seq_len(n.local)])
      offset <- n.local
      srho <- matrix(vals[offset + seq_len(n.local * lag.num)],
                     nrow = n.local,
                     ncol = lag.num)
      offset <- offset + n.local * lag.num
      cumulant <- matrix(vals[offset + seq_len(n.local * lag.num)],
                         nrow = n.local,
                         ncol = lag.num)
      Srho.bootstrap.mat[idx, ] <- srho
      Srho.cumulant.bootstrap.mat[idx, ] <- cumulant
    }

    if (!is.null(progress))
      .np_progress_activity_step(progress, done = boot.num)
    .npRmpi_bootstrap_transport_trace(
      what = "npsdeptest",
      event = "fanout.collective.done",
      fields = list(rank = rank, size = size, B = boot.num)
    )
    out <- list(
      Srho.bootstrap.mat = Srho.bootstrap.mat,
      Srho.cumulant.bootstrap.mat = Srho.cumulant.bootstrap.mat
    )
    mpi.bcast.Robj(out, rank = 0L, comm = comm)
    out
  } else {
    .npRmpi_bootstrap_transport_trace(
      what = "npsdeptest",
      event = "fanout.collective.done",
      fields = list(rank = rank, size = size, B = boot.num)
    )
    mpi.bcast.Robj(rank = 0L, comm = comm)
  }
}

npsdeptest <- function(data = NULL,
                       lag.num = 1,
                       method=c("integration","summation"),
                       bootstrap = TRUE,
                       B = 399,
                       random.seed = 42) {
  started <- proc.time()[["elapsed"]]
  .npRmpi_require_active_slave_pool(where = "npsdeptest()")
  if (.npRmpi_autodispatch_active()) {
    result <- .npRmpi_autodispatch_call(match.call(), parent.frame(), owner.name = "npsdeptest")
    return(.np_test_timed_result(result, started))
  }
  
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

  seed.state <- .np_rng_scope_capture(collective = .npRmpi_rng_scope_collective(),
                                      same.kind = TRUE)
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

    ## Matrix for resamples

    progress <- .np_progress_activity_begin(B, "Bootstrap replications", detail = NULL)
    on.exit(.np_progress_activity_end(progress), add = TRUE)

    if (.npRmpi_sdept_collective_context()) {
      plan <- .npRmpi_sdept_bootstrap_index_plan(length(data), B)
      post.boot.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      boot.out <- .npRmpi_sdept_collective_bootstrap(
        plan = plan,
        data = data,
        lag.num = lag.num,
        bw.y = bw.y,
        bw.y.lag = bw.y.lag,
        bw.joint.y = bw.joint.y,
        bw.joint.y.lag = bw.joint.y.lag,
        Srho.bivar = Srho.bivar,
        observed = Srho.vec,
        method = method,
        progress = progress
      )
      Srho.bootstrap.mat <- boot.out$Srho.bootstrap.mat
      Srho.cumulant.bootstrap.mat <- boot.out$Srho.cumulant.bootstrap.mat
      assign(".Random.seed", post.boot.seed, envir = .GlobalEnv)
    } else {
      Srho.vec.boot <- numeric()

      Srho.bootstrap.mat <- matrix(NA,B,(lag.num))
      Srho.cumulant.bootstrap.mat <- matrix(NA,B,(lag.num))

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
