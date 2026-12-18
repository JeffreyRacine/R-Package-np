npqcmstest <- function(formula,
                       data = NULL,
                       subset,
                       xdat,
                       ydat,
                       model = stop(paste(sQuote("model")," has not been provided")),
                       tau = 0.5,
                       distribution = c("bootstrap", "asymptotic"),
                       bwydat = c("y","varepsilon"),
                       boot.method=c("iid","wild","wild-rademacher"),
                       B = 399,
                       pivot = TRUE,
                       density.weighted = TRUE,
                       random.seed = 42,
                       ...) {
  started <- proc.time()[["elapsed"]]
  if (missing(formula) && !missing(xdat) && !missing(ydat)) {
    frame.args <- substitute(list(...))[-1L]
    if (!missing(subset)) frame.args <- c(list(subset = quote(subset)), frame.args)
    .np_reject_native_frame_args(frame.args)
  }

  if (missing(formula) && !missing(xdat) && !missing(ydat) &&
      .np_data_formal_supplied(sys.call(), sys.function()))
    .np_native_data_error()


  if (...length())
    npRejectLegacyBootstrapCount(names(.np_formula_dispatch_args(NULL, substitute(list(...))[-1L],
      environment(), omit.subset = FALSE)), "npqcmstest")

  .np_cms_validate_model(model, quantile = TRUE)

  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) ||
      tau <= 0 || tau >= 1)
    stop("tau must be a finite scalar in (0,1)")
  model.tau <- model[["tau", exact = TRUE]]
  if (!is.numeric(model.tau) || length(model.tau) != 1L ||
      !is.finite(model.tau) || tau != model.tau)
    stop("tau must match the single quantile fitted by model")

  if(B < 9) stop("number of bootstrap replications must be >= 9")

  ## checking for consistent interface usage
  miss.xy = c(missing(xdat),missing(ydat))
  miss.f = missing(formula)
    
  if (any(miss.xy) && !all(miss.xy))
    stop("one of, but not both, xdat and ydat was specified")
  else if(all(miss.xy) & miss.f)
    stop("xdat, and ydat, are missing, and no formula is specified.")
  else if(all(miss.xy) & !miss.f){
    mf.args <- list(formula = formula, data = data, na.action = na.omit)
    if (!missing(subset))
      mf.args[c("data", "subset")] <- .np_formula_subset_inputs(
        data, match.call()[["subset"]], parent.frame())
    mf <- do.call(model.frame, mf.args)
    ydat <- model.response(mf)
    xdat <- mf[, .np_formula_term_names(attr(attr(mf, "terms"),"term.labels")), drop = FALSE]

    na.index <- unclass(attr(mf,"na.action"))
  } else if(!miss.f){
    stop(paste("A formula was specified along with xdat and ydat.\n",
               "Please see the documentation on proper interface usage."))
  } else {
    xdat = toFrame(xdat)
    
    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(xdat))
    rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Data has no rows without NAs")

    xdat <- .np_data_rows(xdat, keep.rows)
    ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)

    na.index <- which(!keep.rows)
  }

  model <- .np_cms_compact_model(model, xdat, ydat)

  ## Save seed prior to setting

  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)


  distribution = match.arg(distribution)
  boot.method = match.arg(boot.method)
  bwydat = match.arg(bwydat)  

  qresidual <- function(resid, tau) {
    resid.dim <- dim(resid)
    n.obs <- length(resid)
    out <- rep.int(-tau, n.obs)
    nonmissing <- !is.na(resid)
    out[nonmissing & resid <= 0] <- 1 - tau
    out[!nonmissing] <- NA_real_
    dim(out) <- resid.dim
    out
  }

  ## Here we go...

  model.resid <- residuals(model, type = "response")

  n = length(model.resid)

  ## ydat is model's residuals, xdat all regressors with types


  ## What are the optimal bandwidths? We could proceed to use those
  ## for the conditional expectation with raw y, or along the lines of
  ## Zheng (1998) does GCV where the dep var is varepsilon...

  if(bwydat == "y") {
    bw <- .np_progress_select_bandwidth_enhanced("Computing bandwidths", npregbw(xdat=xdat, ydat=model$y, ...))
  } else if(bwydat == "varepsilon"){
    varepsilon <- qresidual(model.resid, tau)
    bw <- .np_progress_select_bandwidth_enhanced("Computing bandwidths", npregbw(xdat=xdat, ydat=varepsilon, ...))
  }

  # Resolve the kernel once; selection-only dots do not belong to npksum.
  kernel.bw <- kbandwidth(bw)

  ## Now define the Jn test statistic that takes arguments xdat, the
  ## residual vector, the bandwidth object, and the number of bootstrap
  ## replications

  fhat <- 1

  prodh <- if (bw$ncon == 0) 1.0
  else
    prod(kernel.bw$bw[kernel.bw$icon])

  if (!density.weighted)
    fhat <- npksum(txdat = xdat,
                   bws = kernel.bw, leave.one.out = TRUE,
                   bandwidth.divide = TRUE)$ksum/n

  if(min(fhat) == 0)
  stop(paste(sep="","\nAttempt to divide by zero density.",
             "\nYou can try re-running the test with `density.weighted=TRUE'\n"))

  In <- function(xdat, model.resid, bw) {
    
    ## n is the number of observations

    n <- length(model.resid)

    ## Compute In (equation 2.10, Hsiao/Li/racine 2005)
    ## Residuals in cms test replaced with varepsilon
    
    varepsilon <- qresidual(model.resid, tau)

    return( sum(varepsilon*npksum(txdat=xdat,
                                  tydat=varepsilon,
                                  bws=kernel.bw,
                                  leave.one.out=TRUE,
                                  bandwidth.divide=TRUE)$ksum/fhat)/n^2 )
  }

  Omega.hat <- function(xdat, model.resid, bw) {
  
    ## Variance of In (equation 2.11, Hsiao/Li/racine 2005)
    n <- length(model.resid)

    ## Residuals in cms test replaced with varepsilon
    
    varepsilon <- qresidual(model.resid, tau)

    return( 2*prodh*
           sum(varepsilon^2*
               npksum(txdat=xdat,
                      tydat=varepsilon^2,
                      bws=kernel.bw,
                      leave.one.out=TRUE,
                      kernel.pow=2,
                      bandwidth.divide=TRUE)$ksum/fhat^2)/n^2 )
  }

  Jn <- function(xdat, model.resid, bw) {
    ## Compute the statistic, supposed to be N(0,1) asymptotically
    n <- length(model.resid)
    n*sqrt(prodh)*In(xdat, model.resid, bw)/sqrt(Omega.hat(xdat, model.resid, bw))
  }


  ## Now conduct a wild bootstrap.. yhat is the fitted model, and we have
  ## rq.resid above... these are external in scope to boot.wild

  yhat <- fitted(model)

  ## data is y,xdat for the rq model...

  draw.wild.mult <- function(n.obs, a, b, p.a) {
    u <- stats::runif(n.obs)
    mult <- rep.int(b, n.obs)
    mult[u <= p.a] <- a
    mult
  }

  resid.wild <- function(model.resid) {

    a <- -0.6180339887499 # (1-sqrt(5))/2
    P.a <-0.72360679774998 # (1+sqrt(5))/(2*sqrt(5))
    b <- 1.6180339887499 #(1+sqrt(5))/2

    ## Use the wild bootstrap to get a bootstrap vector for y under
    ## the null that the model is correct. Alternatively, we could
    ## pairwise resample Z={y,xdat}. Since the errors will likely be
    ## non-zero, first render mean zero, apply the wild bootstrap,
    ## then add back in the mean

    resid.mean <- mean(model.resid)
    y.star <- yhat + (model.resid - resid.mean) *
      draw.wild.mult(length(model.resid), a, b, P.a) +
      resid.mean

    suppressWarnings(resid <- .np_cms_refit_residuals(model, y.star, tau))

    resid
  }

  resid.wild.rademacher <- function(model.resid) {

    a <- -1
    P.a <- 0.5
    b <- 1

    ## Use the wild bootstrap to get a bootstrap vector for y under
    ## the null that the model is correct, using Rademacher variables

    resid.mean <- mean(model.resid)
    y.star <- yhat + (model.resid - resid.mean) *
      draw.wild.mult(length(model.resid), a, b, P.a) +
      resid.mean

    suppressWarnings(resid <- .np_cms_refit_residuals(model, y.star, tau))

    resid
  }

  resid.iid <- function(model.resid) {

    ## Simple iid resampling

    y.star <- yhat + model.resid[sample.int(length(model.resid), replace = TRUE)]

    suppressWarnings(resid <- .np_cms_refit_residuals(model, y.star, tau))

    resid
  }

  if(distribution == "bootstrap"){
    Sn.bootstrap <- numeric(B)
    progress <- .np_progress_begin("Bootstrap replications", total = B, surface = "bootstrap")
    chunk.size <- .np_cms_bootstrap_chunk_size(
      n = n,
      boot.num = B,
      pivot = pivot
    )
    for (start in seq.int(1L, B, by = chunk.size)) {
      stopi <- min(B, start + chunk.size - 1L)
      idx <- seq.int(start, stopi)
      residuals.chunk <- matrix(NA_real_, nrow = n, ncol = length(idx))

      for (jj in seq_along(idx)) {
        ii <- idx[[jj]]
        residuals.chunk[, jj] <- if(boot.method == "iid") {
          resid.iid(model.resid)
        } else if(boot.method == "wild") {
          resid.wild(model.resid)
        } else {
          resid.wild.rademacher(model.resid)
        }
        progress <- .np_progress_step(progress)
      }

      score <- qresidual(residuals.chunk, tau)
      statistic <- .np_cms_statistics_batch(
        xdat = xdat,
        score = score,
        bw = kernel.bw,
        fhat = fhat,
        prodh = prodh,
        pivot = pivot,
        kernel.args = list()
      )
     Sn.bootstrap[idx] <- if (pivot) statistic[["Jn"]] else statistic[["In"]]
      progress <- .np_progress_step(progress, done = max(idx))
    }
    progress <- .np_progress_end(progress)
    Sn.bootstrap <- sort(Sn.bootstrap)
  }

  ##  Return a list containing the test statistic etc.

  tIn = In(xdat, model.resid, bw)
  to.h = Omega.hat(xdat, model.resid, bw)

  s.d =
    if (pivot) 1.0
    else sqrt(to.h/prodh)/n

  if(distribution == "asymptotic") {
    
    tJn = list(
      Jn = n*sqrt(prodh)*tIn/sqrt(to.h),
      In = tIn,
      Omega.hat = to.h,
      q.90=qnorm(p = .90, sd = s.d),
      q.95=qnorm(p = .95, sd = s.d),
      q.99=qnorm(p = .99, sd = s.d),
      bw = bw,
      Jn.bootstrap = NA,
      In.bootstrap = NA,
      pivot = pivot)

    Sn = if (pivot) tJn$Jn else tIn

    tJn$P <- (1-pnorm(Sn, sd = s.d))

  } else {
    tJn = list(
      Jn = n*sqrt(prodh)*tIn/sqrt(to.h),
      In = tIn,
      Omega.hat = to.h,
      q.90=Sn.bootstrap[ceiling(0.90*B)],
      q.95=Sn.bootstrap[ceiling(0.95*B)],
      q.99=Sn.bootstrap[ceiling(0.99*B)],
      bw=bw,
      Jn.bootstrap = if(pivot) Sn.bootstrap else NA,
      In.bootstrap = if(pivot) NA else Sn.bootstrap,
      pivot = pivot
      )

    Sn = if (pivot) tJn$Jn else tIn

    tJn$P <- .np_bootstrap_upper_tail_pvalue(Sn.bootstrap, Sn)

    
  }
  
  ## Restore seed

  .np_rng_scope_restore(seed.state)
  
  result <- cmstest(Jn = tJn$Jn,
          In = tJn$In,
          Omega.hat = tJn$Omega.hat,
          sd = s.d,
          q.90 = tJn$q.90,
          q.95 = tJn$q.95,
          q.99 = tJn$q.99,
          P = tJn$P,
          bws = bw,
          distribution = distribution,
          Jn.bootstrap = tJn$Jn.bootstrap,
          In.bootstrap = tJn$In.bootstrap,
          pivot = pivot,
          model = model,
          boot.method = boot.method,
          boot.num = B,
          na.index = na.index)
  result <- .np_profile_describe(result, "Test predictor", xdat)
  .np_test_timed_result(result, started)
}
