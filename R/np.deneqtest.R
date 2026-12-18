## Function that implements the multivariate density equality test
## described in Li, Q., E. Maasoumi, and J.S. Racine (2009), "A
## Nonparametric Test for Equality of Distributions with Mixed
## Categorical and Continuous Data," Journal of Econometrics, Volume
## 148, pp 186-200.

.npdeneq_count_chunk_size <- function(pool.n,
                                      boot.num,
                                      byte.budget = 16 * 1024^2,
                                      progress.cap = 16L) {
  pool.n <- as.double(pool.n)[1L]
  boot.num <- as.integer(boot.num)[1L]
  by.memory <- floor(byte.budget / (8 * pool.n * 6))
  as.integer(max(1, min(boot.num, progress.cap, by.memory)))
}

.npdeneq_count_compression_eligible <- function(bw) {
  if (is.numeric(bw) || is.integer(bw))
    return(TRUE)

  kbw <- if (inherits(bw, "kbandwidth")) bw else
    tryCatch(kbandwidth(bw), error = function(e) NULL)
  if (is.null(kbw) ||
      !identical(kbw[["type", exact = TRUE]], "fixed"))
    return(FALSE)

  lower <- kbw[["ckerlb", exact = TRUE]]
  upper <- kbw[["ckerub", exact = TRUE]]
  !any(is.finite(lower) | is.finite(upper))
}

.npRmpi_deneq_collective_context <- function() {
  isTRUE(.npRmpi_autodispatch_called_from_bcast())
}

.npRmpi_deneq_bootstrap_index_plan <- function(pool.n, n1, n2, boot.num) {
  x.index <- matrix(NA_integer_, nrow = boot.num, ncol = n1)
  y.index <- matrix(NA_integer_, nrow = boot.num, ncol = n2)

  for (i in seq_len(boot.num)) {
    x.index[i, ] <- sample.int(pool.n, size = n1, replace = TRUE)
    y.index[i, ] <- sample.int(pool.n, size = n2, replace = TRUE)
  }

  list(x = x.index, y = y.index)
}

.npRmpi_deneq_numeric_chunks <- function(gathered, size) {
  size <- as.integer(size)[1L]
  if (is.na(size) || size < 1L)
    stop("invalid MPI gather size")

  if (is.matrix(gathered)) {
    if (!identical(ncol(gathered), size))
      stop("npdeneqtest MPI gather returned malformed matrix output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.array(gathered)) {
    dims <- dim(gathered)
    if (length(dims) < 2L || !identical(dims[[length(dims)]], size))
      stop("npdeneqtest MPI gather returned malformed array output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.list(gathered)) {
    if (!identical(length(gathered), size))
      stop("npdeneqtest MPI gather returned malformed list output", call. = FALSE)
    return(gathered)
  }

  chunks <- as.list(gathered)
  if (!identical(length(chunks), size))
    stop("npdeneqtest MPI gather returned malformed atomic output", call. = FALSE)
  chunks
}

.npRmpi_deneq_collective_bootstrap <- function(plan,
                                               z,
                                               bw.x,
                                               bw.y,
                                               teststat,
                                               teststat.counted.batch = NULL,
                                               compress.bootstrap = FALSE,
                                               progress = NULL,
                                               comm = 1L) {
  boot.num <- nrow(plan$x)
  if (!identical(nrow(plan$y), boot.num))
    stop("npdeneqtest bootstrap index plan is malformed", call. = FALSE)

  size <- mpi.comm.size(comm)
  rank <- mpi.comm.rank(comm)

  local.idx <- seq_len(boot.num)
  local.idx <- local.idx[(local.idx - 1L) %% size == rank]
  .npRmpi_bootstrap_transport_trace(
    what = "npdeneqtest",
    event = "fanout.collective.start",
    fields = list(rank = rank, size = size, B = boot.num, local = length(local.idx))
  )

  chunk.size <- if (compress.bootstrap) .npdeneq_count_chunk_size(
    pool.n = nrow(z), boot.num = ceiling(boot.num / size)) else 1L
  parts <- .npRmpi_bootstrap_collective_apply(
    boot.num, chunk.size, function(ids, pos) {
      if (compress.bootstrap) {
        x.count <- matrix(0, nrow = nrow(z), ncol = length(ids))
        y.count <- matrix(0, nrow = nrow(z), ncol = length(ids))
        for (jj in seq_along(ids)) {
          x.count[, jj] <- tabulate(plan$x[ids[[jj]], ], nbins = nrow(z))
          y.count[, jj] <- tabulate(plan$y[ids[[jj]], ], nbins = nrow(z))
        }
        output.boot <- .npRmpi_with_local_regression(teststat.counted.batch(
          z = z, x.count = x.count, y.count = y.count, bw.x = bw.x, bw.y = bw.y,
          n1 = ncol(plan$x), n2 = ncol(plan$y)))
      } else {
        output.boot <- .npRmpi_with_local_regression(teststat(
          data.frame(z[plan$x[ids, ], , drop = FALSE]),
          data.frame(z[plan$y[ids, ], , drop = FALSE]), bw.x, bw.y))
      }
      cbind(Tn = output.boot[["Tn"]], In = output.boot[["In"]])
    }, progress = progress, comm = comm)
  rows <- do.call(rbind, parts)
  local.Tn <- if (length(local.idx)) rows[, "Tn"] else numeric()
  local.In <- if (length(local.idx)) rows[, "In"] else numeric()

  payload <- c(as.numeric(local.idx), local.Tn, local.In)
  gathered <- mpi.gather.Robj(payload, root = 0L, comm = comm)

  if (rank == 0L) {
    chunks <- .npRmpi_deneq_numeric_chunks(gathered, size = size)
    Tn.vector <- numeric(boot.num)
    In.vector <- numeric(boot.num)

    for (rr in seq_len(size)) {
      vals <- as.numeric(chunks[[rr]])
      if (!length(vals))
        next
      if ((length(vals) %% 3L) != 0L)
        stop("npdeneqtest MPI gather returned malformed bootstrap chunk", call. = FALSE)
      n.local <- length(vals) / 3L
      idx <- as.integer(vals[seq_len(n.local)])
      Tn.vector[idx] <- vals[n.local + seq_len(n.local)]
      In.vector[idx] <- vals[2L * n.local + seq_len(n.local)]
    }

    out <- list(Tn = Tn.vector, In = In.vector)
    if (!is.null(progress))
      progress <- .np_progress_step(progress, done = boot.num)
    .npRmpi_bootstrap_transport_trace(
      what = "npdeneqtest",
      event = "fanout.collective.done",
      fields = list(rank = rank, size = size, B = boot.num)
    )
    mpi.bcast.Robj(out, rank = 0L, comm = comm)
    out
  } else {
    .npRmpi_bootstrap_transport_trace(
      what = "npdeneqtest",
      event = "fanout.collective.done",
      fields = list(rank = rank, size = size, B = boot.num)
    )
    mpi.bcast.Robj(rank = 0L, comm = comm)
  }
}

# Both samples and all resamples use the same smoothing specification.
.npdeneq_check_kernel <- function(bwtype, ckertype, ckerbound = "none",
                                  ckerlb = NULL, ckerub = NULL,
                                  okertype = NULL, ordered = FALSE) {
  # The directed cross sum and its studentizer require a symmetric kernel.
  # Compact symmetric kernels are allowed; domain normalization is not.
  if (!identical(bwtype, "fixed") || identical(ckertype, "beta") ||
      (!is.null(ckerbound) && !identical(ckerbound, "none")) ||
      any(is.finite(ckerlb)) || any(is.finite(ckerub)))
    stop('npdeneqtest requires fixed bandwidths and symmetric kernels without boundary normalization; use bwtype = "fixed", ckerbound = "none", and a Gaussian, Epanechnikov or uniform kernel',
         call. = FALSE)
  if (isTRUE(ordered) && identical(okertype, "racineliyan"))
    stop("npdeneqtest requires a symmetric ordered kernel with constant self-diagonal; the Racine-Li-Yan ordered kernel is not supported by this test",
         call. = FALSE)
  invisible(NULL)
}

.npdeneq_validate_bandwidth <- function(bw) {
  if (is.numeric(bw)) return(bw)
  # These effective fields are shared by density and kernel bandwidths.
  # Do not reconstruct an object (or reissue its constructor warnings).
  .npdeneq_check_kernel(bw[["type", exact = TRUE]],
    bw[["ckertype", exact = TRUE]], bw[["ckerbound", exact = TRUE]],
    bw[["ckerlb", exact = TRUE]], bw[["ckerub", exact = TRUE]],
    bw[["okertype", exact = TRUE]], any(bw[["iord", exact = TRUE]]))
  bw
}

.npdeneq_select_bandwidth <- function(x, bwmethod = "cv.ls",
    bwtype = c("fixed", "generalized_nn", "adaptive_nn"),
    ckertype = c("gaussian", "epanechnikov", "uniform", "beta"),
    ckerbound = c("none", "range", "fixed"),
    okertype = c("liracine", "wangvanryzin", "racineliyan"), ...) {
  bwtype <- match.arg(bwtype)
  ckertype <- match.arg(ckertype)
  ckerbound <- match.arg(ckerbound)
  okertype <- match.arg(okertype)
  .npdeneq_check_kernel(bwtype, ckertype, ckerbound,
    okertype = okertype, ordered = any(vapply(x, is.ordered, logical(1L))))
  .np_progress_select_bandwidth_enhanced("Computing bandwidths",
    npudensbw(dat = x, bwmethod = bwmethod, bwtype = bwtype,
              ckertype = ckertype, ckerbound = ckerbound,
              okertype = okertype, ...))
}

.npdeneq_bandwidth_signature <- function(bw, x) {
  kbw <- if (inherits(bw, "kbandwidth")) bw else if (is.numeric(bw))
    kbandwidth.numeric(bw, xdati = untangle(x), xnames = names(x)) else
    kbandwidth(bw)
  # Ignore search/call/sample-size bookkeeping; compare the fields actually
  # consumed by kernel sums, including categorical support and normalization.
  fields <- c("bw", "type", "ckertype", "ckerorder", "ckerlb", "ckerub",
              "ukertype", "okertype", "icon", "iuno", "iord", "xmcv")
  out <- lapply(fields, function(name) kbw[[name, exact = TRUE]])
  names(out) <- fields
  out$bw <- unname(as.double(out$bw))
  out$ckerorder <- as.integer(out$ckerorder)
  out
}

# One declared domain belongs to the test, not to individual contractions.
.npdeneq_common_support <- function(x, y, bandwidths = list()) {
  for (j in seq_along(x)) {
    ordered <- is.ordered(x[[j]])
    categorical <- is.factor(x[[j]])
    if (categorical != is.factor(y[[j]]) ||
        ordered != is.ordered(y[[j]]))
      stop("density-equality samples must have matching variable types", call. = FALSE)
    if (!categorical) next
    domains <- c(list(y[[j]]), lapply(bandwidths, function(bw) {
      if (is.null(bw) || is.numeric(bw)) return(NULL)
      dati <- bw[["xdati", exact = TRUE]]
      if (length(dati[["all.lev"]]) != ncol(x) ||
          !identical(unname(dati[["iord"]][j]), ordered) ||
          !identical(unname(dati[["iuno"]][j]), !ordered))
        stop("density-equality bandwidth types must match the samples", call. = FALSE)
      .np_factor_with_levels(character(), levels = dati[["all.lev"]][[j]], ordered = ordered)
    }))
    common <- x[[j]]
    for (domain in domains) {
      if (is.null(domain) || identical(levels(common), levels(domain))) next
      # Reuse the established declared-support policy, without changing its
      # entropy consumers or inferring an order for qualitative categories.
      common <- .np_entropy_factor_support(common, domain)$x
    }
    levels <- levels(common)
    if (!identical(levels(x[[j]]), levels)) x[[j]] <- common
    if (!identical(levels(y[[j]]), levels))
      y[[j]] <- .np_factor_with_levels(y[[j]], levels = levels, ordered = ordered)
  }
  list(x = x, y = y)
}

.npdeneq_prepare_bandwidth <- function(bw, x) {
  bw <- .npdeneq_validate_bandwidth(bw)
  dati <- untangle(x)
  if (is.numeric(bw))
    return(kbandwidth.numeric(bw, xdati = dati, xnames = names(x), nobs = nrow(x)))
  kbw <- if (inherits(bw, "kbandwidth")) bw else kbandwidth(bw)
  for (kind in c("icon", "iuno", "iord"))
    if (!identical(unname(kbw[[kind, exact = TRUE]]), unname(dati[[kind]])))
      stop("density-equality bandwidth types must match the samples", call. = FALSE)
  if (identical(kbw[["xdati"]][["all.lev"]], dati[["all.lev"]]))
    return(kbw)
  # Rebuild metadata through the canonical constructor, never by mutating
  # bandwidth slots. Ordered density-to-kernel translation has already occurred.
  args <- kbw[c("bw", "ckertype", "ckerorder", "ckerbound", "ckerlb",
               "ckerub", "ukertype", "okertype")]
  args$bwtype <- kbw[["type"]]
  args$xdati <- dati
  args$xnames <- names(x)
  args$nobs <- nrow(x)
  do.call(kbandwidth.numeric, args)
}

.npdeneq_reference_bandwidth <- function(bw, n1, n2) {
  # Equal weighting of the two density risks gives variance coefficient 1/nH.
  # Preserve the pooled spread; change only the reference sample-size factors.
  bw <- .npdeneq_validate_bandwidth(bw)
  kbw <- if (inherits(bw, "kbandwidth")) bw else kbandwidth(bw)
  n1 <- as.double(n1)
  n2 <- as.double(n2)
  nH <- 2 / (1 / n1 + 1 / n2)
  ratio <- (n1 + n2) / nH
  exponent <- 1 / (2 * kbw[["ckerorder"]] + kbw[["ncon"]])
  adjusted <- kbw[["bw"]]
  continuous <- kbw[["icon"]]
  adjusted[continuous] <- adjusted[continuous] * ratio^exponent
  categorical <- which(!continuous)
  adjusted[categorical] <- adjusted[categorical] * ratio^(2 * exponent)
  upper <- vapply(categorical, function(j) {
    nlev <- kbw[["xdati"]][["all.nlev"]][[j]]
    if (kbw[["iord"]][j]) oMaxL(nlev, kbw[["okertype"]]) else
      uMaxL(nlev, kbw[["ukertype"]])
  }, numeric(1L))
  capped <- categorical[adjusted[categorical] > upper]
  if (length(capped)) {
    warning(paste0("npdeneqtest: harmonic-mean bandwidth adjustment reached ",
      "the categorical kernel upper bound for: ",
      paste(kbw[["xnames"]][capped], collapse = ", ")), call. = FALSE)
    adjusted[categorical] <- pmin(adjusted[categorical], upper)
  }
  args <- kbw[c("ckertype", "ckerorder", "ckerbound", "ckerlb",
                "ckerub", "ukertype", "okertype", "xdati", "xnames", "nobs")]
  args$bw <- adjusted
  args$bwtype <- kbw[["type"]]
  # Uniform order has already been resolved by the density-to-kernel owner.
  if (identical(args$ckertype, "uniform")) args$ckerorder <- NULL
  do.call(kbandwidth.numeric, args)
}

.npdeneq_common_bandwidth <- function(x, y, bw.x, bw.y,
                                      bandwidth.compute = TRUE, ...) {
  if (is.null(bw.x) && is.null(bw.y)) {
    # Manual scale factors retain their historical first-sample interpretation.
    bandwidth.compute <- npValidateScalarLogical(bandwidth.compute, "bandwidth.compute")
    if (!bandwidth.compute)
      return(.npdeneq_prepare_bandwidth(
        .npdeneq_select_bandwidth(x, bandwidth.compute = FALSE, ...), x))
    pool <- rbind(x, y)
    pooled <- .npdeneq_prepare_bandwidth(
      .npdeneq_select_bandwidth(pool, bandwidth.compute = TRUE, ...), pool)
    return(.npdeneq_reference_bandwidth(pooled, nrow(x), nrow(y)))
  }
  if (!is.null(bw.x)) bw.x <- .npdeneq_prepare_bandwidth(bw.x, x)
  if (!is.null(bw.y)) bw.y <- .npdeneq_prepare_bandwidth(bw.y, x)
  if (is.null(bw.x)) return(bw.y)
  if (is.null(bw.y)) return(bw.x)
  if (!identical(.npdeneq_bandwidth_signature(bw.x, x),
                 .npdeneq_bandwidth_signature(bw.y, x)))
    stop("npdeneqtest requires one common bandwidth and kernel specification; supply only bw.x or bw.y, or equivalent values for both",
         call. = FALSE)
  bw.x
}

npdeneqtest <- function(x = NULL,
                        y = NULL,
                        bw.x = NULL,
                        bw.y = NULL,
                        B = 399,
                        random.seed = 42,
                        ...) {
  started <- proc.time()[["elapsed"]]

  if (...length())
    npRejectLegacyBootstrapCount(names(list(...)), "npdeneqtest")
  .npRmpi_require_active_slave_pool(where = "npdeneqtest()")
  if (.npRmpi_autodispatch_active()) {
    result <- .npRmpi_autodispatch_call(match.call(), parent.frame(), owner.name = "npdeneqtest")
    return(.np_test_timed_result(result, started))
  }

  ## Some testing of input values

  if(is.null(x) || is.null(y)) stop(" you must provide x and y data")
  if(!is.data.frame(x) || !is.data.frame(y)) stop(" x and y must be data frames")
  if(!identical(names(data.frame(x)),names(data.frame(y)))) stop(" data frames x and y must have identical variable names")
  if(B < 9) stop(" number of bootstrap replications must be >= 9")


  ## The two samples are independent. Establish their complete rows once,
  ## before selection, pooled resampling and sample-size denominators.
  if (anyNA(x)) x <- stats::na.omit(x)
  if (anyNA(y)) y <- stats::na.omit(y)
  if (nrow(x) < 2L || nrow(y) < 2L)
    stop("x and y must each contain at least two complete observations")

  support <- .npdeneq_common_support(x, y,
    list(bw.x, bw.y, if (is.null(bw.x) && is.null(bw.y)) list(...)[["bws"]]))
  x <- support$x
  y <- support$y
  bw.x <- .npdeneq_common_bandwidth(x, y, bw.x, bw.y, ...)
  bw.y <- bw.x

  ## Save seed prior to setting

  seed.state <- .np_rng_scope_capture(collective = .npRmpi_rng_scope_collective(),
                                      same.kind = TRUE)
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)


  ## First, define test statistic function. This will return the
  ## standardized and unstandardized test statistic along with its
  ## estimated variance.

  teststat <- function(x,y,bw.x,bw.y) {

    ## Get n1 and n2, number of rows in x and y

    n1 <- nrow(x)
    n2 <- nrow(y)

    ## First, compute the In statistic

    ksum.1 <- .npksum_power12(txdat=x,
                              bws=bw.x,
                              leave.one.out=TRUE,
                              bandwidth.divide=TRUE)
    sum.1 <- sum(ksum.1$ksum)
    sum2.1 <- sum(ksum.1$ksum.power2)

    ksum.2 <- .npksum_power12(txdat=y,
                              bws=bw.y,
                              leave.one.out=TRUE,
                              bandwidth.divide=TRUE)
    sum.2 <- sum(ksum.2$ksum)
    sum2.2 <- sum(ksum.2$ksum.power2)

    ksum.3 <- .npksum_power12(txdat=x,
                              exdat=y,
                              bws=bw.x,
                              leave.one.out=FALSE,
                              bandwidth.divide=TRUE)
    sum.3 <- sum(ksum.3$ksum)
    sum2.3 <- sum(ksum.3$ksum.power2)

    ## sum.4 and sum.3 are identical...
    
    In <- sum.1/(n1*(n1-1))+sum.2/(n2*(n2-1))-2*sum.3/(as.double(n1)*n2)

    ## Next, compute sigma^2_n

    ## sum.4 and sum.3 are identical

    sigma2.n<- 2*(sum2.1/(n1^2*(n1-1)^2)+sum2.2/(n2^2*(n2-1)^2)+2*sum2.3/(n1^2*n2^2))

    ## Finally, compute Tn, the standardized statistic

    Tn <- In/sqrt(sigma2.n)
    
    return(list(Tn=Tn,In=In))
    
  } ## End of test statistic

  teststat.counted.batch <- function(z, x.count, y.count,
                                     bw.x, bw.y, n1, n2) {
    x.count <- as.matrix(x.count)
    y.count <- as.matrix(y.count)

    ksum.x <- npksum(
      txdat = z,
      tydat = x.count,
      exdat = z,
      bws = bw.x,
      bandwidth.divide = TRUE
    )[["ksum", exact = TRUE]]
    dim(ksum.x) <- dim(x.count)
    sum.1 <- colSums(x.count *
                     (ksum.x - as.numeric(self.diagonal.x[["ksum", exact = TRUE]])))
    sum.3 <- colSums(y.count * ksum.x)

    ksum.x2 <- npksum(
      txdat = z,
      tydat = x.count,
      exdat = z,
      bws = bw.x,
      kernel.pow = 2,
      bandwidth.divide = TRUE
    )[["ksum", exact = TRUE]]
    dim(ksum.x2) <- dim(x.count)
    sum2.1 <- colSums(x.count *
                      (ksum.x2 - as.numeric(self.diagonal.x[["ksum.power2", exact = TRUE]])))
    sum2.3 <- colSums(y.count * ksum.x2)

    ksum.y <- npksum(
      txdat = z,
      tydat = y.count,
      exdat = z,
      bws = bw.y,
      bandwidth.divide = TRUE
    )[["ksum", exact = TRUE]]
    dim(ksum.y) <- dim(y.count)
    sum.2 <- colSums(y.count *
                     (ksum.y - as.numeric(self.diagonal.y[["ksum", exact = TRUE]])))

    ksum.y2 <- npksum(
      txdat = z,
      tydat = y.count,
      exdat = z,
      bws = bw.y,
      kernel.pow = 2,
      bandwidth.divide = TRUE
    )[["ksum", exact = TRUE]]
    dim(ksum.y2) <- dim(y.count)
    sum2.2 <- colSums(y.count *
                      (ksum.y2 - as.numeric(self.diagonal.y[["ksum.power2", exact = TRUE]])))

    In <- sum.1 / (n1 * (n1 - 1)) +
      sum.2 / (n2 * (n2 - 1)) -
      2 * sum.3 / (as.double(n1) * n2)
    sigma2.n <- 2 * (
      sum2.1 / (n1^2 * (n1 - 1)^2) +
      sum2.2 / (n2^2 * (n2 - 1)^2) +
      2 * sum2.3 / (n1^2 * n2^2)
    )

    list(Tn = In / sqrt(sigma2.n), In = In)
  }

  compress.bootstrap <-
    .npdeneq_count_compression_eligible(bw.x) &&
    .npdeneq_count_compression_eligible(bw.y)
  bootstrap.pool <- data.frame(rbind(x, y))
  self.diagonal.x <- self.diagonal.y <- NULL
  if (compress.bootstrap) {
    self.diagonal.x <- .npksum_power12(
      txdat = bootstrap.pool[1L, , drop = FALSE],
      bws = bw.x,
      bandwidth.divide = TRUE
    )
    self.diagonal.y <- .npksum_power12(
      txdat = bootstrap.pool[1L, , drop = FALSE],
      bws = bw.y,
      bandwidth.divide = TRUE
    )
  }

  ## Now write a bootstrap function for the test statistic
  
  teststat.boot <- function(x,y,bw.x,bw.y) {
    n1 <- nrow(x)
    n2 <- nrow(y)
    ## Resample from pooled data
    z <- bootstrap.pool
    x.index <- sample.int(nrow(z), size = n1, replace = TRUE)
    y.index <- sample.int(nrow(z), size = n2, replace = TRUE)
    x.bootstrap <- data.frame(z[x.index, , drop = FALSE])
    y.bootstrap <- data.frame(z[y.index, , drop = FALSE])
    output.boot <- teststat(x.bootstrap, y.bootstrap, bw.x, bw.y)
    return(list(Tn=output.boot$Tn,
                In=output.boot$In))
  }
  
  Tn.vector <- numeric(B)
  In.vector <- numeric(B)

  progress <- .np_progress_begin("Bootstrap replications", total = B, surface = "bootstrap")

  if (.npRmpi_deneq_collective_context()) {
    z <- data.frame(rbind(x, y))
    plan <- .npRmpi_deneq_bootstrap_index_plan(
      pool.n = nrow(z),
      n1 = nrow(x),
      n2 = nrow(y),
      boot.num = B
    )
    post.boot.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    boot.out <- .npRmpi_deneq_collective_bootstrap(
      plan = plan,
      z = z,
      bw.x = bw.x,
      bw.y = bw.y,
      teststat = teststat,
      teststat.counted.batch = teststat.counted.batch,
      compress.bootstrap = compress.bootstrap,
      progress = progress
    )
    Tn.vector <- boot.out$Tn
    In.vector <- boot.out$In
    assign(".Random.seed", post.boot.seed, envir = .GlobalEnv)
  } else if (compress.bootstrap) {
    pool.n <- nrow(bootstrap.pool)
    n1 <- nrow(x)
    n2 <- nrow(y)
    chunk.size <- .npdeneq_count_chunk_size(pool.n, B)

    for (start in seq.int(1L, B, by = chunk.size)) {
      stopi <- min(B, start + chunk.size - 1L)
      idx <- seq.int(start, stopi)
      x.count <- matrix(0, nrow = pool.n, ncol = length(idx))
      y.count <- matrix(0, nrow = pool.n, ncol = length(idx))

      for (jj in seq_along(idx)) {
        x.count[, jj] <- tabulate(
          sample.int(pool.n, size = n1, replace = TRUE),
          nbins = pool.n
        )
        y.count[, jj] <- tabulate(
          sample.int(pool.n, size = n2, replace = TRUE),
          nbins = pool.n
        )
      }

      output.boot <- teststat.counted.batch(
        z = bootstrap.pool,
        x.count = x.count,
        y.count = y.count,
        bw.x = bw.x,
        bw.y = bw.y,
        n1 = n1,
        n2 = n2
      )
      Tn.vector[idx] <- output.boot[["Tn"]]
      In.vector[idx] <- output.boot[["In"]]
      for (i in idx)
        progress <- .np_progress_step(progress, done = i)
    }
  } else {
    for (i in seq_len(B)) {
      output.boot <- teststat.boot(x,y,bw.x,bw.y)
      Tn.vector[i] <- output.boot$Tn
      In.vector[i] <- output.boot$In
      progress <- .np_progress_step(progress, done = i)
    }
  }

  progress <- .np_progress_end(progress)

  ## Compute the test statistic
  
  # All ranks enter this observed stage together. Let the existing kernel-sum
  # owner share its rows; independently assigned bootstrap work stays local.
  output <- .np_progress_activity_run("Computing test statistic",
    .np_with_compiled_fit_progress("Computing test statistic",
      max(nrow(x), nrow(y)), expr = teststat(x, y, bw.x, bw.y)))
  
  ## Compute empirical P-values - the number of resampled statistics
  ## more extreme than the original statistic
  
  Tn.P <- .np_bootstrap_upper_tail_pvalue(Tn.vector, output$Tn)
  In.P <- .np_bootstrap_upper_tail_pvalue(In.vector, output$In)
  
  ## Restore seed

  .np_rng_scope_restore(seed.state)
  
  result <- deneqtest(Tn=output$Tn,
            In=output$In,
            Tn.bootstrap=Tn.vector,
            In.bootstrap=In.vector,                
            Tn.P=Tn.P,
            In.P=In.P,
            boot.num=B)
  result <- .np_profile_samples(result, x, y)
  .np_test_timed_result(result, started)
}
