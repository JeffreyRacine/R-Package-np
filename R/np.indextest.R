.indextest_recipe <- function(bw) {
  # These three controls survive evaluation in the bandwidth object. Reading
  # the original call's symbols could pick up a value changed after the fit.
  starts <- length(bw[["fval.vector"]])
  optimizer <- bw[["pomethod"]]
  floor <- bw[["scale.factor.search.lower"]]
  if (!starts || length(optimizer) != 1L || !optimizer %in% c("Nelder-Mead", "BFGS", "CG") ||
      length(floor) != 1L || !is.finite(floor))
    stop("The fitted object lacks the joint search metadata. Refit from x and y.")
  if (!bw[["pmethod"]] %in% c("Ichimura", "Klein and Spady"))
    stop("Bootstrap refits require an original joint index and bandwidth search.")
  controls <- list(optim.method = optimizer, scale.factor.search.lower = floor)
  call <- bw[["call"]]
  if (!is.call(call)) stop("Original search call unavailable. Refit from x and y.")
  args <- as.list(call)[-1L]
  stored <- c("formula","data","subset","na.action","xdat","ydat","method","regtype",
              "bwtype","ckertype","ckerorder","ckerbound","ckerlb","ckerub",
              "nmulti","optim.method","optim.threshold","scale.factor.search.lower","only.optimize.beta",
              "bandwidth.compute")
  replay <- c("bws","optim.maxit","optim.maxattempts","optim.reltol","optim.abstol",
              "random.seed","scale.factor.init.lower","scale.factor.init.upper",
              "scale.factor.init")
  stored <- c(stored, "basis", "degree", "bernstein.basis", "degree.select", "nomad", "search.engine")
  unhandled <- setdiff(names(args), c(stored,replay))
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) || length(unhandled)))
    stop("Cannot reconstruct this original search call. Use a supported, named npindexbw call.")
  literal <- function(expr) {
    if (is.atomic(expr)) return(TRUE)
    is.call(expr) && as.character(expr[[1L]])[1L] %in% c("c", "-", "+") &&
      all(vapply(as.list(expr)[-1L], literal, logical(1)))
  }
  for (key in intersect(replay,names(args))) {
    expr <- args[[key]]
    if (!literal(expr)) stop("Original ",key," value is unavailable. Refit with literal controls or do.call using evaluated controls.")
    controls[key] <- list(eval(expr, baseenv()))
  }
  spec <- .npindex_resolve_spec(bw)
  c(list(method = bw[["method"]], nmulti = starts, bwtype = "fixed", ckertype = "gaussian"),
    spec[c("regtype", "basis", "degree", "bernstein.basis")], controls)
}

.indextest_setup <- function(object, bw.method, allow.collective = FALSE) {
  bw <- if (inherits(object, "singleindex")) object[["bws"]] else object
  if (!inherits(bw, "sibandwidth"))
    stop("object must be an npindex() fit or npindexbw() bandwidth object.", call. = FALSE)
  if (!is.null(bw[["degree.search"]]))
    stop("Supply an index fit with a prespecified degree. Automatic degree selection is unsupported.", call. = FALSE)
  if (!isTRUE(bw[["regtype"]] %in% c("lc", "ll", "lp")) || !identical(bw[["type"]], "fixed") ||
      !identical(bw[["ckertype"]], "gaussian") || !identical(bw[["ckerbound"]], "none") ||
      !isTRUE(bw[["ckerorder"]] == 2))
    stop("The test requires a fixed, unbounded, second-order Gaussian index fit with fixed degree.", call. = FALSE)
  if (length(bw[["fval"]]) != 1L || !is.finite(bw[["fval"]]))
    stop("The test requires a joint index and bandwidth search.", call. = FALSE)
  if (!is.null(bw[["index.design"]]))
    stop("The test requires continuous numeric covariates.", call. = FALSE)
  recipe <- .indextest_recipe(bw)
  training <- bw[[".np.native.training"]]
  if (is.null(training)) {
    frame <- bw[[".np.formula.training"]][["frame"]]
    if (is.null(frame))
      stop("Original training data unavailable. Refit the index model before testing.", call. = FALSE)
    training <- list(xdat = .np_index_formula_xdat(frame), ydat = stats::model.response(frame))
  }
  x <- as.data.frame(training$xdat)
  y <- training$ydat
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != nrow(x) ||
      ncol(x) < 2L || !all(vapply(x, function(v) is.numeric(v) && is.null(dim(v)), logical(1))))
    stop("At least two continuous numeric covariates and an aligned numeric response are required.", call. = FALSE)
  keep <- complete.cases(x, y)
  x <- x[keep, , drop = FALSE]
  y <- as.double(y[keep])
  n <- length(y)
  if (n <= ncol(x)+2L || n != bw[["nobs"]] || any(!is.finite(as.matrix(x))) ||
      any(!is.finite(y)) || length(unique(y)) < 2L)
    stop("The joint search must have a matching, finite, nonconstant complete training sample.", call. = FALSE)
  if (recipe$method == "kleinspady" && !all(y %in% c(0, 1)))
    stop("Klein-Spady requires a numeric 0/1 response.", call. = FALSE)
  # A held-bandwidth npindex fit can replace its training data. Check the
  # original search criterion once before using that direction for inference.
  collective.fval <- NULL
  if (inherits(object, "singleindex")) {
    checked <- .np_plot_with_local_compiled_eval(.npindexbw_certify_selected_candidate(c(bw[["beta"]][-1L], bw[["bw"]]),
      as.matrix(x), y, bw, .npindex_resolve_spec(bw)))
    if (!isTRUE(all.equal(as.double(checked$objective), as.double(bw[["fval"]]),
                          tolerance = 1e-8))) {
      if (!allow.collective || recipe$regtype == "lc")
        stop("The stored index search does not match the fit's training sample. Refit npindexbw on these data.", call. = FALSE)
      collective.fval <- as.double(bw[["fval"]])
    }
  }
  centered <- sweep(as.matrix(x), 2L, colMeans(x))
  scales <- sqrt(colMeans(centered^2))
  if (any(!is.finite(scales)) || any(scales <= 0))
    stop("Rescale the covariates to have finite positive variance.", call. = FALSE)
  s <- sweep(centered, 2L, scales, "/")
  if (qr(s)$rank != ncol(s))
    stop("The centered covariates must have full column rank.", call. = FALSE)
  h <- switch(bw.method, published = n^(-2/9), maximum = c(.5,1,2)*n^(-2/9),
              separate = n^(-17/36))
  # Recreate the specified starts, including automatic zero placeholders.
  # Reusing the observed winning coefficients would change the bootstrap.
  initial <- recipe[["bws"]]
  if (is.null(initial)) initial <- numeric(ncol(x) + 1L)
  template <- sibandwidth(beta = initial[seq_len(ncol(x))], h = tail(initial, 1L),
    method = recipe$method, nobs = n, xdati = bw$xdati, ydati = bw$ydati,
    xnames = names(x), ynames = bw$ynames, bandwidth = tail(initial, 1L),
    bandwidth.compute = TRUE, regtype = recipe$regtype, basis = recipe$basis,
    degree = recipe$degree, bernstein.basis = recipe$bernstein.basis)
  template <- npSetScaleFactorSearchLower(template, recipe$scale.factor.search.lower)
  cv <- NULL
  if (recipe$regtype == "lc") {
    descriptor <- .npindexbw_prepare_lp_regression_leaf_descriptor(
      x[[1L]], y, 1, template, .npindex_resolve_spec(template))
    cv <- .npregbw_call_fixed_degree_core(xdat = x[,1L,drop=FALSE], ydat = y,
      bws = descriptor$bws, invalid.penalty = "dbmax", eval.only = TRUE,
      objective = if (recipe$method == "ichimura") "ls" else "ks", .prepare.index = TRUE)
  }
  list(x=x, y=y, s=s, scales=scales, template=template, cv=cv, recipe=recipe, h=h,
       grid=.indextest_grid_eligible(n, recipe), collective.fval=collective.fval,
       g.test=if (bw.method=="separate") n^(-2/9), beta=bw[["beta"]], bw=bw[["bw"]])
}

# A public MPI polynomial search may have evaluated its winning point
# collectively. For a fitted object, certify that same point on its retained
# training sample with the existing collective evaluator when necessary.
.indextest_collective_objective <- function(param, x, y, template) {
  rank <- mpi.comm.rank(1L)
  ctx <- list(comm = 1L, rank = rank, size = mpi.comm.size(1L), root = rank == 0L)
  result <- .npindexbw_service_transaction(ctx, function(guard)
    .npindexbw_eval_objective_raw(param, x, y, template, .npindex_resolve_spec(template),
                                  localize = FALSE, .entry.guard = guard))
  if (!is.null(result$service.error)) stop(result$service.error)
  as.double(result$objective)
}

.indextest_check_collective_fit <- function(data) {
  args <- list(c(data$beta[-1L], data$bw), as.matrix(data$x), data$y, data$template)
  actual <- if (.npRmpi_cms_collective_context()) {
    do.call(.indextest_collective_objective, args)
  } else {
    command <- as.call(c(list(.indextest_collective_objective), args))
    .npRmpi_bcast_cmd_expr(command, comm = 1L, caller.execute = TRUE)
  }
  if (!isTRUE(all.equal(actual, data$collective.fval, tolerance = 1e-8)))
    stop("The stored index search does not match the fit's training sample. Refit npindexbw on these data.", call. = FALSE)
}

.indextest_index <- function(data, beta, bw) {
  direction <- beta*data$scales
  scale <- sqrt(sum(direction^2))
  g <- as.double(bw)/scale
  z <- drop(data$s %*% (direction/scale))
  if (length(g)!=1L || !is.finite(g) || g<=0 || any(!is.finite(z)))
    stop("The fitted index or link bandwidth is invalid.", call. = FALSE)
  list(z=z, g=g)
}

# Fixed-degree index fits use a separate LC pilot on the standardized index.
# The single-regressor CV search has the same defaults as npregbw(z, y).
.indextest_projected_g <- function(z, y) {
  fit <- .npregbw_run_fixed_degree(data.frame(z = z), y, 0,
    list(regtype = "lc", bwmethod = "cv.ls"), list(bandwidth.compute = TRUE), "y")
  g <- as.double(fit[["bw"]])
  if (length(g) != 1L || !is.finite(g) || g <= 0)
    stop("The projected Gaussian CV bandwidth must be finite and positive.", call. = FALSE)
  g
}

.indextest_score <- function(y, index, data) {
  g <- if (is.null(data$g.test)) index$g else data$g.test
  if (is.null(.np_progress_runtime$fit_forward))
    return(.Call(C_np_indextest_score, y, index$z, data$s, g, data$h))
  .np_with_compiled_fit_progress("Computing the single-index statistic", length(y),
    expr = .Call(C_np_indextest_score, y, index$z, data$s, g, data$h))
}

.indextest_pilot <- function(data, index) {
  y <- data$y
  n <- length(y)
  pilot <- numeric(n)
  binary <- data$recipe$method == "kleinspady"
  # Retain the original rowwise normalization and matrix product. Only a
  # fixed number of target rows is live at any point.
  for (first in seq.int(1L, n, by = 64L)) {
    .np_fit_progress_step()
    rows <- seq.int(first, min(n, first + 63))
    nr <- length(rows)
    delta <- matrix(index$z[rows] - rep(index$z, each = nr), nrow = nr)
    logw <- -0.5*(delta/index$g)^2
    if (binary) {
      weights <- exp(logw)
      success <- rowSums(weights[,y == 1,drop = FALSE])
      failure <- rowSums(weights[,y == 0,drop = FALSE])
      pilot[rows] <- success/(success + failure)
    } else {
      logw[cbind(seq_along(rows), rows)] <- -Inf
      weights <- exp(logw - matrixStats::rowMaxs(logw, useNames = FALSE))
      pilot[rows] <- drop(weights %*% y)/rowSums(weights)
    }
  }
  pilot
}

.indextest_response <- function(data) {
  n <- length(data$y)
  if (data$recipe$method == "kleinspady")
    return(as.double(stats::rbinom(n, 1L, data$pilot)))
  eta <- ifelse(stats::runif(n) < (5+sqrt(5))/10, (1-sqrt(5))/2, (1+sqrt(5))/2)
  data$pilot + eta*(data$y-data$pilot)
}

# Evaluate leave-one-out Gaussian sums at the trial index and bandwidth by
# interpolating to a zero-padded grid, convolving, and interpolating back.
.indextest_grid_leaf <- function(native, method, counts) {
  force(native)
  offsets <- -3:4
  barycentric <- (-1)^(0:7) * choose(7L, 0:7)
  binary <- identical(method, "kleinspady")
  min.mass <- if (binary) 1e-240 else 1e-14
  heartbeat <- .np_progress_runtime$fit_forward

  function(index, ydat, h, bws, spec, leaf.descriptor) {
    if (!is.null(heartbeat)) heartbeat()
    direct <- function() native(index, ydat, h, bws, spec, leaf.descriptor)
    # Counts and response mass share the real and imaginary FFT channels.
    work.y <- ydat
    if (!binary) {
      limits <- range(ydat)
      magnitude <- max(abs(limits))
      if (magnitude < 1/1024 || magnitude > 1024 || diff(limits) < 1e-6*magnitude)
        return(direct())
      # A common offset cancels in squared residuals. Remove it from the
      # FFT channel while retaining the original responses for native trials.
      if (limits[1L] > 0) work.y <- ydat - limits[1L]
      else if (limits[2L] < 0) work.y <- ydat - limits[2L]
    }
    z <- as.double(index)
    n <- length(z)
    limits <- range(z)
    cells <- 24 * diff(limits)/h
    if (!is.finite(cells) || cells < 24 || cells > max(4096, 4*n) ||
        cells > .Machine$integer.max/2 - 16 || !is.finite(24/h))
      return(direct())

    coord <- (z-limits[1L]) * (24/h)
    base <- floor(coord)
    fraction <- coord-base
    # A positive subnormal distance to a grid point can overflow the
    # reciprocal barycentric weights before they are normalized.
    if (any(fraction > 0 & fraction < 64*.Machine$double.xmin)) return(direct())
    base <- as.integer(base) + 4L
    weights <- vapply(offsets, function(offset) fraction - offset, numeric(n))
    dim(weights) <- c(n, length(offsets))
    nodal <- which(fraction == 0)
    weights[nodal, ] <- 1
    weights <- (1/weights) * rep(barycentric, each = n)
    weights[nodal, ] <- 0
    weights[nodal, 4L] <- 1
    weights <- weights/rowSums(weights)

    groups <- rowsum(cbind(weights, weights*work.y), base, reorder = FALSE)
    centers <- as.integer(rownames(groups))
    length.fft <- stats::nextn(2L*(max(centers)+4L))
    mesh <- complex(length.out = length.fft)
    for (j in seq_along(offsets)) {
      pos <- centers + offsets[j]
      mesh[pos] <- mesh[pos] + complex(real = groups[, j], imaginary = groups[, 8L+j])
    }
    delta <- seq_len(length.fft)-1
    kernel <- exp(-.5*(pmin(delta, length.fft-delta)/24)^2)
    field <- stats::fft(stats::fft(mesh)*stats::fft(kernel), inverse = TRUE)/length.fft
    total <- complex(length.out = n)
    for (j in seq_along(offsets))
      total <- total + weights[, j]*field[base+offsets[j]]
    # Remove self. In sparse tails, directly accumulate the remaining donors.
    den <- Re(total)-1
    num <- Im(total)-work.y
    rare <- which(den < 1e-3)
    if (length(rare) > max(16L, n/20)) return(direct())
    for (i in rare) {
      k <- exp(-.5*((z-z[i])/h)^2)
      k[i] <- 0
      mass <- sum(k)
      if (mass < min.mass) return(direct())
      den[i] <- mass
      num[i] <- sum(k*work.y)
    }
    fitted <- num/den
    if (binary) {
      # Relative precision matters when the observed outcome is very unlikely.
      tails <- which((ydat == 1 & fitted < 1e-5) | (ydat == 0 & fitted > 1-1e-5))
      for (i in tails) {
        k <- exp(-.5*((z-z[i])/h)^2)
        k[i] <- 0
        fitted[i] <- sum(k*ydat)/sum(k)
      }
      eps <- sqrt(.Machine$double.eps)
      fitted <- pmax(eps, pmin(1-eps, fitted))
      loss <- -mean(ifelse(ydat == 1, log(fitted), log1p(-fitted)))
    } else {
      loss <- mean((work.y-fitted)^2)
    }
    counts$grid <- counts$grid + 1
    list(objective = loss, num.feval.fast = 0)
  }
}

.indextest_grid_eligible <- function(n, recipe) {
  identical(recipe[["regtype"]], "lc") && n >= 160L && identical(recipe[["optim.method"]], "Nelder-Mead") &&
    is.null(recipe[["optim.reltol"]]) && is.null(recipe[["optim.abstol"]]) &&
    npTreeMode() != "on"
}

.indextest_replay <- function(fit) {
  losses <- sort(fit[["fval.vector"]])
  best <- losses[1L]
  tolerance <- 2e-10*max(1, abs(best))
  abs(fit[["fval"]]-best) > tolerance ||
    (length(losses) > 1L && losses[2L]-best <= tolerance)
}

.indextest_cv_leaf <- function(cv) {
  force(cv)
  heartbeat <- .np_progress_runtime$fit_forward
  function(index, ydat, h, bws, spec, leaf.descriptor) {
    if (!is.null(heartbeat)) heartbeat()
    out <- .Call(C_np_regression_bw_eval, numeric(), numeric(), as.double(index),
      ydat, as.double(EssDee(index)), cv$opti, cv$optd, as.double(h), 1L, 0L, 10,
      cv$degree, cv$bernstein, cv$basis, cv$lo, cv$hi, cv$support)
    list(objective = out$fval[1L], num.feval.fast = out$fast.history[1L])
  }
}

.indextest_refit_args <- function(data) {
  controls <- data$recipe[setdiff(names(data$recipe),
    c("method", "bwtype", "regtype", "basis", "degree", "bernstein.basis", "ckertype", "bws"))]
  # The gridded LC loss is specific to the LC model. Other index fits use
  # their ordinary, degree-aware objective with the supplied template.
  leaf <- if (data$recipe$regtype == "lc") .indextest_cv_leaf(data$cv) else
    switch(data$recipe$method, ichimura = .npindexbw_eval_ichimura_lp_via_npreg,
           kleinspady = .npindexbw_eval_kleinspady_lp_via_npreg)
  c(list(xdat = quote(data$x), ydat = quote(y), bws = quote(data$template),
         .indextest.leaf = leaf), controls)
}

.indextest_cv_plan <- function(data, args) {
  counts <- new.env(parent = emptyenv())
  reference <- args[[".indextest.leaf"]]
  native <- function(...) {
    counts$native <- counts$native + 1
    reference(...)
  }
  args$.indextest.leaf <- if (data$grid)
    .indextest_grid_leaf(native, data$recipe$method, counts) else native
  list(args = args, native = native, counts = counts)
}

.indextest_refit <- function(y, data, draw, args = .indextest_refit_args(data),
                             plan = NULL) {
  # Materialize the response before the optimizer enters its private RNG scope.
  force(y)
  tryCatch({
    replayed <- FALSE
    if (!is.null(plan)) {
      args <- plan$args
      plan$counts$native <- plan$counts$grid <- 0
    }
    fit <- do.call(npindexbw.sibandwidth, args)
    if (!is.null(plan) && data$grid && .indextest_replay(fit)) {
      # Each search uses the stored seed/starts and restores the caller's RNG.
      args$.indextest.leaf <- plan$native
      fit <- do.call(npindexbw.sibandwidth, args)
      replayed <- TRUE
    }
    ix <- .indextest_index(data, fit[["beta"]], fit[["bw"]])
    if (data$recipe$regtype != "lc" && is.null(data$g.test))
      ix$g <- .indextest_projected_g(ix$z, y)
    score <- max(.indextest_score(y, ix, data))
    if (is.null(plan)) return(score)
    c(statistic = score, grid = plan$counts$grid, native = plan$counts$native,
      replays = as.double(replayed))
  }, error = function(e) stop("Single-index bootstrap draw ", draw, ": ",
                              conditionMessage(e), call. = FALSE))
}

npindextest <- function(object, bw.method = c("published", "maximum", "separate"),
                        B = 399L, random.seed = 42L) {
  .np_shape_guard(object)
  started <- proc.time()[["elapsed"]]
  call <- match.call()
  absent <- missing(object)
  .pltest_local({
    if (absent) stop("Supply an npindex() fit or npindexbw() bandwidth object.", call. = FALSE)
    bw.method <- match.arg(bw.method, c("published", "maximum", "separate"))
    if (!is.null(dim(B)) || is.object(B) || (is.numeric(B) && any(B > .Machine$integer.max, na.rm=TRUE)))
      stop("B must be one representable positive integer.", call. = FALSE)
    B <- npValidatePositiveInteger(B, "B")
    if (B < 9L) stop("B must be at least 9.", call. = FALSE)
    if (!is.null(random.seed)) {
      if (!is.null(dim(random.seed)) || is.object(random.seed) ||
          (is.numeric(random.seed) && any(random.seed > .Machine$integer.max, na.rm=TRUE)))
        stop("random.seed must be NULL or one representable nonnegative integer.", call. = FALSE)
      random.seed <- npValidateNonNegativeInteger(random.seed, "random.seed")
    }
    data <- .np_progress_activity_run("Preparing the single-index test",
      .indextest_setup(object, bw.method, allow.collective = TRUE))
    .pltest_preflight(B, "npindextest")
  }, where="npindextest")
  .pltest_same(list(bw.method,B,random.seed,data$x,data$y,data$recipe,data$beta,data$bw,
                    data$grid,data$collective.fval))
  .pltest_local({
    if (!is.null(data$collective.fval)) {
      .indextest_check_collective_fit(data)
      data$collective.fval <- NULL
    }
    index <- .indextest_index(data, data$beta, data$bw)
    model.g <- index$g
    if (data$recipe$regtype != "lc")
      index$g <- .np_progress_activity_run("Selecting the projected Gaussian bandwidth",
        .pltest_with_local_fit(.indextest_projected_g(index$z, data$y)))
    scores <- .np_progress_activity_run("Computing the single-index statistic",
      .indextest_score(data$y, index, data))
    observed <- max(scores)
    data$pilot <- .np_progress_activity_run("Computing the bootstrap pilot",
      .indextest_pilot(data, index))
    if (any(!is.finite(data$pilot))) stop("The bootstrap pilot is not finite.", call. = FALSE)
  }, where="npindextest")
  if (is.null(random.seed)) {
    .pltest_current_stream()
    on.exit(.pltest_current_stream(), add=TRUE)
  } else {
    state <- .pltest_rng_capture()
    on.exit(.np_rng_scope_restore(state), add=TRUE)
    .np_rng_scope_seed(state, random.seed)
  }
  boot <- .indextest_bootstrap(data, B)
  values <- boot$statistics
  if (length(values)!=B || any(!is.finite(values)))
    stop("Expected B finite single-index bootstrap statistics.", call. = FALSE)
  exceed <- .np_bootstrap_upper_tail_count(values, observed)
  result <- structure(list(call=call, model.call=object[["call"]], method=data$recipe$method,
    bw.method=bw.method, statistic=observed, components=scores, P=exceed / B,
    exceedances=exceed, critical.values=stats::quantile(values,c(.9,.95,.99),type=1),
    bootstrap=values, rank.counts=boot$rank.counts, cv.counts=boot$cv.counts, boot.num=B, random.seed=random.seed,
    n=length(data$y), beta=data$beta, refit.controls=data$recipe,
    g.cv=model.g, g.pilot=index$g, g.test=if (is.null(data$g.test)) index$g else data$g.test, h=data$h,
    total.time = proc.time()[["elapsed"]] - started),
    class="indextest")
  .np_profile_describe(result, "Test predictor", data$x)
}

print.indextest <- function(x, ...) {
  cat("Maistre-Patilea single-index specification test\n")
  .np_spec_test_print_result(x)
  invisible(x)
}

summary.indextest <- function(object, ...) {
  print(object)
  cat("Index estimator:", object$method, "   Bandwidth method:", object$bw.method,
      "\nCV link bandwidth:", format(object$g.cv), "   Residual bandwidth:", format(object$g.test),
      "\nPairwise bandwidths:", format(object$h),
      "\nBootstrap draws:", object$boot.num, "   Search starts per refit:",
      object$refit.controls$nmulti, "\n")
  if (object$refit.controls$regtype %in% c("ll","lp"))
    cat("Index smoother:", object$refit.controls$regtype, "   Fixed degree:", object$refit.controls$degree,
        "   Projected pilot bandwidth:", format(object$g.pilot), "\n")
  counts <- object[["cv.counts"]]
  if (!is.null(counts))
    cat("Bootstrap CV evaluations, grid:", counts[["grid"]], "   Native:", counts[["native"]],
        "   Full native replays:", counts[["replays"]], "\n")
  .np_test_print_time(object)
  invisible(object)
}

.indextest_local_refits <- function(data, ids, responses = NULL) {
  .npRmpi_with_local_bootstrap(.np_plot_with_local_compiled_eval({
    plan <- .indextest_cv_plan(data, .indextest_refit_args(data))
    t(vapply(seq_along(ids), function(j) {
      y <- if (is.null(responses)) .indextest_response(data) else responses[,j]
      .indextest_refit(y, data, ids[j], plan = plan)
    }, numeric(4L)))
  }))
}

.indextest_bootstrap <- function(data, B) {
  if (.npRmpi_cms_collective_context()) {
    rank <- mpi.comm.rank(1L)
    size <- mpi.comm.size(1L)
    values <- numeric(B)
    counts <- integer(size)
    cv.counts <- c(grid=0, native=0, replays=0)
    progress <- .pltest_local(if (rank==0L) .np_progress_activity_begin(B, "Bootstrapping the single-index test", detail = NULL))
    complete <- FALSE
    on.exit(if (rank == 0L) .np_progress_activity_end(progress, complete), add=TRUE)
    for (first in seq.int(1, B, by=32)) {
      ids <- seq.int(first, min(as.double(B),first+31))
      responses <- .pltest_local(if (rank==0L)
        matrix(unlist(lapply(ids, function(i) .indextest_response(data)),use.names=FALSE),
               nrow=length(data$y)))
      responses <- .pltest_root_value(responses)
      local <- numeric(length(ids))
      pieces <- .npRmpi_bootstrap_collective_apply(length(ids),length(ids),function(j,pos) {
        result <- .indextest_local_refits(data, ids[j], responses[, j, drop = FALSE])
        list(ids=j,values=result)
      })
      for (piece in pieces) {
        local[piece$ids] <- piece$values[, 1L]
        cv.counts <- cv.counts + colSums(piece$values[, -1L, drop=FALSE])
        counts[rank+1L] <- counts[rank+1L]+length(piece$ids)
      }
      values[ids] <- mpi.allreduce(local,type=2L,op="sum",comm=1L)
      .pltest_local(if (rank==0L) .np_progress_activity_step(progress, done = tail(ids,1L)))
    }

    complete <- TRUE
    counts <- mpi.allreduce(counts,type=1L,op="sum",comm=1L)
    names(counts) <- seq_len(size)-1L
    cv.counts[] <- mpi.allreduce(cv.counts,type=2L,op="sum",comm=1L)
    return(list(statistics=values,rank.counts=counts[counts>0L],cv.counts=cv.counts))
  }
  size <- min(8L,max(1L,ceiling(B/(.npRmpi_bootstrap_worker_count()+1L))))
  tasks <- .npRmpi_bootstrap_chunk_tasks(B,size,with.seeds=FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks,function(task) {
    for (i in seq_len(task$bsz)) .indextest_response(data)
  })
  worker <- function(task, data) {
    .npRmpi_bootstrap_use_task_rng(task)
    v <- .indextest_local_refits(data, seq.int(task$start, length.out = task$bsz))
    cbind(v,rank=mpi.comm.rank(1L))
  }
  out <- .np_spec_test_fanout(B,tasks,worker,ncol.out=5L,what="single-index test",
    progress.label="Bootstrapping the single-index test",profile.where="mpi.applyLB:npindextest",
    required.bindings=list(.indextest_local_refits=.indextest_local_refits),data=data)
  counts <- table(out[,5L])
  cv.counts <- setNames(colSums(out[,2:4,drop=FALSE]), c("grid","native","replays"))
  list(statistics=as.numeric(out[,1L]),cv.counts=cv.counts,rank.counts=setNames(as.integer(counts),names(counts)))
}
