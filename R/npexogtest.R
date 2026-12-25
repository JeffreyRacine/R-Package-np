# Conditional moment tests. There is no estimated structural regression.
npexogtest <- function(y, z, w, ..., data = NULL, subset, na.action = stats::na.fail,
                       method = "hsiao-li-racine", statistic = "cvm",
                       B = 399L, random.seed = 42L, x = NULL, control = list(),
                       calibration = NULL) {
  .np_reject_unused_dots(substitute(list(...))[-1L], "npexogtest")
  method <- .np_exog_choice(method, c("song-yuan", "blundell-horowitz",
                                     "lapenta-lavergne", "hsiao-li-racine"), "method")
  sy <- method == "song-yuan"
  ll <- method == "lapenta-lavergne"
  paired <- method == "hsiao-li-racine"
  if (sy) {
    statistic <- .np_exog_choice(statistic, c("cvm", "ks"), "statistic")
  } else if (ll) {
    if (missing(statistic)) stop("choose statistic: bc, lr or icm")
    statistic <- .np_exog_choice(statistic, c("bc", "lr", "icm"), "statistic")
  } else if (!missing(statistic)) {
    stop("statistic applies only to Song-Yuan and Lapenta-Lavergne", call. = FALSE)
  }
  B <- .np_iv_validate_integer(B, "B", if (paired) 2L else 1L, .Machine$integer.max - 1L)
  random.seed <- .np_iv_validate_integer(random.seed, "random.seed", 0L)
  if (!missing(calibration)) {
    calibration <- .np_exog_choice(calibration, c("original", "refined"), "calibration")
    if (paired && calibration != "refined")
      stop("the HLR exogeneity adaptation requires refined calibration")
  }
  cl <- match.call()
  omitted <- NULL
  if (inherits(y, "formula")) {
    if (!missing(z) || !missing(w) || !missing(x))
      stop("supply all predictor roles only in the formula", call. = FALSE)
    parsed <- .np_iv_parse_formula(y, "npexogtest")
    roles <- parsed$roles
    # Transformations may reuse an input within one role. They must not
    # disguise a response or predictor shared between different roles.
    inputs <- lapply(roles, function(r) all.vars(r$expr))
    labels <- c(parsed$response, unlist(inputs, use.names = FALSE))
    if (anyDuplicated(labels) || any(!lengths(inputs)))
      stop("use distinct named columns in each formula role", call. = FALSE)
    if (!is.null(data) && anyDuplicated(names(data)))
      stop("formula data must have unique column names", call. = FALSE)
    mc <- cl
    if (missing(na.action)) mc$na.action <- quote(stats::na.fail)
    else mc <- .np_formula_frame_promises(mc, environment(), map = c(na.action = "na.action"))
    frame <- .np_iv_training_frame(parsed, mc, data, "npexogtest", parent.frame())
    if (anyDuplicated(names(frame)) ||
        ncol(frame) != 1L + sum(vapply(roles, function(r) length(r$labels), 0L)))
      stop("ambiguous formula term names across roles", call. = FALSE)
    if (!is.null(dim(frame[[1L]])))
      stop("y must be a numeric vector", call. = FALSE)
    y <- stats::model.response(frame)
    if (identical(class(y), "AsIs")) class(y) <- NULL
    z <- .np_iv_role_frame(frame, roles$z, "npexogtest")
    w <- .np_iv_role_frame(frame, roles$w, "npexogtest")
    if (ncol(z) == 1L) z <- z[[1L]]
    if (ncol(w) == 1L) w <- w[[1L]]
    if (length(roles) == 3L) x <- .np_iv_role_frame(frame, roles$x, "npexogtest")
    omitted <- attr(frame, "na.action", exact = TRUE)
    ids <- row.names(frame)
  } else {
    if (!missing(data) || !missing(subset) || !missing(na.action))
      stop("data, subset and na.action require a formula", call. = FALSE)
    if (missing(z) || missing(w))
      stop("supply aligned vectors y, z and w", call. = FALSE)
    ids <- seq_along(y)
  }
  n <- length(y)
  if (!is.numeric(y) || is.object(y) || !is.null(dim(y)) ||
      !n || n > .Machine$integer.max || any(!is.finite(y)))
    stop("y must be a nonempty finite numeric vector", call. = FALSE)
  # Resolve the method's rule only after the formula has supplied X.
  if (missing(calibration))
    calibration <- if (ll && is.null(x)) "original" else "refined"
  .np_exog_general(y, z, w, x, method, statistic, B, random.seed, control, cl,
                   ids, omitted, calibration)
}

# A binary equality marker has only one independent contrast after
# exact conditioning. This identity has no restriction on the size of Z.
.np_exog_binary <- function(z, w, x) {
  nominal <- function(a) length(a) == 1L && is.factor(a[[1L]]) && !is.ordered(a[[1L]])
  !length(x) && nominal(z) && nominal(w) && nlevels(w[[1L]]) == 2L
}

.np_exog_contrast <- function(y, z, w, sy, statistic, B, seed, size, session, refined) {
  n <- length(y)
  z <- z[[1L]]
  w <- w[[1L]]
  freq <- table(z, w)
  m <- as.numeric(rowSums(freq))
  if (any(m < 2))
    stop("each conditioning cell needs at least two observations", call. = FALSE)
  # The original fit deletes one observation. The refined residual
  # projection is idempotent with diagonal (m-1)/m within each cell.
  idx <- as.integer(z)
  a <- m / (m - 1)
  e <- numeric(n)
  for (ix in split(seq_len(n), z)) {
    v <- as.double(y[ix]) - y[ix[1L]]
    e[ix] <- v - mean(v)
  }
  if (!refined) e <- e * a[idx]
  j <- as.numeric(as.integer(w) == 1L)
  prob <- as.numeric(freq[, 1L]) / m
  # Refined multipliers use a nonnegative innovation standard deviation.
  # Keeping the sign of e here would change the seeded multiplier stream.
  adjust <- if (refined) sqrt(a) else if (sy) a else rep(1, length(m))
  scale <- adjust[idx]
  if (refined) scale <- scale * sign(e)
  computed <- .np_exog_rows(e, j, prob[idx], scale, size, session)
  score <- computed$score
  total <- computed$total
  signal <- total / sqrt(n)
  if (!is.finite(signal) || any(!is.finite(score)) || !is.finite(signal^2) ||
      (total != 0 && signal^2 == 0))
    stop("unresolved residual moment", call. = FALSE)
  v <- sum(score^2)
  scale2 <- diff(range(as.double(y)))^2
  if (!is.finite(scale2) || !is.finite(v) || n * v <= 1e-24 * scale2 ||
      (refined && v / n <= 1e-24 * scale2))
    stop("unresolved conditional score variance", call. = FALSE)
  support <- .np_exog_support(freq, score, v, adjust)
  # W supplies markers, not conditioning cells. A singleton can
  # dominate the reference law even when the score is well defined.
  if (any(colSums(freq) < 2))
    warning("An instrument level has only one observation. Inspect overlap before inference.",
            call. = FALSE)
  if (support$max.score.share > .5)
    warning("A single row contributes over half the reference variance", call. = FALSE)
  if (sy) {
    res <- .np_exog_draws(score, signal, B, seed, size, session)
    value <- if (statistic == "cvm") c(CvM = signal^2) else c(KS = abs(signal))
    p <- (1 + res$exceed) / (1 + B)
    label <- "Song-Yuan"
    calibration <- list(B = B, seed = seed, exceed = res$exceed,
                        variance = v / n, multipliers.by.rank = res$allocation)
    calibration$observed <- c(ks = abs(signal), cvm = signal^2)
    calibration$both.exceed <- c(ks = res$exceed, cvm = res$exceed)
  } else {
    # The deleted diagonal cancels because residuals sum to zero
    # within each Z cell. Only the joint mass contrast remains.
    contrast <- sum(((freq[, 1L] - freq[, 2L]) / n)^2)
    lambda <- contrast * v / n
    value <- c(projection = contrast * signal^2)
    # A zero observed contrast has tail one under a positive reference
    # eigenvalue. A nonzero moment that underflows is unresolved.
    if (!is.finite(lambda) || lambda <= 1e-24 * scale2 ||
        !is.finite(value) || (value == 0 && signal != 0))
      stop("unresolved density projection or eigenvalue", call. = FALSE)
    q <- unname(value) / lambda
    p <- stats::pchisq(q, df = 1, lower.tail = FALSE)
    check <- 2 * stats::pnorm(-sqrt(q))
    if (!is.finite(q) || (q == 0 && value != 0) || !is.finite(p) ||
        abs(p - check) >= 1e-6 || (p <= .05) != (check <= .05))
      stop("unresolved density tail at the 5% reference", call. = FALSE)
    if (abs(p - .05) <= 1e-6)
      warning("The analytic density p-value is within 1e-6 of 0.05.", call. = FALSE)
    label <- "Blundell-Horowitz"
    calibration <- list(eigenvalue = lambda, tail.check = check,
                        spectrum = list(values = lambda, trace = lambda, rank = 1L),
                        tail = list(p = p, B = 0L, law = "scaled chi-squared"))
  }
  label <- paste(label, if (refined) "refined" else "original", "binary contrast (experimental)")
  list(statistic = value, p.value = p, method = label, counts = freq,
       sample.rank = qr(unclass(freq) / n)$rank, support = support,
       rows.by.rank = computed$work, calibration = calibration)
}

.np_exog_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x))
    stop(sprintf("%s needs one method name", name), call. = FALSE)
  value <- .np_match_arg_named(x, choices, name, suggest = TRUE)
  if (value != x)
    stop(sprintf("spell %s in full as '%s'", name, value), call. = FALSE)
  value
}

# The two conditional probabilities suffice for the exact rank of
# the count table. Reduce each proportion without cross-products.
.np_exog_support <- function(freq, score, v, adjust) {
  m <- rowSums(freq)
  first <- freq[, 1L]
  gcd <- function(a, b) {
    while (b > 0) {
      tmp <- a %% b
      a <- b
      b <- tmp
    }
    a
  }
  g <- mapply(gcd, first, m)
  equal <- all(first / g == first[1L] / g[1L]) &&
           all(m / g == m[1L] / g[1L])
  shares <- score^2 / v
  # By Cauchy-Schwarz, the row with first-group residual sum u
  # contributes at least c^2 u^2 [(1-p)^2/a + p^2/b] to sum(score^2).
  both <- first > 0 & first < m
  a <- first[both]
  b <- m[both] - a
  bound <- sum((a + b)^2 / (adjust[both]^2 * (b^2 / a + a^2 / b)))
  list(count.rank = if (equal) 1L else 2L,
       minority.counts = pmin(first, m - first),
       overlapping.rows = sum(m[both]),
       gaussian.tail.floor = 2 * stats::pnorm(-sqrt(bound)),
       score.effective.n = 1 / sum(shares^2),
       max.score.share = max(shares))
}

# Maximum aggregate numeric payload per field in an exchange.
.np_exog_chunk <- function() 524288L

.np_exog_rows <- function(e, j, prob, scale, size, session) {
  n <- length(e)
  cuts <- floor((0:size) * as.double(n) / size)
  work <- as.integer(diff(cuts))
  width <- floor(.np_exog_chunk() / size)
  if (width < 1) stop("unsupported exogeneity pool size")
  score <- signal <- numeric(n)
  for (offset in seq(0, max(work) - 1, by = width)) {
    parts <- lapply(seq_len(size), function(k) {
      len <- min(width, work[k] - offset)
      ids <- if (len <= 0) integer() else as.integer(cuts[k] + offset + seq_len(len))
      list(owner = k - 1L, type = "score", ids = ids, e = e[ids],
           j = j[ids], prob = prob[ids], scale = scale[ids])
    })
    parts <- session$exchange(parts)
    for (a in parts) {
      score[a$ids] <- a$score
      signal[a$ids] <- a$signal
    }
  }
  list(score = score, total = sum(signal), work = work)
}

.np_exog_compute <- function(a, rank, state) {
  if (a$owner != rank) stop("incorrect score owner")
  if (startsWith(a$type, "wild.")) return(.np_exog_wild_task(a,rank,state))
  if (startsWith(a$type, "k2.")) return(.np_exog_k2_task(a,rank,state))
  if (startsWith(a$type, "sy.")) return(.np_exog_sy_compute(a, rank, state))
  if (startsWith(a$type, "bh.")) return(.np_exog_bh_compute(a, rank, state))
  if (a$type == "score")
    return(list(rank = rank, ids = a$ids, signal = a$e * a$j,
                score = a$e * (a$j - a$prob) * a$scale))
  if (a$type == "store") {
    # Consecutive chunks of the common score or of a single draw.
    if (a$part == 1L) state$chunks <- new.env(parent = emptyenv())
    assign(as.character(as.integer(a$part)), a$values, envir = state$chunks)
    if (a$part == a$count) {
      pieces <- mget(as.character(seq_len(a$count)), state$chunks, inherits = FALSE)
      state[[a$field]] <- unlist(pieces, use.names = FALSE)
      state$chunks <- NULL
    }
    return(list(rank = rank, ids = a$ids))
  }
  if (!length(a$ids)) return(list(rank = rank, ids = a$ids, exceed = 0L))
  score <- state$score
  xi <- a$xi
  if (is.null(xi)) {
    xi <- matrix(state$xi, ncol = 1L)
    state$xi <- NULL
  }
  if (!length(score) || nrow(xi) != length(score) || ncol(xi) != length(a$ids))
    stop("incomplete exogeneity inputs")
  absolute <- vapply(seq_along(a$ids), function(i)
    abs(sum(score * xi[, i]) / sqrt(length(score))), numeric(1L))
  if (any(!is.finite(absolute))) stop("nonfinite Gaussian process")
  list(rank = rank, ids = a$ids, exceed = sum(absolute >= a$threshold))
}

.np_exog_draws <- function(score, signal, B, seed, size, session) {
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope), add = TRUE)
  .np_rng_scope_seed(scope, seed)
  progress <- .np_progress_activity_begin(B, "Exogeneity", "Multipliers")
  completed <- FALSE
  on.exit(.np_progress_activity_end(progress, completed), add = TRUE)
  n <- length(score)
  cap <- .np_exog_chunk()
  active <- diff(floor((0:size) * as.double(min(B, size)) / size)) > 0
  store <- function(x, field, owner = NULL) {
    width <- if (is.null(owner)) floor(cap / size) else cap
    count <- ceiling(n / width)
    for (part in seq_len(count)) {
      take <- seq.int((part - 1) * width + 1, min(part * width, n))
      values <- x[take]
      session$exchange(lapply(seq_len(size), function(k) {
        if (!active[k] || (!is.null(owner) && owner != k))
          return(list(type = "idle", owner = k - 1L, ids = integer()))
        list(type = "store", owner = k - 1L, ids = integer(),
             values = values, part = part, count = count, field = field)
      }))
    }
  }
  store(score, "score")
  done <- exceed <- 0
  allocation <- integer(size)
  while (done < B) {
    # Subdivide a logical tile in its original column order. A single
    # oversized column is reassembled before the original ordered sum.
    count <- min(B - done, 16 * size)
    cuts <- floor((0:size) * count / size)
    origin <- done
    width <- max(1, floor(cap / n))
    for (lo in seq(1, count, by = width)) {
      hi <- min(count, lo + width - 1)
      if (n > cap) store(stats::rnorm(n), "xi", which(cuts[-1L] >= lo)[1L])
      parts <- lapply(seq_len(size), function(k) {
        start <- max(lo, cuts[k] + 1)
        last <- min(hi, cuts[k + 1L])
        ids <- if (last < start) integer() else as.integer(origin + seq.int(start, last))
        list(owner = k - 1L, type = "draw", ids = ids, threshold = abs(signal),
             xi = if (n <= cap && length(ids))
               matrix(stats::rnorm(as.double(n) * length(ids)), nrow = n))
      })
      ans <- session$exchange(parts)
      for (k in seq_len(size)) {
        a <- ans[[k]]
        m <- length(a$ids)
        if (m && !identical(a$ids, as.integer(done + seq_len(m))))
          stop("nonconsecutive multiplier allocation")
        done <- done + m
        exceed <- exceed + a$exceed
        allocation[k] <- allocation[k] + m
      }
    }
    .np_progress_activity_step(progress, done, "Multipliers")
  }
  completed <- TRUE
  list(exceed = exceed, allocation = allocation)
}

.np_exog_pool <- function() {
  # The pool receives one controller command per invocation. Entering from a
  # broadcast would start a second, nested collective.
  if (.npRmpi_autodispatch_in_context() || .npRmpi_manual_bcast_in_context() ||
      .npRmpi_autodispatch_called_from_bcast() ||
      isTRUE(getOption("npRmpi.local.regression.mode")))
    stop("call npexogtest on the controller outside a broadcast", call. = FALSE)
  if (isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE))) {
    .npRmpi_abort_if_rmpi_attached(where = "npexogtest")
    if (mpi.comm.size(1L) < 2L)
      stop("npexogtest needs a profile worker", call. = FALSE)
  } else {
    .npRmpi_require_active_slave_pool(where = "npexogtest")
  }
  if (mpi.comm.rank(1L) != 0L)
    stop("call npexogtest on the controller", call. = FALSE)
  mpi.comm.size(1L)
}

# One command per invocation. No user globals or persistent worker caches.
.np_exog_packet <- function(prepared, state) {
  rank <- mpi.comm.rank(1L)
  failure <- function(e)
    list(rank = rank, error = substr(conditionMessage(e), 1L, 512L))
  ans <- tryCatch({
    packet <- .npRmpi_scatter_prepared(prepared, root = 0L, comm = 1L)
    .np_exog_compute(packet, rank, state)
  }, error = failure, interrupt = failure)
  .npRmpi_gather_object(ans, root = 0L, comm = 1L, simplify = FALSE)
}

.np_exog_worker <- function() {
  state <- new.env(parent = emptyenv())
  suspendInterrupts({
    while (mpi.bcast(integer(1L), type = 1L, rank = 0L, comm = 1L) == 1L)
      .np_exog_packet(NULL, state)
  })
  invisible(NULL)
}

.np_exog_session <- function(size) {
  # One half-million elements for each score field or for all draws
  # in a packet. Bound metadata and both gather and scatter counts.
  if (size > 16384L) stop("unsupported exogeneity pool size")
  active <- FALSE
  state <- new.env(parent = emptyenv())
  end <- function() {
    if (active) suspendInterrupts({
      mpi.bcast(0L, type = 1L, rank = 0L, comm = 1L)
      active <<- FALSE
    })
    invisible(NULL)
  }
  exchange <- function(parts) {
    if (length(parts) != size) stop("incomplete exogeneity assignment")
    prepared <- .npRmpi_scatter_prepare(parts, comm = 1L)
    bytes <- sum(as.double(prepared$lengths))
    if (!is.finite(bytes) || bytes > 64 * 1024^2 || bytes != length(prepared$bytes))
      stop("invalid exogeneity packet size: ",
             "maximum aggregate payload is 64 MiB")
    # Finish preparation before waking the workers. Drain a whole
    # collective before delivering a controller interrupt.
    ans <- suspendInterrupts({
      if (!active) {
        mpi.bcast.cmd(get(".np_exog_worker", envir = asNamespace("npRmpi"),
                          inherits = FALSE)(), caller.execute = FALSE, comm = 1L)
        active <<- TRUE
      }
      mpi.bcast(1L, type = 1L, rank = 0L, comm = 1L)
      .np_exog_packet(prepared, state)
    })
    if (length(ans) != size) stop("incomplete exogeneity gather")
    for (k in seq_len(size)) {
      a <- ans[[k]]
      if (!is.null(a[["error"]]))
        stop(sprintf("exogeneity on rank %d failed (%s)", k - 1L, a$error), call. = FALSE)
      if (a$rank != k - 1L || !identical(a$ids, parts[[k]]$ids))
        stop("inconsistent exogeneity assignment")
    }
    ans
  }
  list(exchange = exchange, end = end)
}

# Private input contract shared by both experimental procedures.
.np_exog_frame <- function(a, n, role) {
  if (is.matrix(a) && is.numeric(a)) a <- as.data.frame(a)
  if (!is.data.frame(a)) {
    if (!is.null(dim(a)) || !(is.factor(a) || (is.numeric(a) && !is.object(a))))
      stop("a role requires numeric or factor columns", call. = FALSE)
    a <- data.frame(value = a)
  }
  valid <- function(v) {
    is.null(dim(v)) && length(v) == n && !anyNA(v) &&
      if (is.factor(v)) {
        !anyNA(levels(v)) && nlevels(v) > 1L &&
          all(tabulate(as.integer(v), nlevels(v)) > 0L)
      } else {
        is.numeric(v) && !is.object(v) && all(is.finite(v)) &&
          is.finite(diff(range(as.double(v)))) && max(v) > min(v)
      }
  }
  if (!ncol(a) || nrow(a) != n || anyDuplicated(names(a)) ||
      !all(vapply(a, valid, logical(1L))))
    stop(sprintf("invalid %s block: use aligned varying finite numeric or populated factor columns", role),
         call. = FALSE)
  a
}

.np_exog_general <- function(y, z, w, x, method, statistic, B, seed, control, cl, ids, omitted, calibration) {
  n <- length(y)
  if (n < 3L) stop("too few observations for deleted means")
  if (!is.list(control) || is.object(control) ||
      (length(control) && (is.null(names(control)) || anyNA(names(control)) ||
                           any(!nzchar(names(control))) || anyDuplicated(names(control)))))
    stop("control needs unique named entries", call. = FALSE)
  z <- .np_exog_frame(z, n, "z")
  w <- .np_exog_frame(w, n, "w")
  if (!is.null(x)) x <- .np_exog_frame(x, n, "x")
  size <- .np_exog_pool()
  session <- .np_exog_session(size)
  on.exit(session$end(), add = TRUE)
  if (method == "lapenta-lavergne" || method == "hsiao-li-racine") {
    test <- .np_exog_wild(y,z,w,x,method,statistic,B,seed,control,size,session,calibration)
  } else {
    test <- if (method=="blundell-horowitz")
      .np_bho_dispatch(y,z,w,x,statistic,B,seed,control,size,session,calibration)
    else if (calibration=="refined")
      .np_exog_k2(y,z,w,x,method,statistic,B,seed,control,size,session)
    else .np_exog_sy_general(y, z, w, x, statistic, B, seed, control, size, session)
  }
  test$calibration$rule <- calibration
  test$call <- cl
  test$data.name <- paste(n, "observations,", ncol(z), "regressors,",
                          ncol(w), "instruments,", if (is.null(x)) 0L else ncol(x), "controls")
  test$implication <- if (is.null(x)) "E[Y - E(Y | Z) | W] = 0" else
    "E[Y - E(Y | Z, X) | W, X] = 0"
  test$caveat <- paste("Experimental. Rejection also depends on instrument validity.",
                       "Nonrejection cannot establish exogeneity or identification.")
  if (method == "hsiao-li-racine")
    test$caveat <- paste(test$caveat, "Paired HLR is experimental. One interaction null",
                         "at n=480 gave 6.106% rejection at 5% on the study coordinates.")
  test$n <- n
  test$variables <- lapply(list(z=z, w=w, x=x), function(block)
    vapply(block, function(v) if (is.ordered(v)) "ordered" else if (is.factor(v)) "nominal" else "numeric", ""))
  test$retained <- ids
  test["na.action"] <- list(omitted)
  .np_profile_exog(structure(test, class = "htest"), z, w, x)
}

# The counts describe the retained sample. Statistical cells and the
# number of multiplier contributions are independent of this display.
.np_profile_exog <- function(test, z, w, x) {
  if (!.np_profile_enabled()) return(test)
  n <- test[["n"]]
  test <- .np_profile_store(test,
    .np_profile_design(if (is.null(x)) "Z" else "(Z, X)", z, x, n = n),
    .np_profile_design("W", w, n = n))
  if (length(test[["profile.counts"]])) class(test) <- c("npexogtest", "htest")
  test
}

summary.npexogtest <- function(object, ...) {
  print(object, ...)
  .np_profile_print(object)
  invisible(object)
}

# Index observed profiles using exact column matches, without rounding numeric
# values to text or allocating the product of all possible levels.
.np_exog_codes <- function(cols) {
  key <- lapply(cols, function(v) match(v, unique(v)))
  label <- do.call(paste, c(unname(key), list(sep = ":")))
  match(label, unique(label))
}

.np_exog_mark <- function(cols, i, at) {
  keep <- rep(TRUE, length(at))
  for (v in cols)
    keep <- keep & (if (is.factor(v) && !is.ordered(v)) v[i] == v[at] else v[i] <= v[at])
  keep
}

# Product equivalent kernel. The continuous moments use the truncated
# integration domain. No discrete-continuous or ordinal-nominal coercions.
.np_exog_sy_k <- function(x, center, h, s) {
  u <- (x - center) / h
  lo <- max(-1, -center / h)
  hi <- min(1, (1 - center) / h)
  j <- seq_len(2L * s + 1L)
  a <- (hi^j - lo^j) / j
  mom <- a[seq_len(2L * s - 1L)] - a[seq_len(2L * s - 1L) + 2L]
  if (s == 2L) {
    poly <- (mom[3L] - u * mom[2L]) / (mom[1L] * mom[3L] - mom[2L]^2)
  } else {
    G <- matrix(mom[outer(seq_len(s), seq_len(s), "+") - 1L], s)
    if (rcond(G) <= 1e-11) stop("ill-conditioned boundary moment matrix")
    co <- solve(G, as.numeric(seq_len(s) == 1L))
    poly <- co[s]
    for (l in (s - 1L):1L) poly <- co[l] + u * poly
  }
  pmax(1 - u^2, 0) * poly
}

.np_exog_sy_setup <- function(y, z, w, x, control) {
  if (length(setdiff(names(control), c("h", "scale", "bounds", "grid", "gamma", "cv"))))
    stop("unsupported Song-Yuan control")
  n <- length(y)
  D <- c(unname(as.list(z)), unname(as.list(x)))
  groups <- .np_exog_codes(D)
  g <- which(!duplicated(groups))
  fin <- vapply(D, is.factor, logical(1L))
  d <- sum(!fin)
  b <- control[["bounds"]]
  h <- control[["h"]]
  grid <- control[["grid"]]
  gamma <- control[["gamma"]]
  scale <- control[["scale"]]
  cv <- control[["cv"]]
  positive <- function(a) is.numeric(a) && !is.object(a) && is.null(dim(a)) &&
    length(a) == 1L && is.finite(a) && a > 0
  if (!d && length(control)) stop("exact strata need no smoothing controls")
  if (any(vapply(control, is.null, logical(1L)))) stop("omit unused controls rather than setting NULL")
  if (!is.null(h) && (!positive(h) || !is.null(grid) || !is.null(gamma) || !is.null(scale) || !is.null(cv)))
    stop("supply a single positive h without CV controls")
  if (is.null(cv)) cv <- "baseline"
  if (!identical(cv,"sensitivity") && !identical(cv,"baseline"))
    stop("use cv = 'baseline' or 'sensitivity'")
  if (!is.null(scale) && cv != "sensitivity")
    stop("use cv = 'sensitivity' to vary the bandwidth on a common feasible grid")
  if (is.null(scale)) scale <- 1
  if (!positive(scale) || !scale %in% c(.5, .8, 1, 1.2, 1.5))
    stop("scale must be one of the five sensitivity multipliers")
  if (is.null(grid)) grid <- if (d == 1L) c(.5, .8, 1, 1.2, 1.5) else c(.6, .8, 1, 1.2, 1.4)
  if (!is.numeric(grid) || !length(grid) || is.object(grid) || !is.null(dim(grid)) ||
      any(!is.finite(grid)) || any(grid <= 0))
    stop("invalid CV constants")
  sample.range <- is.null(b)
  if (d && is.null(b)) b <- t(vapply(D[!fin], range, numeric(2L)))
  if (d && (!is.matrix(b) || !is.numeric(b) || !identical(dim(b), c(as.integer(d), 2L)) ||
            any(!is.finite(b)) || any(b[, 1L] >= b[, 2L]) ||
            any(!is.finite(as.double(b[, 2L]) - as.double(b[, 1L])))))
    stop("bounds must be a finite increasing pair for each numeric (z,x) coordinate")
  for (k in seq_len(d)) {
    j <- which(!fin)[k]
    r <- as.double(D[[j]])
    if (min(r) < b[k, 1L] || max(r) > b[k, 2L]) stop("observation outside declared support")
    D[[j]] <- (r - b[k, 1L]) / (as.double(b[k, 2L]) - b[k, 1L])
    if (any(!is.finite(D[[j]])) || length(unique(D[[j]])) != length(unique(r)))
      stop("rescaling lost predictor support")
  }
  # A4 requires 1/(2s) < gamma < min(2/(3d),1/(2(d-2))) for d>2.
  s <- 2L
  if (d) {
    upper <- min(2 / (3 * d), if (d > 2) .5 / (d - 2) else Inf)
    while (.5 / s >= upper) s <- s + 2L
    if (is.null(gamma)) gamma <- if (d <= 2L) .30 else (.5 / s + upper) / 2
    if (!positive(gamma) || gamma <= .5 / s || gamma >= upper)
      stop("gamma incompatible with the kernel order and smoothing dimension")
  }
  levels.w <- .np_exog_codes(as.list(w))
  reps <- which(!duplicated(levels.w))
  marks <- .np_exog_codes(c(as.list(w),as.list(x)))
  at <- which(!duplicated(marks))
  list(n = n, y = as.double(y), D = D, w = as.list(w), x = as.list(x), d = d, s = s,
       cv = cv, sample.range = sample.range,
       gamma = gamma, grid = sort(unique(grid)), scale = scale, h = h, bounds = b,
       g = g, groups = groups, rows = unname(split(seq_len(n), factor(groups, levels = seq_along(g)))),
       marker = at, freq = tabulate(marks), wm = levels.w[at], reps = reps,
       wgroup = levels.w, m = length(at))
}

# Remove only one row at identical conditioning profiles. For all i in
# a profile the denominator is the same. A common reference avoids losing
# the centered signal when the response has a large offset.
.np_exog_sy_weights <- function(u, group, h) {
  i <- u$g[group]
  k <- rep(1, u$n)
  for (v in u$D) {
    if (is.factor(v)) k <- k * (v == v[i])
    else k <- k * .np_exog_sy_k(v, v[i], h, u$s)
  }
  own <- k[i]
  k[i] <- 0
  den <- sum(k)
  mass <- sum(abs(k))
  # Include the self weight in the numerical reference. Otherwise a
  # lone donor at an algebraic root looks perfectly conditioned even
  # though numerator and denominator consist solely of roundoff.
  if (!is.finite(mass) || !is.finite(den) || !is.finite(own) ||
      abs(den) <= 64 * .Machine$double.eps * (mass + abs(own)))
    return(NULL)
  r <- u$rows[[group]]
  e <- (u$y[r] - u$y[i]) * (1 + own / den) - sum(k * (u$y - u$y[i])) / den
  if (any(!is.finite(e))) return(NULL)
  k[i] <- own
  list(k = k, den = den, e = e, ratio = den / mass,
       effective = den^2 / (sum(k[-i]^2)))
}

.np_exog_sy_cv <- function(u, groups, h) {
  scales <- if (u$cv == "sensitivity") c(1, .5, .8, 1.2, 1.5) else 1
  vapply(h, function(t) {
    loss <- 0
    for (k in scales) for (i in groups) {
      a <- .np_exog_sy_weights(u, i, k * t)
      if (is.null(a)) return(Inf)
      if (k == 1) loss <- loss + sum(a$e^2)
    }
    loss / u$n
  }, numeric(1L))
}

# Empirical cumulative sums on a product order. The cross term drops one
# axis. Never split ties at the pivot. Nominal dimensions define strata.
.np_exog_sy_order <- function(w) {
  nominal <- vapply(w, function(v) is.factor(v) && !is.ordered(v), logical(1L))
  n <- length(w[[1L]])
  sets <- if (any(nominal)) split(seq_len(n), .np_exog_codes(w[nominal])) else list(seq_len(n))
  ranks <- lapply(w[!nominal], function(v) match(v, sort(unique(v))))
  list(sets = sets, ranks = ranks)
}
.np_exog_sy_dominance <- function(ordering, mass) {
  ranks <- ordering$ranks
  rec <- function(p, q, d) {
    if (!length(p) || !length(q)) return(numeric(length(q)))
    if (!d) return(rep(sum(mass[p]), length(q)))
    a <- ranks[[d]]
    if (d == 1L) {
      o <- order(a[p])
      return(c(0, cumsum(mass[p[o]]))[1L + findInterval(a[q], a[p[o]])])
    }
    limits <- range(a[c(p, q)])
    if (limits[1L] == limits[2L]) return(rec(p, q, d - 1L))
    mid <- floor(mean(limits))
    low <- a[p] <= mid
    cut <- a[q] <= mid
    z <- numeric(length(q))
    z[cut] <- rec(p[low], q[cut], d)
    z[!cut] <- rec(p[!low], q[!cut], d) + rec(p[low], q[!cut], d - 1L)
    z
  }
  ans <- numeric(length(mass))
  for (g in ordering$sets) ans[g] <- rec(g, g, length(ranks))
  ans
}

# Private general Song-Yuan calculation. Use one independent contribution
# per observation. Correct the excluded marker in the multiplier process only.
.np_exog_sy_panel <- function(u, ids, h, ordering) {
  n <- u$n
  m <- u$m
  k <- u$marker
  obs <- var <- numeric(m)
  score <- matrix(0, m, length(ids))
  stats <- c(min.ratio = Inf, min.effective = Inf, min.indicator = Inf,
             max.indicator = -Inf, signed.rows = 0, max.row.energy = 0,
             max.integrated.energy = 0, squared.energy = 0, peak.row = Inf)
  for (j in unique(u$groups[ids])) {
    a <- .np_exog_sy_weights(u, j, h)
    if (is.null(a)) stop(sprintf("unresolved deleted mass at retained row %d", u$g[j]))
    take <- which(u$groups[ids] == j)
    rows <- ids[take]
    # Common weighted marker totals including the entire conditioning cell.
    # Removing only row i gives (total * J_i - weighted.J)/deleted.mass.
    by.w <- as.vector(rowsum(a$k, u$wgroup, reorder = FALSE))
    mass <- .np_exog_sy_dominance(ordering, by.w)[u$wm]
    total <- sum(a$k)
    mask <- .np_exog_mark(u$x, u$g[j], k)
    e <- a$e[match(rows, u$rows[[j]])]
    for (l in seq_along(rows)) {
      i <- rows[l]
      J <- .np_exog_mark(u$w, i, k)
      diff <- (total * J - mass) / a$den
      fitted <- J - diff
      if (any(!is.finite(fitted))) stop("unresolved conditional indicator")
      stats[3L] <- min(stats[3L], fitted)
      stats[4L] <- max(stats[4L], fitted)
      obs <- obs + e[l] * (mask & J)
      score[, take[l]] <- e[l] * mask * diff
    }
    stats[1L] <- min(stats[1L], a$ratio)
    stats[2L] <- min(stats[2L], a$effective)
    stats[5L] <- stats[5L] + length(rows) * (a$den < 0)
  }
  var <- rowSums(score^2)
  stats[6L] <- max(colSums(score^2))
  energy <- drop(crossprod(u$freq/n, (score/u$spread)^2))
  stats[7L] <- max(energy)
  stats[8L] <- sum(energy^2)
  stats[9L] <- ids[which.max(energy)]
  list(obs = obs, variance = var, score = score, diagnostics = stats)
}

.np_exog_sy_compute <- function(a, rank, state) {
  out <- list(rank = rank, ids = a$ids)
  if (a$type == "sy.init") {
    state$u <- u <- a$input
    state$ordering <- .np_exog_sy_order(lapply(u$w, function(v) v[u$reps]))
    state$panels <- new.env(parent = emptyenv())
    state$cache <- as.double(u$m) * length(a$ids) <= 2^21
    state$ids <- a$ids
    return(out)
  }
  u <- state$u
  ids <- state$ids
  if (a$type == "sy.cv") {
    out$loss <- .np_exog_sy_cv(u, a$ids, a$h)
    return(out)
  }
  fit <- a$type == "sy.fit"
  if (!fit && a$type != "sy.draw") stop("unrecognized marker packet")
  if (fit) {
    out$obs <- out$variance <- numeric(u$m)
    out$diagnostics <- c(Inf, Inf, Inf, -Inf, 0, 0, 0, 0, Inf)
    out$rows <- length(ids)
  } else {
    if (nrow(a$xi) != length(ids)) stop("incorrect multiplier row count")
    out$process <- matrix(0, u$m, length(a$ids))
  }
  if (!length(ids)) return(out)
  width <- min(128L, max(1L, floor(.np_exog_chunk() / u$m)))
  for (low in seq(1, length(ids), by = width)) {
    ix <- seq.int(low, min(length(ids), low + width - 1))
    key <- as.character(low)
    if (fit || !state$cache) {
      p <- .np_exog_sy_panel(u, ids[ix], a$h, state$ordering)
      score <- p$score
      if (state$cache) state$panels[[key]] <- score
    } else score <- state$panels[[key]]
    if (fit) {
      out$obs <- out$obs + p$obs
      out$variance <- out$variance + p$variance
      out$diagnostics <- .np_exog_sy_combine(out$diagnostics, p$diagnostics)
    } else out$process <- out$process + score %*% a$xi[ix,,drop = FALSE]
  }
  out
}

.np_exog_sy_combine <- function(a,b) {
  if (a[7] > b[7] || (a[7] == b[7] && a[9] < b[9])) b[9] <- a[9]
  b[1:3] <- pmin(a[1:3], b[1:3])
  b[c(4,6,7)] <- pmax(a[c(4,6,7)], b[c(4,6,7)])
  b[c(5,8)] <- a[c(5,8)] + b[c(5,8)]
  b
}

.np_exog_sy_general <- function(y, z, w, x, statistic, B, seed, control, size, session) {
  if (!length(control) && .np_exog_binary(z, w, x))
    return(.np_exog_contrast(y, z, w, TRUE, statistic, B, seed, size, session, FALSE))
  u <- .np_exog_sy_setup(y, z, w, x, control)
  u$spread <- diff(range(u$y))
  if (!is.finite(u$spread) || u$spread == 0)
    stop("unresolved conditional score variance")
  n <- u$n
  cap <- .np_exog_chunk()
  # Rows belong to a single rank, including rank zero. Retain the order of
  # original observations for the seeded stream and the empirical measure.
  owner <- (seq_len(n) - 1L) %% size + 1L
  groups <- (seq_along(u$g) - 1L) %% size + 1L
  rows <- lapply(seq_len(size), function(k) which(owner == k))
  exchange <- function(task) session$exchange(lapply(seq_len(size), task))
  exchange(function(k) list(type = "sy.init", owner = k-1L, ids = rows[[k]], input = u))
  loss <- NULL
  h <- u$h
  if (!u$d) h <- 1
  if (is.null(h)) {
    choices <- u$grid * n^(-u$gamma)
    if (any(!is.finite(choices)) || any(choices<=0)) stop("unresolved CV bandwidth")
    cv <- exchange(function(k) list(type = "sy.cv", owner = k-1L,
                                    ids = which(groups == k), h = choices))
    loss <- Reduce("+", lapply(cv, function(r) r$loss))
    if (!any(is.finite(loss)))
      stop(sprintf("no feasible CV bandwidth (%s), inspect deleted support or specify h", u$cv))
    h <- choices[which.min(loss)] * u$scale
  }
  fit <- exchange(function(k) list(type = "sy.fit", owner = k-1L, ids = rows[[k]], h = h))
  get.sum <- function(key) Reduce("+", lapply(fit, function(a) a[[key]]))
  signal <- get.sum("obs") / sqrt(n)
  var <- get.sum("variance") / n
  diag <- Reduce(.np_exog_sy_combine, lapply(fit, function(a) a$diagnostics))
  if (any(!is.finite(c(signal, var, diag))) || sum(var) <= 1e-24 * diff(range(u$y))^2)
    stop("unresolved conditional score variance")
  observed <- c(ks = max(abs(signal)), cvm = sum(u$freq * signal^2) / n)
  if (any(!is.finite(observed)) || (any(signal!=0) && observed[["cvm"]]==0))
    stop("unresolved observed marker statistic")
  integrated <- sum(u$freq * (var / u$spread^2))
  if (!is.finite(integrated) || integrated<=0 || diag[8L]<=0)
    stop("unresolved integrated score variance")
  lower <- 2 * stats::pnorm(-observed[["ks"]] / sqrt(max(var)))
  support <- list(profiles = length(u$g), markers = u$m, bounds = u$bounds, diagnostics = diag,
                  support.source = if (!u$d) "exact" else if (u$sample.range) "sample range" else "supplied",
                  max.score.share = unname(diag[6L] / (n * sum(var))),
                  max.cvm.share = unname(diag[7L] / integrated),
                  max.cvm.row = as.integer(diag[9L]),
                  cvm.effective.n = unname((integrated / sqrt(diag[8L]))^2),
                  conditional.KS.tail.floor = lower)
  if (diag[3L] < -1e-8 || diag[4L] > 1 + 1e-8 || diag[5L] > 0)
    warning(sprintf(paste("Signed weights give conditional indicators in [%.6g, %.6g]",
                          "and %d negative deleted masses. No clipping applied. Inspect support."),
                    diag[3L], diag[4L], diag[5L]), call. = FALSE)
  if (u$d > 2L) warning("Higher-order product smoothing is experimental and uncalibrated.", call. = FALSE)
  if (support$max.cvm.share > .5)
    warning(sprintf("Retained row %d contributes %.1f percent of integrated multiplier variance.",
                    support$max.cvm.row,100*support$max.cvm.share), call.=FALSE)
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope), add = TRUE)
  .np_rng_scope_seed(scope, seed)
  progress <- .np_progress_activity_begin(B, "Exogeneity", "Multipliers")
  completed <- FALSE
  on.exit(.np_progress_activity_end(progress, completed), add = TRUE)
  # Packet sizes account separately for sending n rows and gathering
  # size partial processes. Limit the working set even for B much larger.
  width <- max(1, min(256, floor(cap / max(n, as.double(size) * u$m))))
  exceed <- c(ks = 0, cvm = 0)
  done <- 0
  while (done < B) {
    b <- min(width, B - done)
    xi <- matrix(stats::rnorm(as.double(n) * b), n, b)
    parts <- exchange(function(k) list(type = "sy.draw", owner = k-1L, ids = as.integer(done + seq_len(b)),
                                       xi = xi[rows[[k]], , drop = FALSE], h = h))
    draws <- Reduce("+", lapply(parts, function(a) a$process)) / sqrt(n)
    if (any(!is.finite(draws))) stop("nonfinite multiplier process")
    sim <- rbind(ks = apply(abs(draws), 2L, max), cvm = colSums(u$freq * draws^2) / n)
    if (any(!is.finite(sim))) stop("unresolved reference statistic")
    exceed <- exceed + rowSums(sim >= observed)
    done <- done + b
    .np_progress_activity_step(progress, done, "Multipliers")
  }
  completed <- TRUE
  value <- observed[statistic]
  names(value) <- if (statistic == "cvm") "CvM" else "KS"
  calibration <- list(B = B, seed = seed, exceed = exceed[[statistic]], both.exceed = exceed,
                      observed = observed, h = if (u$d) h else NULL,
                      order = if (u$d) u$s else NULL, gamma = if (!is.null(loss)) u$gamma else NULL,
                      constants = if (!is.null(loss)) u$grid else NULL, loss = loss,
                      cv = if (!is.null(loss)) u$cv else NULL,
                      scale = if (!is.null(loss)) u$scale else NULL,
                      selected.constant = if (!is.null(loss)) u$grid[which.min(loss)] else NULL,
                      calibration = "fixed-nuisance corrected Gaussian multipliers")
  list(statistic = value, p.value = (1 + exceed[[statistic]]) / (1 + as.double(B)),
       support = support, method = "Song-Yuan empirical markers (experimental)",
       rows.by.rank = vapply(fit, function(a) a$rows, integer(1L)), calibration = calibration)
}

# Experimental Blundell-Horowitz extension. All matrices are per-call.
.np_bh_gl <- function(m) {
  j <- seq_len(m-1L)
  a <- matrix(0,m,m)
  a[cbind(j+1L,j)] <- j/sqrt(4*j^2-1)
  g <- eigen(a, symmetric=TRUE)
  list(t=(1+g$values)/2, wt=g$vectors[1L,]^2)
}

# Equivalent Epanechnikov kernel, truncated in the evaluation coordinate.
.np_bh_kernel <- function(t, v, h, paired=FALSE, order=2L, pair=NULL, weight=NULL) {
  if (!is.null(pair) || !is.null(weight)) {
    if (!isTRUE(paired) || !isTRUE(order==2L) || is.factor(v) || is.factor(pair) ||
        !length(v) || length(pair)!=length(v) || length(weight)!=length(t) ||
        !length(t) || length(t)%%length(v)!=0L)
      stop("Invalid paired BH quadrature tile",call.=FALSE)
  }
  if (is.factor(v)) return(1 * outer(as.integer(t), as.integer(v), "=="))
  l <- pmax(-1,-t/h)
  r <- pmin(1,(1-t)/h)
  moment <- function(j) .75*((r^(j+1)-l^(j+1))/(j+1)-(r^(j+3)-l^(j+3))/(j+3))
  u <- if (paired) (v-t)/h else outer(-t,v,"+")/h
  base <- .75*pmax(1-u*u,0)/h
  m0 <- moment(0)
  m1 <- moment(1)
  m2 <- moment(2)
  den <- m0*m2-m1^2
  if (any(!is.finite(den) | den <= 64*.Machine$double.eps*m0*m2))
    stop("unresolved kernel moment matrix")
  if (order == 2L) {
    left <- base*((m2-u*m1)/den)
    if (is.null(pair)) return(left)
    # Both kernels are centered at t. Only the donor coordinate changes.
    v <- (pair-t)/h
    right <- (.75*pmax(1-v*v,0)/h)*((m2-v*m1)/den)
    return(weight*left*right)
  }
  # Higher even order is used only for the deleted structural mean.
  j <- seq_len(order)
  rhs <- as.double(j==1L)
  mom <- vapply(0:(2*order-2L),moment,numeric(length(t)))
  dim(mom) <- c(length(t),2*order-1L)
  at <- outer(j,j,"+")-1L
  coef <- vapply(seq_along(t),function(i) {
    M <- matrix(mom[i,at],order,order)
    if (rcond(M)<1e-10) stop("unstable higher order kernel")
    solve(M,rhs)
  },numeric(order))
  value <- 0
  for (k in rev(j)) value <- value*u+coef[k,]
  base*value
}

# Counting-measure density kernels, normalized around each donor. Store
# only O(levels) entries for the MPI row packets and the integrated Gram.
.np_exog_mass <- function(v, a) {
  if (a == 0) return(NULL)
  k <- nlevels(v)
  if (!is.ordered(v)) return(list(a=a, count=k, norm=1+(k-1)*a))
  s <- dlev(v)
  step <- a^diff(s)
  # Tail sums exclude the level itself. Squared tails are used only
  # outside the interval between the two centres in the inner product.
  tails <- function(r) {
    left <- right <- numeric(k)
    for (j in seq_len(k-1L)) {
      left[j+1L] <- r[j]*(1+left[j])
      right[k-j] <- r[k-j]*(1+right[k-j+1L])
    }
    list(left=left,right=right)
  }
  t1 <- tails(step)
  t2 <- tails(step^2)
  list(a=a, scores=s, norm=1+t1$left+t1$right, left=t2$left, right=t2$right)
}

.np_exog_mass_pair <- function(m, i, j) {
  if (is.null(m[["scores"]])) {
    cross <- 2*m$a+(m$count-2)*m$a^2
    return((cross+(i==j)*(1-m$a)^2)/m$norm^2)
  }
  lo <- pmin(i,j)
  hi <- pmax(i,j)
  base <- m$a^(m$scores[hi]-m$scores[lo])
  base*((hi-lo+1)+m$left[lo]+m$right[hi])/(m$norm[i]*m$norm[j])
}

# Exact joint profiles. Preserve the ordered and nominal level sets.
.np_bh_profiles <- function(cols, n) {
  if (!length(cols) || !any(vapply(cols,is.numeric,TRUE))) return(NULL)
  for (v in cols) if (!is.null(names(v)) || !anyDuplicated(v)) return(NULL)
  # Profile requests share the occupied-key index. The original
  # opportunistic reuse policy applies only without a request.
  requested <- .np_profile_enabled()
  if (requested) {
    part <- .np_exact_profiles(cols, NULL)
    if (is.list(part)) return(list(at=part$first, key=part$id))
    if (identical(part, "limit")) return(NULL)
  }
  key <- if (length(cols)==1L) match(cols[[1L]],unique(cols[[1L]])) else
    .np_exog_codes(cols)
  at <- which(!duplicated(key))
  if (length(at)<n && (requested || length(at)<=n/2)) list(at=at,key=key)
}

.np_bh_rows <- function(cols,i,n,h,order=2L,mass=NULL,
                        map=.np_bh_profiles(cols,n)) {
  # Compute once per identical tuple. Restore the original matrix before
  # deleting the observation, normalizing weights or multiplying responses.
  if (!is.null(map)) {
    cols <- lapply(cols,function(v) v[map$at])
    n <- length(map$at)
    take <- map$key[i]
    i <- unique(take)
  }
  out <- matrix(1,length(i),n)
  if (is.null(mass)) {
    for (v in cols) out <- out*.np_bh_kernel(v[i],v,h,order=order)
  } else for (j in seq_along(cols)) {
    v <- cols[[j]]
    m <- mass[[j]]
    if (is.null(m)) {
      out <- out*.np_bh_kernel(v[i],v,h,order=order)
    } else if (is.null(m[["scores"]])) {
      u <- as.integer(v)
      out <- out*((m$a+(1-m$a)*outer(u[i],u,"=="))/m$norm)
    } else {
      u <- m$scores[as.integer(v)]
      K <- m$a^abs(outer(u[i],u,"-"))
      out <- out*sweep(K,2L,m$norm[as.integer(v)],"/")
    }
  }
  if (!is.null(map)) out <- out[match(take,i),map$key,drop=FALSE]
  out
}

# The control Gram is analytic. For a density Gram, integrate only
# overlapping supports, splitting also at both boundary regime changes.
.np_bh_pair <- function(a,b,h,gl,ell) {
  if (is.factor(a)) return(as.double(a==b))
  if (ell) {
    m <- (a+b)/2
    return(exp(-(a-b)^2)*sqrt(pi)/2*
      (stats::pnorm(sqrt(8)*(1-m))-stats::pnorm(-sqrt(8)*m)))
  }
  lo <- pmax(0,pmax(a,b)-h)
  hi <- pmin(1,pmin(a,b)+h)
  ix <- which(lo < hi)
  ans <- numeric(length(lo))
  if (!length(ix)) return(ans)
  a <- a[ix]
  b <- b[ix]
  l <- lo[ix]
  for (end in sort(c(h,1-h,1))) {
    r <- pmin(end,hi[ix])
    id <- which(r>l)
    if (!length(id)) next
    dx <- r[id]-l[id]
    # Batch independent nodes, but sum them in the original order.
    # Bound temporary storage even for the largest supported profile set.
    value <- numeric(length(id))
    nodes <- length(gl$t)
    width <- max(1L,floor(65536/nodes))
    for (first in seq.int(1L,length(id),by=width)) {
      rows <- first:min(length(id),first+width-1L)
      idx <- id[rows]
      m <- length(idx)
      t <- l[idx]+dx[rows]*rep(gl$t,each=m)
      terms <- matrix(.np_bh_kernel(t,a[idx],h,TRUE,pair=b[idx],
                                    weight=rep(gl$wt,each=m)),m,nodes)
      v <- numeric(m)
      for (k in seq_len(nodes)) v <- v+terms[,k]
      value[rows] <- v
    }
    ans[ix[id]] <- ans[ix[id]]+dx*value
    l[id] <- r[id]
  }
  ans
}

# Exact profile reuse. Factor a column at a time when all pairs would
# exceed the Gram budget. The stop is on residual mass, never on degree.
.np_bh_factor <- function(cols,n,h,ell=FALSE,budget=2^22,mass=NULL) {
  if (!length(cols)) return(list(L=matrix(1,n,1L),error=0,quadrature=0,profiles=1L))
  id <- .np_exog_codes(cols)
  at <- match(seq_len(max(id)),id)
  v <- lapply(cols,function(a) a[at])
  m <- length(at)
  if (m > budget) .np_bho_capacity("BH profile budget exhausted")
  grid <- .np_bh_gl(24L)
  coarse <- .np_bh_gl(16L)
  pair <- function(i,j,gl) {
    a <- rep(1,length(i))
    if (is.null(mass)) {
      for (f in v) a <- a*.np_bh_pair(f[i],f[j],h,gl,ell)
    } else for (axis in seq_along(v)) {
      f <- v[[axis]]
      m <- mass[[axis]]
      if (is.null(m)) a <- a*.np_bh_pair(f[i],f[j],h,gl,ell)
      else a <- a*.np_exog_mass_pair(m,as.integer(f[i]),as.integer(f[j]))
    }
    a
  }
  idx <- seq_len(m)
  diagonal <- pair(idx,idx,grid)
  qerror <- max(abs(pair(idx,idx,coarse)-diagonal))/max(diagonal)
  if (!is.finite(qerror) || qerror>1e-8 || any(diagonal<=0))
    stop("unresolved BH integral")
  cap <- min(m,floor(budget/n))
  if (!cap) .np_bho_capacity("BH factor budget exhausted")
  L <- matrix(0,m,cap)
  rest <- diagonal
  used <- 0L
  while (max(rest)>1e-12*max(diagonal)) {
    if (used == cap) .np_bho_capacity("BH factor budget exhausted before convergence: ",
             "rank limit floor(2^22/n) reached")
    k <- which.max(rest)
    column <- pair(idx,rep.int(k,m),grid)
    if (used) {
      j <- seq_len(used)
      column <- column-drop(L[,j,drop=FALSE] %*% L[k,j])
    }
    next.col <- column/sqrt(rest[k])
    used <- used+1L
    L[,used] <- next.col
    rest <- rest-next.col^2
    if (any(!is.finite(rest)) || min(rest) < -1e-10*max(diagonal))
      stop("unresolved BH Gram residual")
  }
  list(L=L[id,seq_len(used),drop=FALSE],profiles=m,
       error=sum(abs(rest[id]))/sum(diagonal[id]),quadrature=qerror)
}

.np_bh_loo <- function(y,cols,i,h,order) {
  n <- length(y)
  a <- .np_bh_rows(cols,i,n,h,order)
  loc <- cbind(seq_along(i),i)
  own <- a[loc]
  a[loc] <- 0
  den <- rowSums(a)
  mass <- rowSums(abs(a))
  d <- (den+own)/n
  if (any(!is.finite(den) | !is.finite(d) | d<=0 | abs(den)<=128*.Machine$double.eps*(mass+abs(own)) |
          abs(den+own)<=128*.Machine$double.eps*(mass+abs(own))))
    stop("unresolved deleted mass or marginal density")
  a <- a/den
  e <- rowSums(a*(y[i]-rep(y,each=length(i))))
  if (any(!is.finite(e)) || any(!is.finite(a^2))) stop("nonfinite deleted residual")
  list(e=e,d=d,den=den,leverage=apply(abs(a),1L,max),
       ratio=abs(den)/mass,neighbors=rowSums(a!=0))
}

.np_bh_cv <- function(y,z,x) {
  n <- length(y)
  group <- .np_exog_codes(c(z,x))
  count <- tabulate(group)
  at <- match(seq_along(count),group)
  cols <- lapply(c(z,x),function(v) v[at])
  summed <- rowsum(y,group,reorder=FALSE)[,1L]
  menu <- c(.6,.8,1,1.2,1.4)
  scales <- c(.5,.8,1,1.2,1.5)
  loss <- function(h) {
    ans <- 0
    for (i in .np_bh_blocks(length(at),length(at))) {
      K <- .np_bh_rows(cols,i,length(at),h)
      own <- K[cbind(seq_along(i),i)]
      den <- drop(K %*% count)-own
      if (any(!is.finite(den) | abs(den)<=128*.Machine$double.eps*drop(abs(K)%*%count)))
        return(Inf)
      pick <- which(group %in% i)
      row <- match(group[pick],i)
      fitted <- (drop(K%*%summed)[row]-own[row]*y[pick])/den[row]
      ans <- ans+sum((y[pick]-fitted)^2)
    }
    ans/n
  }
  risks <- vapply(menu,function(k)
    vapply(scales*k*n^(-.3),loss,0.),numeric(length(scales)))
  admissible <- colSums(!is.finite(risks))==0L
  if (!any(admissible)) stop("no feasible BH comparison bandwidth")
  best <- which(admissible)[which.min(risks[scales==1,admissible])]
  list(c=menu[best],risks=risks,menu=menu,scales=scales,feasible=admissible)
}

.np_bh_blocks <- function(n,width) {
  block <- floor(2^18/width)
  if (block < 1L) .np_bho_capacity("BH single-row workspace exceeds budget")
  split(seq_len(n),(seq_len(n)-1L)%/%min(64,block))
}

.np_bh_poly <- function(a,b) {
  leg <- function(x) {
    u <- 2*x-1
    cbind(1,sqrt(3)*u,sqrt(5)*(3*u^2-1)/2,sqrt(7)*(5*u^3-3*u)/2)
  }
  at <- which(outer(0:3,0:3,"+")<=3L,arr.ind=TRUE)
  leg(a)[,at[,1L]]*leg(b)[,at[,2L]]
}

# Separate double series in the output and input variables (BH section 3.3).
.np_bh_series <- function(z,x,w,b) {
  g <- .np_bh_gl(12L)
  t <- g$t
  m <- length(t)
  q <- g$wt
  K <- function(a) .np_bh_kernel(t,a,b)
  Z <- K(z)
  W <- K(w)
  X <- K(x)
  ell <- exp(outer(t,t))
  D <- J <- matrix(0,10L,10L)
  P <- .np_bh_poly(rep(t,m),rep(t,each=m))
  for (k in seq_len(m)) {
    H <- tcrossprod(sweep(Z,2L,X[k,],"*"),W)/length(z)
    U <- tcrossprod(sweep(H,2L,q,"*"),H)
    # Integrate the t coordinate of each output polynomial once.
    left <- rowsum(P*rep(q*ell[k,],each=m),rep(seq_len(m),m),reorder=FALSE)
    x0 <- rep(t[k],m)
    D <- D+q[k]*crossprod(left*q,H%*%(.np_bh_poly(x0,t)*q))
    J <- J+q[k]*crossprod(left*q,U%*%(.np_bh_poly(t,x0)*q))
  }
  list(Z=t(Z)*rep(sqrt(q),each=length(z)),X=exp(outer(x,t))*rep(sqrt(q),each=length(x)),
       first=tcrossprod(.np_bh_poly(x,w),D),second=tcrossprod(.np_bh_poly(z,x),J),
       D=D,J=J)
}

# Use a single exchange for several small returns on a repeated design.
# Preserve the original rank assignment, numerical blocks and byte budget.
.np_bh_windows <- function(blocks, cols, n, width, budget) {
  span <- floor(budget/(length(blocks[[1L]])*as.double(width)))
  if (length(blocks)<2L || span<2L || is.null(.np_bh_profiles(cols,n)))
    return(lapply(blocks,list))
  split(blocks,(seq_along(blocks)-1L)%/%span)
}

.np_bh_submit <- function(session,blocks,size,payload) {
  tasks <- lapply(seq_len(size),function(k) {
    at <- lapply(blocks,function(i) i[(i-1L)%%size==k-1L])
    c(list(owner=k-1L,ids=if (length(at)==1L) at[[1L]] else at),payload)
  })
  parts <- session$exchange(tasks)
  if (length(blocks)==1L) return(list(parts))
  # Check in original block-major, then rank-major order.
  lapply(seq_along(blocks),function(j) lapply(seq_len(size),function(k) {
    ans <- parts[[k]]$panels[[j]]
    if (!is.null(ans[["error"]]))
      stop(sprintf("exogeneity on rank %d failed (%s)",k-1L,ans$error),call.=FALSE)
    if (ans$rank!=k-1L || !identical(ans$ids,tasks[[k]]$ids[[j]]))
      stop("inconsistent exogeneity assignment")
    ans
  }))
}

.np_bh_panels <- function(a,rank,state,compute) {
  parts <- a$ids
  panels <- vector("list",length(parts))
  for (j in seq_along(parts)) {
    a$ids <- parts[[j]]
    panels[[j]] <- tryCatch(compute(a,rank,state),
      error=function(e) list(error=substr(conditionMessage(e),1L,512L)))
    if (!is.null(panels[[j]][["error"]])) break
  }
  list(rank=rank,ids=parts,panels=panels)
}

.np_exog_bh_compute <- function(a,rank,state) {
  if (is.list(a$ids)) return(.np_bh_panels(a,rank,state,.np_exog_bh_compute))
  if (a$owner!=rank) stop("incorrect BH owner")
  out <- list(rank=rank,ids=a$ids)
  if (a$type %in% c("bh.operator","bh.deleted"))
    return(.np_bho_task(a,rank,state))
  if (a$type=="bh.init") {
    if (isTRUE(a[["staged"]])) {
      state$bh <- state$model
      state$model <- NULL
    } else state$bh <- a$input
    return(out)
  }
  s <- state$bh
  if (a$type=="bh.factor") {
    key <- a$field
    if (is.null(s) || !key %in% c("W","Z","first","second"))
      stop("invalid BH factor assignment")
    if (a$ids[1L]==1L) state[[key]] <- vector("list",a$parts)
    pieces <- state[[key]]
    pieces[[a$ids]] <- a$block
    if (a$ids==a$parts) {
      if (any(vapply(pieces,is.null,TRUE))) stop("missing BH factor columns")
      s[[key]] <- do.call(cbind,pieces)
      state$bh <- s
      state[[key]] <- NULL
    } else state[[key]] <- pieces
    return(out)
  }
  if (a$type!="bh.rows" || is.null(s)) stop("missing BH row state")
  i <- a$ids
  if (!length(i)) return(out)
  n <- length(s$y)
  fit <- .np_bh_loo(s$y,c(s$z,s$x),i,s$h,s$order)
  X <- .np_bh_rows(s$x,i,n,s$b)
  W <- .np_bh_rows(s$w,i,n,s$b)
  A <- X*W/n
  if (s$paper) {
    corrected <- s$first[i,,drop=FALSE]-s$second[i,,drop=FALSE]/fit$d
  } else {
    D <- X*.np_bh_rows(s$z,i,n,s$b)
    correction <- tcrossprod((D%*%s$W)/(n*fit$d),s$W)
    corrected <- (X*(W-correction))%*%s$Z/n
  }
  A[cbind(seq_along(i),i)] <- 0
  observed <- A%*%s$Z
  if (any(!is.finite(observed)) || any(!is.finite(corrected)))
    stop("nonfinite BH features")
  c(out,fit,list(observed=observed,corrected=corrected))
}

.np_bh_collect <- function(s,size,session) {
  n <- length(s$y)
  p <- ncol(s$Z)
  r <- if (s$paper) 10L else p
  # Send large factors by column ranges rather than replicating a single
  # large command. Each rank reuses the same factors for all its row batches.
  bytes <- 48*1024^2/size
  chunks <- character()
  init <- s
  if (as.double(utils::object.size(init))>bytes) {
    chunks <- intersect(names(s),c("W","Z","first","second"))
    init[chunks] <- NULL
  }
  width <- floor(bytes/(8*n))
  if (as.double(utils::object.size(init))>bytes || width<1L) {
    if (size==1L || as.double(utils::object.size(init))>48*1024^2)
      .np_bho_capacity("BH design exceeds exchange budget")
    # A transport limit alone must not change the simulation basis.
    .np_exog_stage(s,size,session)
    chunks <- character()
    session$exchange(lapply(seq_len(size),function(k)
      list(type="bh.init",owner=k-1L,ids=integer(),staged=TRUE)))
  } else {
    session$exchange(lapply(seq_len(size),function(k)
      list(type="bh.init",owner=k-1L,ids=integer(),input=init)))
  }
  for (field in chunks) {
    columns <- seq_len(ncol(s[[field]]))
    parts <- split(columns,(columns-1)%/%width)
    for (j in seq_along(parts)) {
      block <- s[[field]][,parts[[j]],drop=FALSE]
      session$exchange(lapply(seq_len(size),function(k)
        list(type="bh.factor",owner=k-1L,ids=j,field=field,parts=length(parts),block=block)))
    }
  }
  obs <- matrix(0,n,p)
  cor <- matrix(0,n,r)
  e <- numeric(n)
  work <- integer(size)
  den <- matrix(0,n,5L)
  blocks <- .np_bh_blocks(n,max(n,p+r+6L))
  windows <- .np_bh_windows(blocks,c(s$z,s$x),n,p+r+6L,2^18)
  for (batch in windows) for (ans in .np_bh_submit(session,batch,size,list(type="bh.rows"))) {
    for (k in seq_len(size)) {
      a <- ans[[k]]
      i <- a$ids
      if (!length(i)) next
      obs[i,] <- a$observed
      cor[i,] <- a$corrected
      e[i] <- a$e
      den[i,] <- cbind(a$den,a$d,a$leverage,a$ratio,a$neighbors)
      work[k] <- work[k]+length(i)
    }
  }
  if (sum(work)!=n) stop("missing BH contributions")
  list(O=obs,C=cor,e=e,work=work,diagnostics=c(min.den=min(abs(den[,1L])),
    min.d=min(den[,2L]),max.weight=max(den[,3L]),min.ratio=min(den[,4L]),
    min.neighbors=min(den[,5L]),negative=sum(den[,1L]<0)))
}

.np_bh_spectrum <- function(C,X,budget=2^22) {
  n <- nrow(C)
  m <- ncol(C)*as.double(ncol(X))
  if (min(m,n)^2 > budget) .np_bho_capacity("BH spectrum exceeds the numerical workspace")
  if (m<n) {
    G <- matrix(0,m,m)
    for (i in .np_bh_blocks(n,m)) {
      P <- C[i,rep(seq_len(ncol(C)),ncol(X)),drop=FALSE]*
        X[i,rep(seq_len(ncol(X)),each=ncol(C)),drop=FALSE]
      G <- G+crossprod(P)
    }
  } else {
    G <- tcrossprod(C)*tcrossprod(X)
  }
  trace <- sum(diag(G))/n
  if (!is.finite(trace) || trace <= 0) stop("unresolved BH score variance")
  lam <- eigen(G/n,symmetric=TRUE,only.values=TRUE)$values
  cutoff <- 16*.Machine$double.eps*length(lam)*max(lam)
  if (min(lam)< -cutoff) stop("indefinite BH covariance")
  retained <- lam>cutoff
  err <- sum(abs(lam[!retained]))/trace
  if (!any(retained) || err>1e-9 || abs(sum(lam)/trace-1)>1e-10)
    stop("unresolved BH spectrum")
  list(values=lam[retained],trace=trace,residual=err,cutoff=cutoff,
       rank=sum(retained),dimension=length(lam))
}

.np_bh_tail <- function(value,weights,B,seed,draw.width=length(weights)) {
  if (!length(weights) || any(!is.finite(weights) | weights<=0) ||
      !is.finite(value) || value<0) stop("invalid BH reference law")
  if (all(weights==weights[1L]))
    return(list(p=stats::pchisq(value/weights[1L],length(weights),lower.tail=FALSE),
                B=0L,law="scaled chi-squared"))
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope),add=TRUE)
  .np_rng_scope_seed(scope,seed)
  exceed <- 0L
  if (draw.width < length(weights)) stop("invalid BH draw dimension")
  block <- min(64L,floor(2^18/draw.width))
  remaining <- B
  if (block<1L) .np_bho_capacity("BH single reference draw exceeds workspace")
  while (remaining>0L) {
    count <- min(remaining,block)
    draw <- matrix(stats::rchisq(count*draw.width,1L),nrow=draw.width)
    if (draw.width > length(weights)) draw <- draw[seq_along(weights),,drop=FALSE]
    reference <- drop(crossprod(weights,draw))
    if (any(!is.finite(reference))) stop("nonfinite reference statistic")
    exceed <- exceed+sum(reference>=value)
    remaining <- remaining-count
  }
  list(p=(1+exceed)/(B+1),B=B,seed=seed,exceed=exceed,
       resolution=1/(B+1),law="weighted chi-squared, plus-one tail")
}

.np_exog_bh_general <- function(y,z,w,x,control,size,session,draws,seed,operator=FALSE) {
  n <- length(y)
  y <- as.double(y)
  scalar <- function(name,default) {
    v <- control[[name]]
    if (!name %in% names(control)) return(default)
    if (!is.numeric(v) || is.object(v) || length(v)!=1L || !is.null(dim(v)) ||
        !is.finite(v) || v<=0) stop("invalid BH ",name)
    unname(v)
  }
  option <- if ("approximation" %in% names(control)) control[["approximation"]] else "integrated"
  if (!identical(option,"integrated") && !identical(option,"schooling"))
    stop("unknown BH approximation")
  paper <- option=="schooling"
  allowed <- c("approximation",if (paper) "scale" else c("b","h"))
  if (length(setdiff(names(control),allowed))) stop("incompatible BH controls")
  if (!paper && .np_exog_binary(z, w, x) && !any(c("h", "b") %in% names(control)))
    return(.np_exog_contrast(y, z, w, FALSE, NULL, draws, seed, size, session, FALSE))
  unit <- function(a) {
    if (is.factor(a)) return(a)
    a <- as.double(a)
    v <- (a-min(a))/diff(range(a))
    if (any(!is.finite(v)) || length(unique(v))!=length(unique(a)))
      stop("BH scaling lost support")
    v
  }
  z <- lapply(z,unit)
  x <- lapply(x,unit)
  w <- lapply(w,unit)
  dims <- vapply(list(z=z,x=x,w=w),function(v) sum(vapply(v,is.numeric,TRUE)),0L)
  cv <- NULL
  gram <- NULL
  if (paper) {
    if (length(c(z,x,w))!=3L || !all(dims==1L))
      stop("schooling comparison requires scalar numeric z, x and w")
    scale <- scalar("scale",1)
    if (!scale %in% c(.5,.8,1,1.2,1.5)) stop("invalid comparison scale")
    cv <- .np_bh_cv(y,z,x)
    h <- scale*cv$c*n^(-.30)
    b <- cv$c*n^(-1/7)
    order <- 2L
    f <- .np_bh_series(z[[1L]],x[[1L]],w[[1L]],b)
    X <- f$X
    fields <- f[c("Z","first","second")]
  } else {
    d <- unname(dims["z"]+dims["x"])
    order <- 2L*(floor(d/4)+1L)
    rate <- if (d<=3L) .30 else (1/(2*order)+1/d)/2
    if (d==0L && "h" %in% names(control)) stop("no numeric conditioning axis for h")
    if (sum(dims)==0L && "b" %in% names(control)) stop("no numeric axis for b")
    h <- scalar("h",1.25*n^(-rate))
    b <- scalar("b",n^(-1/(4+sum(dims))))
    if (operator)
      return(.np_bho_original(y,z,x,w,b,h,order,dims,draws,seed,size,session))
    fac <- list(z=.np_bh_factor(z,n,b),w=.np_bh_factor(w,n,b),x=.np_bh_factor(x,n,b,TRUE))
    gram <- lapply(fac,function(f) c(profiles=f$profiles,rank=ncol(f$L),
                                      diagonal.check=f$quadrature,residual=f$error))
    X <- fac$x$L
    fields <- list(Z=fac$z$L,W=fac$w$L)
  }
  s <- c(list(y=y,z=z,w=w,x=x,b=b,h=h,order=order,paper=paper),fields)
  ft <- .np_bh_collect(s,size,session)
  if (ft$diagnostics["negative"]>0 || ft$diagnostics["min.ratio"]<1e-4)
    warning("BH signed deleted mass is negative or nearly cancels", call.=FALSE)
  if (ft$diagnostics["max.weight"]>1+sqrt(.Machine$double.eps))
    warning("BH deleted regression uses individual weights exceeding one in magnitude",call.=FALSE)
  score <- crossprod(ft$O*ft$e,X)/sqrt(n)
  value <- sum(score^2)
  if (!is.finite(value) || (value==0 && any(score!=0))) stop("unresolved BH statistic")
  C <- ft$C*ft$e
  energy <- sum(C*C)
  scale2 <- sum((ft$O*diff(range(y)))^2)
  if (!is.finite(energy) || !is.finite(scale2) || energy<=1e-24*scale2)
    stop("unresolved BH score variance")
  control.basis <- if (paper) matrix(1,n,1L) else X
  spec <- .np_bh_spectrum(C,control.basis)
  # Exact diagonal of the corrected row Gram. No n-by-n diagnostic.
  share <- rowSums(C^2)*rowSums(control.basis^2)/(n*spec$trace)
  if (any(!is.finite(share)) || abs(sum(share)-1)>1e-9)
    stop("unresolved BH trace shares")
  if (max(share)>.5)
    warning("One observation contributes over half the BH covariance trace",call.=FALSE)
  tail <- .np_bh_tail(value,spec$values,draws,seed)
  list(statistic=c(BH=value),p.value=tail$p,
       method=paste("Experimental Blundell-Horowitz",option,"test"),
       support=list(diagnostics=ft$diagnostics,numeric.dimensions=dims,
                    max.trace.share=max(share),trace.row=which.max(share),
                    trace.effective.n=1/sum(share^2),
                    numeric="sample range",factors="exact counting measure"),
       rows.by.rank=ft$work,
       calibration=list(approximation=option,h=h,b=b,order=order,cv=cv,gram=gram,
                        spectrum=spec,tail=tail))
}

# Private experiment. The conditional-moment scores retain their original features.
# R = residual under unit kernel penalty and an unpenalized affine trend.
# Q = R^2. Compress ties in orthonormal coordinates, keeping the residual
# contrasts within each group exactly (R and Q act as identity there).
# Only categorical axes consume a bandwidth, in the supplied role order.
# An omitted or all-zero vector uses precisely the previous exact calculation.
.np_exog_lambda <- function(control, key, cols) {
  if (!key %in% names(control)) return(NULL)
  a <- control[[key]]
  selected <- vapply(cols, is.factor, TRUE)
  k <- sum(selected)
  if (!k) stop(sprintf("%s requires a categorical axis", key), call. = FALSE)
  if (!is.numeric(a) || is.object(a) || !is.null(dim(a)) || !is.null(names(a)) ||
      !length(a) %in% c(1L, k) || any(!is.finite(a)) || any(a < 0 | a >= 1))
    stop(sprintf("%s needs an unnamed scalar or %d categorical bandwidths in [0, 1)", key, k),
         call. = FALSE)
  if (!any(a > 0)) return(NULL)
  values <- numeric(length(cols))
  values[selected] <- a
  values
}

# Li-Racine similarity on the declared levels. dlev preserves numeric gaps.
.np_exog_similarity <- function(v, a, index = seq_len(nlevels(v))) {
  if (as.double(length(index))^2 > 2^24) stop("discrete kernel workspace exceeded")
  if (is.ordered(v)) {
    u <- dlev(v)[index]
    return(a^abs(outer(u, u, "-")))
  }
  a + (1-a) * outer(index, index, "==")
}

.np_exog_k2_fit <- function(d, n, lambda = NULL, capacity = stop) {
  numeric.axis <- !vapply(d, is.factor, TRUE)
  dims <- sum(numeric.axis)
  exact <- !numeric.axis
  smooth <- which(lambda > 0)
  exact[smooth] <- FALSE
  strata <- if (!any(exact)) rep.int(1L,n) else .np_exog_codes(d[exact])
  blocks <- split(seq_len(n), strata)
  qvar <- numeric(n)
  tied <- bandwidth <- numeric(length(blocks))
  for (j in seq_along(blocks)) {
    ids <- blocks[[j]]
    m <- length(ids)
    if (m <= dims+1) stop("insufficient observations within an exact profile")
    coords <- lapply(d[numeric.axis], function(x) x[ids])
    # Positive axes remain part of the tie key even in a pooled stratum.
    key <- if (length(smooth)) c(coords, lapply(d[smooth], function(x) x[ids])) else coords
    id <- if (length(key)) .np_exog_codes(key) else rep.int(1L,m)
    at <- which(!duplicated(id))
    f <- as.double(tabulate(id))
    r <- sqrt(f)
    k <- length(f)
    if (as.double(k)^2 > 2^24) capacity("refined kernel workspace exceeded: ",
             "more than 4096 distinct regression profiles in a stratum")
    h <- .5*m^(-1/(6+dims))
    T <- matrix(r,k,1L)
    distance <- matrix(0,k,k)
    for (v in coords) {
      T <- cbind(T,r*(v[at]-mean(v)))
      distance <- distance + outer(v[at],v[at],"-")^2
    }
    if (min(eigen(crossprod(T),symmetric=TRUE,only.values=TRUE)$values) <= m*1e-10)
      stop("insufficient affine rank within a conditioning profile")
    if (!length(smooth)) {
      C <- chol2inv(chol(diag(k)+tcrossprod(r)*exp(-.5*distance/h^2)))
    } else {
      gram <- tcrossprod(r)*exp(-.5*distance/h^2)
      for (j.axis in smooth) {
        v <- d[[j.axis]]
        gram <- gram * .np_exog_similarity(v, lambda[j.axis], as.integer(v[ids[at]]))
      }
      C <- chol2inv(chol(diag(k)+gram))
      gram <- NULL
    }
    CT <- C %*% T
    U <- crossprod(T,CT)
    ev <- eigen(U,symmetric=TRUE,only.values=TRUE)$values
    if (min(ev) <= 1e-10*max(ev)) stop("unresolved affine trend")
    R <- C - CT %*% solve(U,t(CT))
    if (max(abs(R %*% T)/r)>1e-8) stop("affine reproduction failed")
    Q <- crossprod(R)
    # Within-group contrasts contribute 1-1/f to each diagonal of Q'Q.
    qvar[ids] <- (1-1/f+rowSums(Q^2)/f)[id]
    blocks[[j]] <- list(ids=ids,id=id,delta=(Q-diag(k))/tcrossprod(r),unique=k==m)
    bandwidth[j] <- h
    tied[j] <- k
  }
  if (any(!is.finite(qvar)) || min(qvar)<=1e-12)
    stop("insufficient conditional residual support for the refined fit")
  list(blocks=blocks,qvar=qvar,profiles=sum(tied),bandwidth=unname(bandwidth))
}

.np_exog_k2_apply <- function(fit, M) {
  out <- as.matrix(M)
  for (b in fit$blocks) {
    u <- out[b$ids,,drop=FALSE]
    a <- if (b$unique) u else rowsum(u,b$id,reorder=FALSE)
    out[b$ids,] <- u+(b$delta %*% a)[b$id,,drop=FALSE]
  }
  out
}

.np_exog_k2_task <- function(a,rank,state) {
  if (is.list(a$ids)) return(.np_bh_panels(a,rank,state,.np_exog_k2_task))
  if (rank != a$owner) stop("incorrect refined score owner")
  out <- list(ids=a$ids,rank=rank)
  if (a$type=="k2.store") {
    if (isTRUE(a[["staged"]])) {
      state$Z <- state$model
      state$model <- NULL
      return(out)
    }
    if (a$first) state$Z <- vector("list",a$count)
    state$Z[[a$part]] <- a$Z
    if (a$part==a$count) state$Z <- do.call(cbind,state$Z)
  } else if (a$type=="k2.bh") {
    i <- a$ids
    if (length(i)) {
      A <- .np_bh_rows(a$cols,i,a$n,a$b,mass=a[["mass"]])/a$n
      A[cbind(seq_along(i),i)] <- 0
      out$value <- A %*% state$Z
    }
  } else if (a$type=="k2.sy") {
    if (length(a$ids)) out$value <- crossprod(a$weights,a$xi)
  } else stop("unrecognized refined request")
  out
}

.np_exog_k2_sy <- function(y,w,x,fit,v,statistic,B,seed,size,session) {
  n <- length(y)
  features <- c(w,x)
  groups <- .np_exog_codes(features)
  at <- which(!duplicated(groups))
  freq <- tabulate(groups)
  m <- length(at)
  if (as.double(n)*m>2^24) stop("refined marker workspace exceeded: ",
             "n times the number of marker profiles exceeds 2^24")
  H <- vapply(at,function(k) as.double(.np_exog_mark(features,seq_len(n),k)),numeric(n))
  H <- .np_exog_k2_apply(fit,H)/sqrt(n)
  signal <- drop(crossprod(y,H))
  obs <- c(ks=max(abs(signal)),cvm=sum(freq*signal^2)/n)
  if (any(!is.finite(obs)) || (obs[2L]==0 && any(signal!=0)))
    stop("unresolved marker statistic")
  W <- H*sqrt(v)
  energy <- drop((W^2) %*% (freq/n))
  if (!is.finite(sum(energy)) || sum(energy)<=1e-24*diff(range(y))^2)
    stop("unresolved refined marker variance")
  rows <- lapply(seq_len(size),function(k) which((seq_len(n)-1L)%%size==k-1L))
  cap <- .np_exog_chunk()
  cols <- min(m,floor(cap/n))
  width <- min(256L,floor(cap/max(n,as.double(size)*cols)))
  if (cols<1L || width<1L) stop("refined multiplier workspace exceeded")
  rng <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(rng),add=TRUE)
  .np_rng_scope_seed(rng,seed)
  done <- 0
  exceed <- c(ks=0,cvm=0)
  while (done<B) {
    count <- min(width,B-done)
    xi <- matrix(stats::rnorm(n*count),n,count)
    peak <- area <- numeric(count)
    for (first in seq.int(1L,m,by=cols)) {
      j <- first:min(m,first+cols-1L)
      parts <- session$exchange(lapply(seq_len(size),function(k) {
        i <- rows[[k]]
        list(type="k2.sy",owner=k-1L,ids=i,weights=W[i,j,drop=FALSE],xi=xi[i,,drop=FALSE])
      }))
      draws <- Reduce("+",lapply(parts[lengths(rows)>0L],function(a) a$value))
      peak <- pmax(peak,apply(abs(draws),2L,max))
      area <- area+colSums(freq[j]*draws^2)/n
    }
    if (any(!is.finite(c(peak,area)))) stop("nonfinite refined multiplier")
    exceed <- exceed+rowSums(rbind(peak,area)>=obs)
    done <- done+count
  }
  val <- obs[statistic]
  names(val) <- if (statistic=="ks") "KS" else "CvM"
  list(statistic=val,p.value=(1+exceed[[statistic]])/(1+as.double(B)),
       method="Song-Yuan markers with corrected kernel fit (experimental)",
       support=list(markers=m),rows.by.rank=unname(lengths(rows)),energy=energy,
       calibration=list(B=B,seed=seed,observed=obs,both.exceed=exceed,exceed=exceed[[statistic]]))
}

.np_exog_k2_bh <- function(y,z,w,x,fit,v,control,size,session,B,seed,borrow=FALSE,operator=FALSE) {
  n <- length(y)
  axes <- c(z,w,x)
  lambda <- .np_exog_lambda(control, "projection.lambda", axes)
  control[["projection.lambda"]] <- NULL
  if (length(control)) stop("refined BH only takes engine, mean.lambda and projection.lambda")
  b <- n^(-1/(4+sum(vapply(c(z,w,x),is.numeric,TRUE))))
  mz <- mwx <- NULL
  if (length(lambda)) {
    mass <- unname(Map(.np_exog_mass, axes, lambda))
    mz <- mass[seq_along(z)]
    mwx <- mass[length(z)+seq_along(c(w,x))]
  }
  if (operator) {
    ans <- .np_bho_refined(y,z,x,w,b,fit,v,mz,mwx,B,seed,size,session)
    if (length(lambda)) ans$calibration$projection.lambda <- lambda[vapply(axes,is.factor,TRUE)]
    return(ans)
  }
  zf <- .np_bh_factor(z,n,b,mass=mz)
  # X enters the estimated joint density and the test function separately.
  # Keep the latter fixed, just as for the Song-Yuan control markers.
  xf <- .np_bh_factor(x,n,b,TRUE)
  Z <- zf$L
  X <- xf$L
  p <- ncol(Z)
  q <- ncol(X)
  cap <- .np_exog_chunk()
  width <- floor(cap/(as.double(size)*n))
  step <- floor(cap/max(n,p))
  if (step<1L) .np_bho_capacity("refined BH packet exceeds workspace")
  # Replicate only the Z factor, partition all observation rows over ranks.
  # Keep the same spectral stream if only the rank count limits transport.
  if (width<1L) {
    .np_exog_stage(Z,size,session)
    session$exchange(lapply(seq_len(size),function(k)
      list(type="k2.store",owner=k-1L,ids=integer(),staged=TRUE)))
    starts <- integer()
  } else starts <- seq.int(1L,p,by=width)
  for (j in seq_along(starts)) {
    cols <- starts[j]:min(p,starts[j]+width-1L)
    session$exchange(lapply(seq_len(size),function(k)
      list(type="k2.store",owner=k-1L,ids=cols,first=j==1L,part=j,
           count=length(starts),Z=Z[,cols,drop=FALSE])))
  }
  O <- matrix(0,n,p)
  work <- integer(size)
  blocks <- lapply(seq.int(1L,n,by=step),function(i) i:min(n,i+step-1L))
  windows <- .np_bh_windows(blocks,c(w,x),n,p,cap)
  for (batch in windows) for (parts in .np_bh_submit(session,batch,size,
      list(type="k2.bh",cols=c(w,x),n=n,b=b,mass=mwx))) {
    for (k in seq_len(size)) {
      i <- parts[[k]]$ids
      if (length(i)) O[i,] <- parts[[k]]$value
      work[k] <- work[k]+length(i)
    }
  }
  if (sum(work)!=n || any(!is.finite(O))) stop("incomplete refined BH projection")
  m <- as.double(p)*q
  err <- drop(.np_exog_k2_apply(fit,y))
  moment <- crossprod(O*err,X)/sqrt(n)
  T <- sum(moment^2)
  if (!is.finite(T) || (T==0 && any(moment!=0))) stop("unresolved refined BH score")
  if (m<n && n*m<=2^24) {
    P <- O[,rep(seq_len(p),q),drop=FALSE]*X[,rep(seq_len(q),each=p),drop=FALSE]
    H <- .np_exog_k2_apply(fit,P)*sqrt(v)
    S <- crossprod(H)/n
    energy <- rowSums(H^2)/n
  } else {
    if (as.double(n)^2>2^24) .np_bho_capacity("refined BH spectrum exceeds workspace")
    G <- tcrossprod(O)*tcrossprod(X)
    H <- .np_exog_k2_apply(fit,t(.np_exog_k2_apply(fit,G)))
    S <- H*tcrossprod(sqrt(v))/n
    energy <- diag(S)
  }
  trace <- sum(energy)
  if (!is.finite(trace) || trace<=1e-24*diff(range(y))^2) stop("unresolved refined BH variance")
  eigenvalues <- eigen(S,symmetric=TRUE,only.values=TRUE)$values
  cutoff <- 16*.Machine$double.eps*length(eigenvalues)*max(eigenvalues)
  lam <- eigenvalues[eigenvalues>cutoff]
  if (!length(lam) || min(eigenvalues)< -cutoff || abs(sum(lam)/trace-1)>1e-9)
    stop("unresolved refined BH spectrum")
  # For new mixed fits anchor the random panel to the unreduced support.
  # A tiny eigenvalue crossing the numerical cutoff must not reshuffle
  # the high-weight chi-squares in all subsequent simulations.
  if (borrow || length(lambda)) {
    width <- min(n, as.double(zf$profiles)*xf$profiles)
    tail <- .np_bh_tail(T,lam,B,seed,width)
    if (tail$B > 0L) tail$draw.width <- width
  } else tail <- .np_bh_tail(T,lam,B,seed)
  calibration <- list(b=b,spectrum=list(values=lam,rank=length(lam),trace=trace),tail=tail)
  if (length(lambda)) calibration$projection.lambda <- lambda[vapply(axes,is.factor,TRUE)]
  list(statistic=c(BH=T),p.value=tail$p,method="Blundell-Horowitz integrated projection with corrected kernel fit (experimental)",
       rows.by.rank=work,energy=energy,support=list(),
       calibration=calibration)
}

.np_exog_k2 <- function(y,z,w,x,method,statistic,B,seed,control,size,session,operator=FALSE) {
  mean.lambda <- .np_exog_lambda(control, "mean.lambda", c(z, x))
  control[["mean.lambda"]] <- NULL
  if (method=="song-yuan" && length(control))
    stop("refined SY accepts no smoothing controls other than mean.lambda")
  if (is.null(mean.lambda) && .np_exog_binary(z, w, x) &&
      !length(setdiff(names(control), "projection.lambda")) &&
      is.null(.np_exog_lambda(control, "projection.lambda", c(z, w))))
    return(.np_exog_contrast(y, z, w, method == "song-yuan", statistic, B, seed,
                             size, session, TRUE))
  scale <- function(a) {
    if (is.factor(a)) return(a)
    t <- (as.double(a)-min(as.double(a)))/diff(range(as.double(a)))
    if (any(!is.finite(t)) || length(unique(a))!=length(unique(t))) stop("range scaling lost support")
    t
  }
  z <- lapply(z,scale)
  w <- lapply(w,scale)
  x <- lapply(x,scale)
  n <- length(y)
  fit <- if (operator) .np_bho_fit(c(z,x),n,mean.lambda) else
    .np_exog_k2_fit(c(z,x),n,mean.lambda,
      if (method=="song-yuan") stop else .np_bho_capacity)
  y <- as.double(y)-as.double(y[1L])
  if (any(!is.finite(y))) stop("nonfinite refined response range")
  residual <- if (operator) .np_bho_apply(fit,y) else .np_exog_k2_apply(fit,y)
  v <- drop(residual)^2/fit$qvar
  if (any(!is.finite(v))) stop("nonfinite conditional variance")
  ans <- if (method=="song-yuan")
    .np_exog_k2_sy(y,w,x,fit,v,statistic,B,seed,size,session) else
    .np_exog_k2_bh(y,z,w,x,fit,v,control,size,session,B,seed,borrow=length(mean.lambda)>0L,operator=operator)
  share <- ans$energy/sum(ans$energy)
  ans$energy <- NULL
  ans$support <- c(ans$support,list(profiles=fit$profiles,min.row.variance=min(fit$qvar),
      max.trace.share=max(share),trace.row=which.max(share),trace.effective.n=1/sum(share^2)))
  ans$calibration <- c(ans$calibration,list(rule="refined",penalty=1,passes=2L,bandwidth=fit$bandwidth))
  if (length(mean.lambda)) {
    categorical <- vapply(c(z,x), is.factor, TRUE)
    freq <- tabulate(.np_exog_codes(c(z,x)[categorical]))
    ans$calibration$mean.lambda <- mean.lambda[categorical]
    ans$support$min.exact.count <- min(freq)
    ans$support$singleton.profiles <- sum(freq == 1L)
  }
  if (max(share)>.5) warning("A single row contributes over half the refined reference variance",call.=FALSE)
  ans
}
