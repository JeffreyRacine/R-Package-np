# Finite-support extensions. There is no estimated structural regression.
npexogtest <- function(y, z, w, ..., data = NULL, subset, na.action = stats::na.fail,
                       method, statistic = "cvm", B = 199L, random.seed = 42L) {
  .np_reject_unused_dots(substitute(list(...))[-1L], "npexogtest")
  if (missing(method))
    stop("choose method = 'song-yuan' or 'blundell-horowitz'", call. = FALSE)
  method <- .np_exog_choice(method, c("song-yuan", "blundell-horowitz"), "method")
  sy <- method == "song-yuan"
  if (sy) {
    statistic <- .np_exog_choice(statistic, c("cvm", "ks"), "statistic")
    B <- .np_iv_validate_integer(B, "B", 1L, .Machine$integer.max - 1L)
    random.seed <- .np_iv_validate_integer(random.seed, "random.seed", 0L)
  } else if (!missing(statistic) || !missing(B) || !missing(random.seed)) {
    stop("statistic, B and random.seed apply only to 'song-yuan'", call. = FALSE)
  }
  cl <- match.call()
  omitted <- NULL
  if (inherits(y, "formula")) {
    if (!missing(z) || !missing(w))
      stop("supply z and w only in the formula", call. = FALSE)
    parsed <- .np_iv_parse_formula(y, "npexogtest")
    roles <- parsed$roles
    if (length(roles) != 2L || !is.symbol(y[[2L]]) ||
        !all(vapply(roles, function(x) is.symbol(x$expr), logical(1L))) ||
        length(all.vars(y)) != 3L)
      stop("use three distinct columns in y ~ z | w", call. = FALSE)
    if (!is.null(data) && anyDuplicated(names(data)))
      stop("formula data must have unique column names", call. = FALSE)
    mc <- cl
    if (missing(na.action)) mc$na.action <- quote(stats::na.fail)
    frame <- .np_iv_training_frame(parsed, mc, data, "npexogtest", parent.frame())
    if (!is.null(dim(frame[[1L]])))
      stop("y must be a numeric vector", call. = FALSE)
    y <- stats::model.response(frame)
    z <- .np_iv_role_frame(frame, roles$z, "npexogtest")[[1L]]
    w <- .np_iv_role_frame(frame, roles$w, "npexogtest")[[1L]]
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
  nominal <- function(x) is.factor(x) && !is.ordered(x) && is.null(dim(x)) &&
    length(x) == n && !anyNA(x) && !anyNA(levels(x))
  if (!nominal(z) || !nominal(w) || !nlevels(z) %in% 2:3 || nlevels(w) != 2L)
    stop("supply aligned unordered factors with two or three levels of z and two of w",
         call. = FALSE)
  freq <- table(z, w)
  m <- as.numeric(rowSums(freq))
  if (any(m < 2) || any(colSums(freq) < 2))
    stop("each declared level of z and w needs at least two observations", call. = FALSE)
  # Within a level the deleted-mean residual equals m/(m-1) times the
  # ordinary centered residual. Center on a local value before summation.
  e <- numeric(n)
  for (i in seq_along(m)) {
    ix <- which(as.integer(z) == i)
    v <- as.double(y[ix]) - y[ix[1L]]
    e[ix] <- (v - mean(v)) * (m[i] / (m[i] - 1))
  }
  size <- .np_exog_pool()
  # The second binary marker is the negative of the first after projection.
  # The deletion adjustment applies twice for the multiplier but only once
  # for the density eigenvalue. Global ordering is preserved across ranks.
  idx <- as.integer(z)
  j <- as.numeric(as.integer(w) == 1L)
  prob <- as.numeric(freq[, 1L]) / m
  session <- .np_exog_session(size)
  on.exit(session$end(), add = TRUE)
  computed <- .np_exog_rows(e, j, prob[idx], if (sy) m[idx] / (m[idx] - 1)
                            else rep(1, n), size, session)
  score <- computed$score
  total <- computed$total
  signal <- total / sqrt(n)
  if (!is.finite(signal) || any(!is.finite(score)) || !is.finite(signal^2) ||
      (total != 0 && signal^2 == 0))
    stop("unresolved residual moment", call. = FALSE)
  v <- sum(score^2)
  scale2 <- diff(range(as.double(y)))^2
  if (!is.finite(scale2) || !is.finite(v) || n * v <= 1e-24 * scale2)
    stop("unresolved conditional score variance", call. = FALSE)
  if (sy) {
    res <- .np_exog_draws(score, signal, B, random.seed, size, session)
    value <- if (statistic == "cvm") c(CvM = signal^2) else c(KS = abs(signal))
    p <- (1 + res$exceed) / (1 + B)
    label <- "Song-Yuan finite-table extension"
    calibration <- list(B = B, seed = random.seed, exceed = res$exceed,
                        variance = v / n, multipliers.by.rank = res$allocation)
  } else {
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
        abs(p - check) >= 1e-6 || abs(p - .05) <= 1e-6)
      stop("unresolved density tail at the 5% reference", call. = FALSE)
    label <- "Blundell-Horowitz finite-table extension"
    calibration <- list(eigenvalue = lambda, tail.check = check)
  }
  structure(list(statistic = value, p.value = p, method = label, call = cl,
                 data.name = paste(n, "observations, exact nominal cells"),
                 implication = "E[Y - E(Y | Z) | W] = 0",
                 caveat = "Requires valid instruments. Nonrejection cannot establish exogeneity.",
                 n = n, retained = ids, na.action = omitted, counts = freq,
                 sample.rank = qr(unclass(freq) / n)$rank,
                 support = .np_exog_support(freq, score, v, sy),
                 rows.by.rank = computed$work,
                 calibration = calibration), class = "htest")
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
.np_exog_support <- function(freq, score, v, sy = FALSE) {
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
  adjust <- if (sy) (a + b) / (a + b - 1) else 1
  bound <- sum((a + b)^2 / (adjust^2 * (b^2 / a + a^2 / b)))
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
      stop("invalid exogeneity packet size")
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
