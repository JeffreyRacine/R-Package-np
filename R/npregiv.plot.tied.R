# Marginal training grids with a few repeated coordinates. Each donor
# follows the selected path just once. Keep the original output actions
# and enough complete rows to make the literal panel-wise tie decision.
.np_iv_tied_plan <- function(s, at, direct, gradient) {
  n <- length(at)
  if (n <= 512L || n > 2048L || n != length(s$response) ||
      !identical(direct, gradient) ||
      !identical(s[["selection"]][["method"]], "landweber-fridman") ||
      !is.null(s[["finite"]]) || !is.null(s[["regression.stages"]]) ||
      !is.null(s$grid$zeval) || !is.null(s$grid$xeval) ||
      !is.null(s$design$x) || NCOL(s$design$z) != 1L ||
      NCOL(s$design$w) != 1L || !is.numeric(at) || any(!is.finite(at)))
    return(NULL)
  # A single-site last panel uses mpi.apply's random scatter tag in
  # the original calculation. Leave its dispatch and caller RNG intact.
  if (n %% 512L == 1L) return(NULL)
  distinct <- !duplicated(at)
  excess <- n - sum(distinct)
  if (excess == 0L || excess > 32L) return(NULL)
  z <- as.data.frame(s$design$z)[[1L]]
  if (!is.numeric(z) || !is.numeric(as.data.frame(s$design$w)[[1L]]))
    return(NULL)
  # The shared scheduler assigns work to the coordinator only when
  # tasks outnumber workers. Keep the panel schedule if whole donor
  # blocks cannot give each rank a useful task.
  if (.npRmpi_bootstrap_worker_count(comm = 1L) >= ceiling(n / 32))
    return(NULL)
  order.z <- order(z)
  if (!identical(as.numeric(z[order.z]), as.numeric(at))) return(NULL)
  tracked <- which(!distinct | duplicated(at, fromLast = TRUE))
  if (.np_iv_tied_bytes(n, length(tracked)) > 64 * 1024^2) return(NULL)
  list(n = n, direct = direct, order = order.z, at = at, distinct = distinct, tracked = tracked,
       lookup = match(at, at[distinct]), first = match(at, at),
       panels = .np_iv_chunks(seq_len(n), 512L))
}

# Account for the principal display arrays before any operator is built.
# Include the full bank allowance even when it will not be used. This is
# separate from the underlying fit, allocator overhead and per-rank RSS.
.np_iv_tied_width <- function() 128L
# Never pool an entire training matrix. The width is independent of the
# number of local donors. Blocks of 32 remain the arithmetic unit.
.np_iv_tied_span <- function(n) {
  width <- .np_iv_tied_width()
  width * if (n>=1024L) 4L else 2L
}

# For a rank's partial donor assignment, minimize the largest group
# while preserving the number of sweeps and the original 32-case units.
.np_iv_tied_rank_span <- function(n, local) {
  cap <- .np_iv_tied_span(n)
  if (local >= n || local <= cap) return(cap)
  blocks <- ceiling(local / 32)
  groups <- ceiling(local / cap)
  as.integer(32 * ceiling(blocks / groups))
}

.np_iv_tied_bytes <- function(n, tracked) {
  n <- as.double(n)
  # The earlier check reserve is retained. Tie checking and scoring
  # are disjoint: the score workspace dies before checking starts.
  common <- n * (6 * 32 + 6 * tracked + 4) + 8 * 32768
  check <- n * 5 * 512 + (2 * n + 12 * 512) * .np_iv_tied_width()
  # Terminal differentials, scores and an assembly reserve. The training
  # columns have already been released when output evaluation begins.
  scores <- (3 * n + 12 * 512) * .np_iv_tied_span(n)
  8 * (common + max(check,scores) + .np_iv_ad_bank_limit())
}

# Stream the original tiles once for several 32-donor right sides.
# Keep the BLAS dimensions of each product, including the short tail.
.np_iv_tied_apply <- function(H,du,donors,u) {
  columns <- matrix(0,H$m,length(donors))
  product <- matrix(0,H$m,length(donors))
  ends <- cumsum(vapply(du,ncol,integer(1)))
  starts <- c(1L,ends[-length(ends)]+1L)
  for (i in .np_iv_chunks(seq_len(H$m),.np_iv_mf_width(H$n))) {
    rows <- H$rows(i)
    columns[i,] <- rows[,donors,drop=FALSE]
    for (k in seq_along(du))
      product[i,starts[k]:ends[k]] <- rows %*% du[[k]]
  }
  H$panel(donors,columns=columns)(u)+product
}

.np_iv_tied_terminal <- function(o,path,donors) {
  # The raw marginal kernel returns all donors on each row visit. The
  # reverse action is fixed, even though the vector acted on changes.
  # Keep its requested columns for this batch only. Projected columns
  # still use their own 32-column products and the original certificate.
  if (o$d && length(donors)>32L &&
      (is.null(o$C$L) || o$C$error>1e-14*o$C$size)) {
    columns <- .np_iv_ad_columns(o$C,donors)
    marginal <- o$C$panel
    o$C$panel <- function(cases)
      marginal(cases,columns=columns[,match(cases,donors),drop=FALSE])
  }
  lapply(.np_iv_chunks(donors,32L),function(j) {
    a <- .np_iv_ad_panel(o,path,j,terminal=TRUE)
    .np_iv_hat_pulse()
    a
  })
}

.np_iv_tied_batch <- function(o,path,donors,targets) {
  du <- .np_iv_tied_terminal(o,path,donors)
  u <- drop(path$states[[1L]]$u)
  parent <- drop(path$inputs$parent)
  # Fill consecutive evaluated rows directly. Do not hold a second
  # list of all score panels while assembling the final donor block.
  scores <- matrix(0,o$n,length(donors))
  start <- 1L
  for (e in targets) {
    d <- .np_iv_tied_apply(e$C,du,donors,u)
    last <- start+nrow(d)-1L
    scores[start:last,] <- d+e$P$panel(donors)(parent)
    start <- last+1L
  }
  scores
}

.np_iv_tied_scores <- function(s, plan, cases) {
  o <- .np_iv_ad_build(s)
  path <- .np_iv_ad_selected(s, o)
  # A marginal level plot only permutes the training sites. Use the
  # selected training action once per donor block, then apply the
  # permutation. Keep every repeated case row for the equality test.
  if (!o$d && o$matched && !o$nested && is.null(o$fixed) && !path$tk &&
      !is.null(o$A$bank) && !is.null(o$C$bank) &&
      o$A$terms>1L && o$C$terms>1L) {
    e <- .np_iv_ad_target(o,o$z,0L,TRUE)
    value <- drop(.np_iv_ad_evaluate(o,path$inputs,path$states[[1L]]$u,e))
    blocks <- .np_iv_ad_blocks(o,path,list(e),cases)
    squares <- numeric(plan$n)
    ties <- matrix(0,length(plan$tracked),length(cases))
    for (j in .np_iv_chunks(seq_along(cases),32L)) {
      scores <- blocks(cases[j])[[1L]]
      squares <- squares + rowSums(scores^2)
      ties[,j] <- scores[plan$order[plan$tracked],,drop=FALSE]
      .np_iv_hat_pulse()
    }
    return(list(value=value[plan$order],squares=squares[plan$order],ties=ties,
                operator=.np_iv_tied_signature(o,path)))
  }
  targets <- lapply(plan$panels, function(i) {
    rows <- plan$order[i]
    # The direct MPI scorer requests evaluated slope actions.
    points <- if (o$d) as.data.frame(plan$at[i]) else o$z[rows, , drop = FALSE]
    .np_iv_ad_target(o, points, as.integer(o$d), !o$d, rows)
  })
  value <- unlist(lapply(targets, function(e)
    as.numeric(.np_iv_ad_evaluate(o, path$inputs, path$states[[1L]]$u, e))),
    use.names = FALSE)
  # Fixed output products can also serve the ordinary 32-donor recurrence.
  # Binding leaves the pilot, ridge and case derivatives at their own stages.
  if (length(cases)>32L)
    targets <- lapply(targets,.np_iv_ad_bind_output,path=path)
  squares <- numeric(plan$n)
  ties <- matrix(0, length(plan$tracked), length(cases))
  # Sharing output rows is independent of banking the training recurrence.
  # Only batch raw evaluated actions for the matched, non-nested case.
  batch <- length(cases)>32L && o$matched && !o$nested && is.null(o$fixed) &&
    !path$tk && length(path$param)==1L && is.null(path$fast) &&
    all(vapply(targets,function(e)
      !is.null(e$P$bind) && !is.null(e$C$bind) &&
      is.null(e$C$L) && is.null(e$C$sites),logical(1)))
  if (batch) path$fast <- .np_iv_ad_single_bank(o,path,cases,TRUE)
  width <- if (batch) .np_iv_tied_rank_span(plan$n, length(cases)) else 32L
  for (j in .np_iv_chunks(seq_along(cases), width)) {
    scores <- if (batch) .np_iv_tied_batch(o,path,cases[j],targets) else
      do.call(rbind, .np_iv_ad_panel(o, path, cases[j], targets))
    for (k in .np_iv_chunks(seq_along(j),32L))
      squares <- squares + rowSums(scores[,k,drop=FALSE]^2)
    ties[, j] <- scores[plan$tracked, , drop = FALSE]
    scores <- NULL
    .np_iv_hat_pulse()
  }
  list(value = value, squares = squares, ties = ties,
       operator = .np_iv_tied_signature(o, path))
}

.np_iv_tied_check <- function(plan, result, displayed) {
  se <- sqrt(result$squares)
  for (i in plan$panels) {
    if (!.np_iv_if_match(result$value[i], displayed[i]))
      stop("The influence calculation could not reproduce this displayed IV target", call. = FALSE)
    repeat.row <- !plan$distinct[i]
    if (any(repeat.row)) {
      # Equal entries drop out of all.equal.numeric (countEQ = FALSE).
      # Preserve dimensions, donor order, and every non-self comparison,
      # including a first occurrence in a preceding panel.
      actual <- original <- matrix(0, length(i), plan$n)
      rows <- i[repeat.row]
      actual[repeat.row, ] <- result$ties[match(rows, plan$tracked), , drop = FALSE]
      original[repeat.row, ] <- result$ties[match(plan$first[rows], plan$tracked), , drop = FALSE]
      if (!isTRUE(all.equal(actual, original, tolerance = 1e-10)))
        stop("The same IV plot coordinate has distinct case contributions", call. = FALSE)
    }
    first <- i[!repeat.row]
    if (any(!is.finite(se[first])) || any(se[first] <= 0))
      stop("structural plot covariance requires positive residual variation", call. = FALSE)
  }
  se[plan$distinct]
}

.np_iv_tied_grid <- function(s, plan, displayed, req, draws) {
  result <- .np_iv_tied_parallel(s, plan)
  se <- .np_iv_tied_check(plan, result, displayed)
  # The direct MPI owner verifies the recomputed target, then reports
  # the original display values verbatim.
  if (plan$direct) result$value <- displayed
  process <- list(center = result$value[plan$distinct], rows = matrix(se, ncol = 1L),
                  residual = 1)
  list(value = result$value, distinct = plan$distinct, lookup = plan$lookup,
       limits = .np_plot_structural_gaussian(process, req$alpha, req$band, draws))
}

# A complete row can be evaluated on a single rank even when different
# machines or matrix products round differently. Sharing its donors needs
# a common numerical environment. Test that before any score calculation.
.np_iv_tied_environment <- function() {
  list(host = Sys.info()[c("nodename", "machine", "release")],
       version = R.version.string, blas = extSoftVersion()["BLAS"],
       product = getOption("matprod"),
       threads = Sys.getenv(c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                              "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS")))
}

.np_iv_tied_probe <- function(task, reference) {
  key <- .np_iv_tied_environment()
  matrix(c(mpi.comm.rank(1L), as.integer(identical(key, reference))), nrow = 1L)
}

.np_iv_tied_compatible <- function() {
  workers <- .npRmpi_bootstrap_worker_count(comm = 1L)
  if (!workers) return(TRUE)
  label <- "Checking IV plot arithmetic"
  ranks <- workers + 1L
  .npRmpi_bootstrap_fanout_enabled(B = ranks, chunk.size = 1L, what = label)
  reference <- .np_iv_tied_environment()
  if (!isTRUE(nzchar(reference$host[["nodename"]], keepNA = TRUE))) return(FALSE)
  tasks <- .npRmpi_bootstrap_chunk_tasks(ranks, 1L, with.seeds = FALSE)
  status <- .npRmpi_bootstrap_run_fanout(tasks, .np_iv_tied_probe,
    ncol.out = 2L, what = label, progress.label = label, progress.unit = "rank",
    profile.where = "mpi.applyLB:iv-plot-arithmetic", reference = reference)
  if (nrow(status) != ranks || !all(status[, 1L] == seq_len(ranks) - 1L))
    stop("Incomplete IV plot rank check", call. = FALSE)
  all(status[, 2L] == 1)
}

# A rank owns consecutive whole donor blocks. The final, shorter block
# remains last. No operator closures are copied between processes.
.np_iv_tied_partition <- function(n, ranks) {
  blocks <- ceiling(n / 32)
  count <- min(blocks, ranks)
  sizes <- blocks %/% count + (seq_len(count) <= blocks %% count)
  last <- cumsum(sizes)
  lapply(seq_along(last), function(j)
    seq.int(as.integer((last[j] - sizes[j]) * 32L + 1L), as.integer(min(n, last[j] * 32L))))
}

.np_iv_tied_signature <- function(o, path) {
  probe <- sin(seq_len(o$n))
  stage <- function(h) {
    if (is.null(h)) return(NULL)
    basis <- if (!is.null(h$Q)) list(ncol(h$Q), colSums(h$Q * probe),
                                      colSums(h$L * probe), h$size, h$error,
                                      h$error <= 1e-14 * h$size)
    list(basis, drop(.np_iv_ad_action(h, probe)))
  }
  list(path$param, path$step, path$states[[1L]]$q, path$states[[1L]]$u,
       stage(o$A), stage(o$S), stage(o$C), stage(o$P),
       if (o$d) stage(o$AJ), o$joint$error)
}

.np_iv_tied_chunk <- function(task, s, plan, parts) {
  previous <- options(npRmpi.autodispatch.context = TRUE)
  on.exit(options(previous), add = TRUE)
  i <- parts[[task$start]]
  .np_plot_with_local_compiled_eval({
    result <- .np_iv_tied_scores(s, plan, i)
    structure(matrix(result$squares, nrow = 1L), cases = i,
              ties = result$ties, primal = result$value, operator = result$operator)
  })
}

.np_iv_tied_collect <- function(out, parts, tasks) {
  get.field <- function(key) lapply(parts, attr, which = key, exact = TRUE)
  cases <- get.field("cases")
  values <- get.field("primal")
  signature <- get.field("operator")
  n <- ncol(out)
  if (!identical(unlist(cases, use.names = FALSE), seq_len(n)))
    stop("Incomplete IV donor partition", call. = FALSE)
  same <- function(x) all(vapply(x, identical, logical(1L), x[[1L]]))
  if (is.null(signature[[1L]]) || !same(signature) || !same(values))
    stop("The IV plot operators disagree across ranks", call. = FALSE)
  list(value = values[[1L]], squares = colSums(out),
       ties = do.call(cbind, get.field("ties")))
}

.np_iv_tied_parallel <- function(s, plan) {
  parts <- .np_iv_tied_partition(plan$n, .npRmpi_bootstrap_worker_count(comm = 1L) + 1L)
  label <- if (plan$direct) "Evaluating direct IV case contributions" else
    "Evaluating IV case contributions"
  .npRmpi_bootstrap_fanout_enabled(n = plan$n, B = length(parts), chunk.size = 1L, what = label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(length(parts), 1L, with.seeds = FALSE)
  .npRmpi_bootstrap_run_fanout(tasks, .np_iv_tied_chunk, ncol.out = plan$n,
    what = label, progress.label = label, progress.unit = "block",
    profile.where = if (plan$direct) "mpi.applyLB:direct-iv-case-scores" else
      "mpi.applyLB:iv-case-scores",
    metadata.reducer = .np_iv_tied_collect,
    s = s, plan = plan, parts = parts)
}
