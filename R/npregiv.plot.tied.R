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
  distinct <- !duplicated(at)
  excess <- n - sum(distinct)
  if (excess == 0L || excess > 32L) return(NULL)
  z <- as.data.frame(s$design$z)[[1L]]
  if (!is.numeric(z) || !is.numeric(as.data.frame(s$design$w)[[1L]]))
    return(NULL)
  order.z <- order(z)
  if (!identical(as.numeric(z[order.z]), as.numeric(at))) return(NULL)
  tracked <- which(!distinct | duplicated(at, fromLast = TRUE))
  if (.np_iv_tied_bytes(n, length(tracked)) > 64 * 1024^2) return(NULL)
  list(n = n, order = order.z, at = at, distinct = distinct, tracked = tracked,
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
    return(list(value=value[plan$order],squares=squares[plan$order],ties=ties))
  }
  targets <- lapply(plan$panels, function(i) {
    rows <- plan$order[i]
    # Direct plot scores use evaluated, not indexed training, actions.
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
  for (j in .np_iv_chunks(seq_along(cases), if (batch) .np_iv_tied_span(plan$n) else 32L)) {
    scores <- if (batch) .np_iv_tied_batch(o,path,cases[j],targets) else
      do.call(rbind, .np_iv_ad_panel(o, path, cases[j], targets))
    for (k in .np_iv_chunks(seq_along(j),32L))
      squares <- squares + rowSums(scores[,k,drop=FALSE]^2)
    ties[, j] <- scores[plan$tracked, , drop = FALSE]
    scores <- NULL
    .np_iv_hat_pulse()
  }
  list(value = value, squares = squares, ties = ties)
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
  result <- .np_iv_tied_scores(s, plan, seq_len(plan$n))
  se <- .np_iv_tied_check(plan, result, displayed)
  process <- list(center = result$value[plan$distinct], rows = matrix(se, ncol = 1L),
                  residual = 1)
  list(value = result$value, distinct = plan$distinct, lookup = plan$lookup,
       limits = .np_plot_structural_gaussian(process, req$alpha, req$band, draws))
}
