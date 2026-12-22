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
  # Budget panel comparisons, donor blocks, cached small actions and
  # retained repetitions before constructing any operator.
  bytes <- 8 * as.double(n) * (5 * 512 + 6 * 32 + 6 * length(tracked)) +
    8 * 32768 * 8
  if (bytes > 64 * 1024^2) return(NULL)
  list(n = n, order = order.z, at = at, distinct = distinct, tracked = tracked,
       lookup = match(at, at[distinct]), first = match(at, at),
       panels = .np_iv_chunks(seq_len(n), 512L))
}

# Stream the original tiles once for several 32-donor right sides.
# Keep the BLAS dimensions of each product, including the short tail.
.np_iv_tied_apply <- function(H,du,donors,u) {
  columns <- matrix(0,H$m,length(donors))
  parts <- lapply(du,function(x) matrix(0,H$m,ncol(x)))
  for (i in .np_iv_chunks(seq_len(H$m),.np_iv_mf_width(H$n))) {
    rows <- H$rows(i)
    columns[i,] <- rows[,donors,drop=FALSE]
    for (k in seq_along(du)) parts[[k]][i,] <- rows %*% du[[k]]
  }
  H$panel(donors,columns)(u)+do.call(cbind,parts)
}

.np_iv_tied_batch <- function(o,path,donors,targets) {
  du <- lapply(.np_iv_chunks(donors,32L),function(j) {
    a <- .np_iv_ad_panel(o,path,j,terminal=TRUE)
    .np_iv_hat_pulse()
    a
  })
  u <- drop(path$states[[1L]]$u)
  parent <- drop(path$inputs$parent)
  block <- lapply(targets,function(e) {
    d <- .np_iv_tied_apply(e$C,du,donors,u)
    d+e$P$panel(donors)(parent)
  })
  do.call(rbind,block)
}

.np_iv_tied_scores <- function(s, plan, cases) {
  o <- .np_iv_ad_build(s)
  path <- .np_iv_ad_selected(s, o)
  targets <- lapply(plan$panels, function(i) {
    rows <- plan$order[i]
    # Direct plot scores use evaluated, not indexed training, actions.
    points <- if (o$d) as.data.frame(plan$at[i]) else o$z[rows, , drop = FALSE]
    .np_iv_ad_target(o, points, as.integer(o$d), !o$d, rows)
  })
  value <- unlist(lapply(targets, function(e)
    as.numeric(.np_iv_ad_evaluate(o, path$inputs, path$states[[1L]]$u, e))),
    use.names = FALSE)
  if (length(cases)>32L)
    targets <- lapply(targets,.np_iv_ad_bind_output,path=path)
  squares <- numeric(plan$n)
  ties <- matrix(0, length(plan$tracked), length(cases))
  # Only raw evaluated output actions are interchangeable here. Preserve
  # projected, repeated-site, fixed and nested stages on their own paths.
  batch <- length(cases)>32L && o$matched && !o$nested && is.null(o$fixed) &&
    !path$tk && length(path$param)==1L && is.null(path$fast) &&
    all(vapply(targets,function(e)
      !is.null(e$P$bind) && !is.null(e$C$bind) &&
      is.null(e$C$L) && is.null(e$C$sites),logical(1)))
  if (batch) path$fast <- .np_iv_ad_single_bank(o,path,cases,TRUE)
  for (j in .np_iv_chunks(seq_along(cases), if (batch) 128L else 32L)) {
    scores <- if (batch) .np_iv_tied_batch(o,path,cases[j],targets) else
      do.call(rbind, .np_iv_ad_panel(o, path, cases[j], targets))
    for (k in .np_iv_chunks(seq_along(j),32L))
      squares <- squares + rowSums(scores[,k,drop=FALSE]^2)
    ties[, j] <- scores[plan$tracked, , drop = FALSE]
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
