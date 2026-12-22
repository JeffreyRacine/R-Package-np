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
  for (j in .np_iv_chunks(seq_along(cases), 32L)) {
    scores <- do.call(rbind, .np_iv_ad_panel(o, path, cases[j], targets))
    squares <- squares + rowSums(scores^2)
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
