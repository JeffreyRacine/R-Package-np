# Negative row indices encode one omitted observation per refit. Keeping
# only those indices avoids building a square leave-one-out index array.
.np_plot_structural_sampler <- function(n, B, law, block) {
  if (identical(law, "delete-one"))
    return(function(first, last) matrix(-seq.int(first, last), nrow = 1L))
  .np_block_indices_drawer(n, B, if (law == "inid") 1L else block,
                           if (law == "geom") "geom" else "fixed")
}

.np_plot_structural_refit_draws <- function(n, count, B, law, block, refit, context, label) {
  sample.rows <- .np_plot_structural_sampler(n, B, law, block)
  size <- min(16L, .np_wild_chunk_size(n, B))
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = size, what = label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, size, with.seeds = FALSE)
  if (law != "delete-one")
    tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
      invisible(sample.rows(task$start, task$start + task$bsz - 1L)),
      normal.draws = identical(law, "geom") && block > 1L)
  worker <- function(task, n, refit, context, B, law, block) {
    # The task owns its native calls, including on a participating coordinator.
    # The compiled guard below confines them to this process.
    previous <- options(npRmpi.autodispatch.context = TRUE)
    on.exit(options(previous), add = TRUE)
    if (law != "delete-one") .npRmpi_bootstrap_use_task_rng(task)
    draw <- .np_plot_structural_sampler(n, B, law, block)
    ii <- draw(task$start, task$start + task$bsz - 1L)
    .np_plot_with_local_compiled_eval(
      do.call(refit, c(context, list(indices = ii, first = task$start))))
  }
  .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out = count, what = label,
    profile.where = "mpi.applyLB:structural-refit", progress.label = label,
    n = n, refit = refit, context = context, B = B, law = law, block = block)
}

# At fixed fitted tuning, refit both parts of P_e y + H_e (y - P_t y)
# on the sampled rows. Both terms see identical donor multiplicities.
.np_plot_structural_pairs_value <- function(s, ii) {
  x <- s$x[ii, , drop = FALSE]
  z <- s$z[ii, , drop = FALSE]
  y <- s$y[ii]
  n <- length(ii)
  m <- nrow(s$ez)
  smooth <- inherits(s$bws, "scbandwidth")
  if (smooth && is.null(s$bws[["zdati"]])) {
    pilot <- .np_regression_direct(s$pilot[[1L]], x, y, rbind(x, s$ex))$mean
    fit <- .np_scoef_fit_internal(bws = s$bws, txdat = x, tydat = y - pilot[seq_len(n)],
                                  exdat = s$ex, se = FALSE, iterate = FALSE)
    return(pilot[n + seq_len(m)] + fit$mean)
  }
  if (smooth) {
    trained <- numeric(n)
    prediction <- numeric(m)
  } else {
    X <- toMatrix(x)
    rhs <- cbind(y, X)
    means <- matrix(0, n + m, ncol(rhs))
  }
  groups <- split(seq_along(ii), factor(s$group[ii], levels = seq_along(s$pilot)))
  .np_plot_structural_check_slopes(x, z[s$continuous], groups, common = !smooth,
                                   degree = s$pilot[[1L]][["degree"]])
  for (j in seq_along(s$pilot)) {
    donors <- groups[[j]]
    at <- which(s$target == j)
    tz <- z[donors, s$continuous, drop = FALSE]
    ez <- rbind(tz, s$ez[at, s$continuous, drop = FALSE])
    k <- seq_along(donors)
    if (smooth) {
      tx <- x[donors, , drop = FALSE]
      p <- .np_scoef_fit_internal(bws = s$pilot[[j]], txdat = tx, tzdat = tz, tydat = y[donors],
        exdat = rbind(tx, s$ex[at, , drop = FALSE]), ezdat = ez,
        betas = !is.null(s$component), se = FALSE, iterate = FALSE)
      trained[donors] <- p$mean[k]
      v <- if (is.null(s$component)) p$mean else p$beta[, s$component + 1L]
      prediction[at] <- v[length(k) + seq_along(at)]
    } else {
      # The same scalar pilot smooths all partialling-out columns.
      pilot <- s$pilot[[j]]
      means[c(donors, n + at), ] <- .npreghat_exact_lp_apply_from_regression_core(
        pilot, txdat = tz, exdat = ez, y = rhs[donors, , drop = FALSE],
        basis = pilot[["basis"]], degree = pilot[["degree"]],
        bernstein.basis = pilot[["bernstein.basis"]])
    }
  }
  if (smooth) {
    fit <- .np_scoef_fit_internal(bws = s$bws, txdat = x, tzdat = z, tydat = y - trained,
      exdat = s$ex, ezdat = s$ez, betas = !is.null(s$component), se = FALSE, iterate = FALSE)
    return(prediction + if (is.null(s$component)) fit$mean else fit$beta[, s$component + 1L])
  }
  t <- seq_len(n)
  e <- n + seq_len(m)
  sx <- means[t, -1L, drop = FALSE]
  residual <- X - sx
  q <- .np_plot_structural_profile_qr(X, sx)
  slope <- drop(qr.coef(q, y - means[t, 1L]))
  remainder <- y - means[t, 1L] - drop(residual %*% slope)
  if (inherits(s$bws, "pljointbandwidth")) {
    # A draw owns all its folds. Calling the public MPI fit here would
    # launch a second collective inside a worker. Use the same certified
    # deleted-row evaluator locally, and predict only requested coordinates.
    d <- .np_pljoint_data(x, remainder, z)
    b <- .np_pljoint_refit_bandwidth(s$bws, d)
    rhs <- .np_pljoint_rhs(d)
    rows <- function(sm) .np_pljoint_apply(sm, d$z, rhs, folds = seq_len(n))
    profile <- .np_pljoint_evaluator(d, rhs, rows)(b$smoother, final = TRUE)
    beta <- profile$beta
    if (isTRUE(profile$diagnostics$saturated) ||
        profile$diagnostics$rank.without.ridge < length(beta) ||
        profile$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
      stop("joint pairs refit requires identified slopes and residual information", call. = FALSE)
    if (!s$slopes) fit <- .np_pljoint_predict(b, d, beta, s$ex, s$ez)
  } else {
    fit <- .np_plot_plreg_local_fit(s$bws, x, remainder, z, s$ex, s$ez, se = FALSE,
                                    structural = TRUE, local.payload = TRUE)
    beta <- fit$xcoef
  }
  if (s$slopes) return(slope + as.double(beta))
  ex <- toMatrix(adjustLevels(s$ex, untangle(x)))
  means[e, 1L] + drop((ex - means[e, -1L, drop = FALSE]) %*% slope) + fit$mean
}

.np_plot_structural_pairs_chunk <- function(s, indices, first) {
  out <- matrix(0, ncol(indices), nrow(s$ez))
  for (j in seq_len(ncol(indices))) {
    v <- tryCatch(.np_plot_structural_pairs_value(s, indices[, j]), error = function(e)
      stop(sprintf("structural pairs refit failed at draw %d: %s", first+j-1L,
                   conditionMessage(e)), call. = FALSE))
    if (length(v) != ncol(out) || any(!is.finite(v)))
      stop(sprintf("invalid structural pairs refit at draw %d", first+j-1L), call. = FALSE)
    out[j, ] <- v
  }
  out
}
