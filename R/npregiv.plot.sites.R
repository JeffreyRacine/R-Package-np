# A displayed slice has one fixed profile, including any exogenous
# coordinates. Keep columns typed and in display order on every refit.
.np_iv_display_sites <- function(site, rows) {
  if (is.null(site)) return(NULL)
  j <- site$variable
  axis <- if (j <= ncol(site$z)) site$z[[j]] else site$x[[j-ncol(site$z)]]
  i <- order(axis)[rows]
  list(zeval = site$z[i,,drop=FALSE],
       xeval = if (!is.null(site$x)) site$x[i,,drop=FALSE], partial = site$partial)
}

.np_iv_difference_step <- function(s, at, gradient) {
  if (!gradient || s$family != "npregiv" || NCOL(s$design$z) != 1L ||
      !is.null(s$design$x) || !is.numeric(as.data.frame(s$design$z)[[1L]]))
    stop("A differentiated IV slope requires gradients=TRUE and one continuous structural predictor without X.",
         call. = FALSE)
  step <- .001 * .np_iv_plot_dictionary_spec(as.data.frame(s$design$z), numeric())[[1L]]$scale
  if (any(at + step <= at - step))
    stop("The IV slope step cannot distinguish the requested coordinates.", call. = FALSE)
  step
}

.np_iv_difference <- function(values, step) {
  i <- seq_len(NROW(values) %/% 2L)
  if (is.matrix(values))
    (values[i + length(i),,drop=FALSE] - values[i,,drop=FALSE]) / (2 * step)
  else (values[i + length(i)] - values[i]) / (2 * step)
}

# The direct conditional estimator has its own anchor and slope space.
# Reuse the case differential of the selected fit. Skip the score pass
# entirely for an ordinary refit or when only the center is requested.
.np_iv_x_plot <- function(s, sites, gradient, cases = NULL) {
  o <- .np_iv_x_build(s)
  u <- .np_iv_x_state(o, s$selection, s$selection$value, s$response)
  ext <- .np_iv_x_eval(s, o, .np_iv_x_frame(s, sites$zeval, sites$xeval))
  value <- if (gradient) drop(ext$D %*% u$theta) else
    drop(.np_iv_ad_action(ext$T, u$y) + ext$N %*% u$theta)
  if (is.null(cases)) return(value)
  scores <- matrix(0, length(value), length(cases))
  dual <- .np_iv_x_dual(o,u)
  width <- max(1L,min(64L,floor(1048576/((o$n+length(value))*ncol(o$B)))))
  for (i in .np_iv_chunks(seq_along(cases),width)) {
    panel <- .np_iv_x_panel(o,u,cases[i],if (!gradient) ext,dual)
    for (j in seq_along(i)) {
      d <- panel(j)
      q <- .np_iv_x_score(o,s$selection,list(u),d)
      scores[,i[j]] <- if (gradient) ext$D %*% q else
        d$dye + d$Ne %*% u$theta + ext$N %*% q
    }
    .np_iv_hat_pulse()
  }
  if (any(!is.finite(scores))) stop("Nonfinite conditional IV case derivative",call.=FALSE)
  list(value=value,scores=scores)
}

.np_iv_x_plot_task <- function(task, s, sites, gradient, expected) {
  previous <- options(npRmpi.autodispatch.context=TRUE)
  on.exit(options(previous), add=TRUE)
  .np_plot_with_local_compiled_eval({
    cases <- seq.int(task$start, length.out=task$bsz)
    part <- .np_iv_x_plot(s, sites, gradient, cases)
    if (!.np_iv_if_match(part$value, expected))
      stop("Conditional IV case contributions could not reproduce the plotted values")
    t(part$scores)
  })
}

.np_iv_x_plot_scores <- function(s, sites, gradient, expected) {
  n <- length(s$response)
  ranks <- .npRmpi_bootstrap_worker_count(comm=1L)+1L
  width <- max(1L,as.integer(ceiling(n/ranks)))
  label <- "Evaluating conditional IV case contributions"
  .npRmpi_bootstrap_fanout_enabled(n=n,B=n,chunk.size=width,what=label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(n,width,with.seeds=FALSE)
  rows <- .np_plot_structural_same_draws(.npRmpi_bootstrap_run_fanout(
    tasks,.np_iv_x_plot_task,ncol.out=length(expected),what=label,progress.label=label,
    profile.where="mpi.applyLB:iv-conditional-scores",s=s,sites=sites,gradient=gradient,
    expected=expected,progress.unit="case"))
  list(value=expected,scores=t(rows))
}

# Keep the automatic top legends clear of the highest cap or boundary.
# Explicit limits and user-positioned legends belong to the caller.
.np_iv_legend_limits <- function(display, limits, rows) {
  style <- display$graphics
  if (!isTRUE(display[["legend"]]) || "ylim" %in% names(style) ||
      any(grepl("y", style[["log"]], fixed = TRUE))) return(display)
  upper <- limits[2L] + diff(limits) * (0.06 * rows)
  if (is.finite(upper) && upper > limits[2L]) {
    limits[2L] <- upper
    display$graphics_defaults$ylim <- display$graphics$ylim <- limits
  }
  display
}

.np_iv_factor_room <- function(display, panel) {
  limits <- .np_plot_data_limits(c(panel$values$estimate, panel$intervals$lower,
                                   panel$intervals$upper))
  .np_iv_legend_limits(display, limits, 1L + length(unique(panel$intervals$band)))
}
