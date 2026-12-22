# Large raw IV grids. Keep each case contribution only until its row norm
# and (when requested) its contribution to the common draw maxima are known.
.np_iv_grid_limits <- function(at, n, panel, alpha, band, draws, seed) {
  distinct <- !duplicated(at)
  g <- sum(distinct)
  lookup <- match(at,at[distinct])
  joint <- band %in% c("simultaneous","all")
  if (joint) {
    if (alpha >= .5) stop("alpha must lie in (0, 0.5)",call.=FALSE)
    stream <- .np_with_seed(seed,.np_rng_scope_capture())
    draws <- .np_plot_gaussian_draws(draws,alpha,g)
    # Preserve the accepted finite-grid budget, including the refusal.
    available <- 64*1024^2 - 8*as.double(g)*n - 24*draws - 64*g
    block <- min(4096L,draws,floor(available/(64*(as.double(g)+n))))
    if (block < 1L)
      .np_plot_joint_unavailable("finite-grid Gaussian influence factor exceeds the plot memory budget",
                                 call.=FALSE)
    maxima <- numeric(draws)
    progress <- .np_plot_bootstrap_progress_begin(g,"Gaussian band sites",unit="sites")
    on.exit(.np_plot_progress_end(progress),add=TRUE)
  }
  value <- numeric(length(at))
  se <- numeric(g)
  previous <- NULL
  # Equal sites are adjacent in this traversal, including across panel edges.
  for (i in .np_iv_chunks(if (g==length(at)) seq_along(at) else order(lookup),512L)) {
    item <- panel(i)
    .np_iv_hat_pulse()
    value[i] <- item$value
    keep <- distinct[i]
    if (any(!keep)) {
      idx <- lookup[i] - lookup[i[1L]] + 1L
      original <- item$scores[keep,,drop=FALSE]
      if (!keep[1L]) original <- rbind(previous,original)
      if (!isTRUE(all.equal(unname(item$scores),unname(original[idx,,drop=FALSE]),
                            tolerance=1e-10)))
        stop("The same IV plot coordinate has distinct case contributions",call.=FALSE)
    }
    if (!any(keep)) next
    scores <- if (all(keep)) item$scores else item$scores[keep,,drop=FALSE]
    previous <- scores[nrow(scores),]
    j <- lookup[i[keep]]
    se[j] <- sqrt(rowSums(scores^2))
    if (any(!is.finite(se[j])) || any(se[j] <= 0))
      stop("structural plot covariance requires positive residual variation",call.=FALSE)
    if (joint) {
      divisor <- vapply(seq_len(nrow(scores)),function(k) sqrt(sum(scores[k,]^2)),numeric(1L))
      # Replay exactly the same observation multipliers for every panel.
      .np_plot_structural_same_draws({
        .np_rng_scope_restore(stream)
        for (start in seq.int(1L,draws,by=block)) {
          last <- min(draws,start+block-1L)
          .np_plot_progress_notify("Gaussian plot calibration")
          normal <- matrix(stats::rnorm(n*(last-start+1L)),nrow=n)
          simulated <- (scores %*% normal) / divisor
          maxima[start:last] <- pmax(maxima[start:last],apply(abs(simulated),2L,max))
        }
      })
      progress <- .np_plot_progress_tick(progress,max(j))
    }
  }
  # One column per site suffices for the marginal Gaussian bands.
  process <- list(center=value[distinct],rows=matrix(se,ncol=1L),residual=1)
  marginal <- function(scope) .np_plot_structural_gaussian(process,alpha,scope,draws)
  limits <- marginal(if (joint) "pointwise" else band)
  if (joint) {
    raw <- unname(stats::quantile(maxima,1-alpha,type=1L))
    critical <- .np_plot_gaussian_critical(raw,alpha,g)
    bounds <- cbind(lower=process$center-critical*se,upper=process$center+critical*se)
    limits$bands <- if (band=="all")
      c(limits$bands,list(simultaneous=bounds),marginal("bonferroni")$bands) else
      list(simultaneous=bounds)
    limits$settings$calibration.method <- "Gaussian maximum and normal quantiles"
    limits$settings$draws <- as.integer(draws)
    limits$settings$critical <- critical
  }
  list(value=value,limits=limits,distinct=distinct,lookup=lookup)
}

# A marginal band on distinct training coordinates needs no score matrix.
# Accumulate unstandardized sums of squares over disjoint donor columns.
.np_iv_training_squares <- function(s, target, field, direct, cases) {
  if (!is.null(s[["selection"]])) {
    o <- .np_iv_ad_build(s)
    path <- .np_iv_ad_selected(s,o)
    e <- .np_iv_ad_target(o,o$z,as.integer(field!="phi"),TRUE)
    value <- drop(.np_iv_ad_evaluate(o,path$inputs,path$states[[1L]]$u,e))
    if (!.np_iv_if_match(value,target[[field]]))
      stop("The influence calculation could not reproduce this displayed IV target",call.=FALSE)
    variance <- .np_iv_ad_variance(o,path,list(e),cases)
    return(structure(variance[[1L]],primal=value))
  }
  if (!direct) {
    part <- .np_iv_if_prepare(s,target,cases,.np_iv_if_factor)
    if (is.null(part[[field]]) || anyNA(part[[field]]))
      stop("The influence calculation could not reproduce this displayed IV target",call.=FALSE)
    return(as.numeric(part[[field]]))
  }
  z <- as.data.frame(s$design$z)[[1L]]
  path <- .np_iv_direct_path(s,z)
  total <- numeric(length(z))
  for (block in .np_iv_chunks(cases)) {
    a <- path$forward(block)
    item <- if (field=="phi") a$training.level else a$training.slope
    if (!.np_iv_if_match(item$value,target[[field]]))
      stop("The influence calculation could not reproduce this displayed IV target",call.=FALSE)
    total <- total + rowSums(item$scores^2)
  }
  structure(total,primal=item$value)
}

.np_iv_training_chunk <- function(task,s,target,field,direct,parts) {
  previous <- options(npRmpi.autodispatch.context=TRUE)
  on.exit(options(previous),add=TRUE)
  cases <- seq.int(task$start,length(s$response),by=parts)
  .np_plot_with_local_compiled_eval({
    value <- .np_iv_training_squares(s,target,field,direct,cases)
    matrix(value,nrow=1L)
  })
}

.np_iv_training_marginal <- function(s,target,field,direct) {
  n <- length(s$response)
  parts <- min(n,.npRmpi_bootstrap_worker_count(comm=1L)+1L)
  label <- if (direct) "Evaluating direct IV case contributions" else "Evaluating IV case contributions"
  .npRmpi_bootstrap_fanout_enabled(n=n,B=parts,chunk.size=1L,what=label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(parts,1L,with.seeds=FALSE)
  values <- .npRmpi_bootstrap_run_fanout(tasks,.np_iv_training_chunk,ncol.out=n,
    what=label,progress.label=label,profile.where=if (direct)
      "mpi.applyLB:direct-iv-case-scores" else "mpi.applyLB:iv-case-scores",
    s=s,target=target,field=field,direct=direct,parts=parts,progress.unit="block")
  colSums(values)
}
