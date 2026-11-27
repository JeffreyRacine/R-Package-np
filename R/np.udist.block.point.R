# For fixed bandwidths the CDF correction is linear in complete observations.
# Use the bootstrap SD of its actual block draws at each displayed target.
.np_udist_block_point <- function(state, grid, alpha, B) {
  .np_udist_bc_grid(state,grid)
  target <- grid[[1L]]
  limits <- quantile(state$x[[1L]], c(.1,.9), names=FALSE)
  if (any(target<limits[1L] | target>limits[2L]))
    stop("block-reference normal-SD requires targets between the empirical deciles; use xtrim=.1",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"block draws")
  if (B<2L) stop("block-reference normal-SD requires at least two draws",call.=FALSE)
  m <- nrow(grid)
  space <- .np_udist_bc_budget(state,m,B,25L)
  select <- state$plot.block.selection
  law <- state$plot.law
  start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check(law, select$length, m>25L, retained=FALSE, seed=start)
  center <- original <- se <- numeric(m)
  end <- NULL
  for (block in .np_bias_target_blocks(m,1L,anchors=25L)) {
    at <- block$grid
    rows <- .np_udist_bc_rows(state,grid[at,,drop=FALSE])
    center[at] <- rows$center
    original[at] <- rows$original.center
    stream <- .np_bias_stream(start,.np_bias_process_draws(rows$factor,B,law,select$length))
    if (!is.null(end) && !identical(end,stream$end))
      stop("CDF block streams diverged between tiles",call.=FALSE)
    end <- stream$end
    se[at] <- apply(stream$value,1L,sd)
  }
  if (any(!is.finite(se) | se<=0))
    stop("block-reference normal-SD has unresolved interior variation",call.=FALSE)
  assign(".Random.seed",end,envir=.GlobalEnv)
  list(center=center,original.center=original,se=se,intervals=list(),
       settings=list(construction="pointwise corrected CDF with block resampling SD",
          corrected=TRUE,alpha=alpha,law=law,B=B,draws=B,block.selection=select,
          blocklen=select$length,calibration="normal-quantile",stochastic.family.size=length(unique(target)),
          per.process.bytes=space$per.process))
}
