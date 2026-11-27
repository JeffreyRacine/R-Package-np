# Fixed bandwidths use linear donor rows. Neighbour bandwidths refit all physical radii.
# Use the bootstrap SD of its actual block draws at each displayed target.
.np_marginal_block_point <- function(state, grid, alpha, B, density=FALSE) {
  label <- if (density) "pilot-range" else "block-reference"
  nearest <- density || isTRUE(state[["nn.percentile",exact=TRUE]])
  if (nearest) {
    if (!is.data.frame(grid) || !identical(names(grid),names(state$x)) || !nrow(grid) ||
        !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])))
      stop(if (density) "invalid nearest-neighbour density evaluation grid" else "invalid nearest-neighbour CDF evaluation grid",call.=FALSE)
  } else .np_udist_bc_grid(state,grid)
  target <- grid[[1L]]
  limits <- quantile(state$x[[1L]], c(.1,.9), names=FALSE)
  if (any(target<limits[1L] | target>limits[2L]))
    stop(paste(label,"normal-SD requires targets between the empirical deciles; use xtrim=.1"),call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"block draws")
  if (B<2L) stop(paste(label,"normal-SD requires at least two draws"),call.=FALSE)
  m <- nrow(grid)
  select <- state$plot.block.selection
  law <- state$plot.law
  if (nearest) {
    work <- .np_marginal_nn_workspace(state$n,min(m,25L),B)
    bytes <- work$budget + 8*as.double(m)*4
    if (bytes>256*1024^2) stop(paste(label,"normal-SD exceeds the numerical workspace"),call.=FALSE)
    plan <- list(sorted=state$x[[1L]][state$order],order=state$order,
                 kernel=state$kernel,rank=state$rank,ann=state$ann,bounds=state$bounds)
    if (density) {
      plan$density <- TRUE
      plan$two.scale <- TRUE
    }
    ones <- rep.int(1L,state$n)
    draw <- .np_block_counts_drawer(state$n,B,select$length,law)
  } else bytes <- .np_udist_bc_budget(state,m,B,25L)$per.process
  start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check(law, select$length, m>25L, retained=FALSE, seed=start)
  center <- original <- se <- numeric(m)
  end <- NULL
  for (block in .np_bias_target_blocks(m,1L,anchors=25L)) {
    at <- block$grid
    if (nearest) {
      plan$grid <- target[at]
      if (density) {
        center[at] <- .np_udens_nn_two_scale(plan,ones)
        original[at] <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE)
      } else {
        center[at] <- .np_udist_nn_pairs_value(plan,ones,observed=TRUE)
        original[at] <- .np_udist_nn_pairs_value(plan,ones,corrected=FALSE,observed=TRUE)
      }
      stream <- .np_bias_stream(start,.np_marginal_nn_pairs_draws(plan,B,work,block.draw=draw))
    } else {
      rows <- .np_udist_bc_rows(state,grid[at,,drop=FALSE])
      center[at] <- rows$center
      original[at] <- rows$original.center
      stream <- .np_bias_stream(start,.np_bias_process_draws(rows$factor,B,law,select$length))
    }
    if (!is.null(end) && !identical(end,stream$end))
      stop("CDF block streams diverged between tiles",call.=FALSE)
    end <- stream$end
    se[at] <- apply(stream$value,1L,sd)
  }
  if (any(!is.finite(se) | se<=0))
    stop(paste(label,"normal-SD has unresolved interior variation"),call.=FALSE)
  assign(".Random.seed",end,envir=.GlobalEnv)
  list(center=center,original.center=original,se=se,intervals=list(),
       settings=list(construction=if (density) "pointwise corrected density with block resampling SD" else "pointwise corrected CDF with block resampling SD",
          corrected=TRUE,alpha=alpha,law=law,B=B,draws=B,block.selection=select,
          blocklen=select$length,calibration="normal-quantile",stochastic.family.size=length(unique(target)),
          per.process.bytes=bytes))
}
