test_that("paired conditional SD replays one count stream across target tiles", {
  x <- seq(-1,1,length.out=85L)
  y <- sin(13*x)+x/3
  gx <- c(-.5,.1,.43)
  gy <- c(-.65,-.16,.35)
  idx <- as.matrix(expand.grid(ix=seq_along(gx),iy=seq_along(gy)))
  plan <- list(x=x,y=y,gx=gx,gy=gy,ox=order(x),oy=order(y),index=idx,
    rank=c(17L,19L),kernel="gaussian",conditioning.kernel="gaussian",cdf=TRUE,
    physical.span=1,edge.index=integer(),
    response=list(grid=gy,kernel="gaussian",ann=FALSE,bounds=NULL))
  plan$indicator <- .np_conditional_indicator_prepare(plan)
  d <- .np_conditional_gnn_donors(plan,rep(1L,length(x)))
  mu <- 2*.np_conditional_gnn_layer(plan,d,1)-.np_conditional_gnn_layer(plan,d,sqrt(2))
  compute <- function(width) .np_with_seed(119L, {
    result <- .np_conditional_pairs_sd_draws(plan,mu,79L,.05,nrow(idx),tile.limit=width)
    list(statistics=result[c("crit","marginal","adjusted","se","used")],end=.Random.seed,
         bytes=result$bytes)
  })
  tiled <- compute(2L)
  entire <- compute(nrow(idx))
  expect_equal(tiled$statistics,entire$statistics,tolerance=2e-13)
  expect_identical(tiled$end,entire$end)
  expect_lt(tiled$bytes,entire$bytes)
  expect_equal(tiled$statistics$used,79L)
})

