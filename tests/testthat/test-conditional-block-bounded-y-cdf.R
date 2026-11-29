test_that("known CDF boundaries are exact and fitted ranges retain uncertainty in time-block bands", {
  x <- seq(.03,.96,length.out=117L)
  y <- 2 + 2.4*x + .20*sin(14*x)
  d <- data.frame(x,y)
  selection <- .np_udist_bc_block_request(d["x"],"geom",4L)
  for (type in c("fixed","adaptive_nn","generalized_nn")) {
    widths <- if (type == "fixed") c(.28,.18) else c(19L,21L)
    b <- npcdistbw(y~x,data=d,bws=widths,bandwidth.compute=FALSE,
      bwtype=type,regtype="lc",cykerbound="fixed",cykerlb=2,cykerub=5)
    grid <- data.frame(x=c(.4,.2,.4,.4,.2),y=c(2,3.1,5,3.5,3.1))
    for (sd.band in c(FALSE,TRUE)) {
      calc <- function(g) .np_with_seed(845L,
        if (type == "fixed") .np_conditional_time_reference(b,x,y,g,59L,.05,"all",selection,
          TRUE,if (sd.band) "asymmetric-sd" else "default")
        else .np_conditional_ann_inference(b,x,y,g,59L,.05,TRUE,band="all",
          paired.sd=sd.band,asymmetric=sd.band,block.selection=selection))
      z <- calc(grid)
      keep <- c(2L,4L,5L)
      interior <- calc(grid[keep,,drop=FALSE])
      expect_identical(z$structural.endpoints,c(1L,3L))
      expect_equal(z$se[c(1L,3L)],c(0,0),tolerance=0)
      for (scope in c("pointwise","simultaneous","bonferroni")) {
        expect_equal(unname(z$bands[[scope]][c(1L,3L),]),matrix(c(0,1,0,1),2L),tolerance=0)
        expect_equal(unname(z$bands[[scope]][keep,]),unname(interior$bands[[scope]]),tolerance=0)
      }
      only <- calc(grid[c(1L,3L),])
      expect_identical(only$B,0L)
      expect_equal(only$center,c(0,1),tolerance=0)
    }
    b <- npcdistbw(y~x,data=d,bws=widths,bandwidth.compute=FALSE,
      bwtype=type,regtype="lc",cykerbound="range")
    empirical <- calc(data.frame(x=c(.3,.7),y=range(y)))
    expect_length(empirical$structural.endpoints,0L)
    expect_gt(empirical$bands$pointwise[1L,2L],0)
    expect_lt(empirical$bands$pointwise[2L,1L],1)
  }
})

