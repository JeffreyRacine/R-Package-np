test_that("ordered nearest-neighbour SD uses the requested scale and finite grid", {
  x <- seq(-1,1,length.out=89)
  d <- data.frame(x,y=sin(3*x)+.19*x^2)
  grid <- expand.grid(x=c(-.7,.4),y=c(-.64,.12,.72))
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npcdistbw(y~x,data=d,bws=c(18,21),bwtype=type,regtype="lc",bandwidth.compute=FALSE)
    selection <- .np_udist_bc_block_request(d["x"],"geom",4L)
    evaluate <- function(asymmetric,band)
      .np_with_seed(57L,.np_conditional_ann_inference(b,d$x,d$y,grid,79L,.05,TRUE,
        band=band,paired.sd=TRUE,asymmetric=asymmetric,block.selection=selection))
    s <- evaluate(FALSE,"all")
    a <- evaluate(TRUE,"all")
    expect_equal(s$center,as.double(a$center))
    expect_identical(s$se,a$se)
    expect_identical(a$law,"geom")
    expect_equal(rowMeans(s$bands$simultaneous),s$center)
    expect_gt(a$raw.critical,0)
    expect_lt(a$estimated.numerical.bytes,256*1024^2+1)
    expect_equal(a$bands$pointwise,evaluate(TRUE,"pointwise")$bands$pointwise)
    expect_true(all(a$bands$simultaneous[,1]<=a$bands$pointwise[,1] &
                    a$bands$simultaneous[,2]>=a$bands$pointwise[,2]))
    expect_true(all(a$bands$bonferroni[,1]<=a$bands$simultaneous[,1] &
                    a$bands$bonferroni[,2]>=a$bands$simultaneous[,2]))
  }
})
