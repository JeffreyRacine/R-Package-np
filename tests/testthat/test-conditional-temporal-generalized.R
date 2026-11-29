test_that("generalized conditional time blocks use the requested pairs law and keep the grid family", {
  x <- seq(-.95,.95,length.out=89L)
  y <- sin(4*x)+x*x+.013*x
  d <- data.frame(x,y)
  b <- npcdistbw(y~x,data=d,bwtype="generalized_nn",regtype="lc",
                 bws=c(13,17),bandwidth.compute=FALSE)
  grid <- expand.grid(x=c(min(x),-.4,.4,max(x)),y=c(-.6,.2,.65))
  selection <- .np_udist_bc_block_request(d["x"],"fixed",4L)
  evaluate <- function(selection)
    .np_with_seed(42L,.np_conditional_ann_inference(b,x,y,grid,59L,.05,TRUE,
                                                    band="all",block.selection=selection))
  a <- evaluate(selection)
  selection$law <- "geom"
  g <- evaluate(selection)
  expect_identical(a$law,"fixed")
  expect_identical(g$law,"geom")
  expect_false(identical(a$se,g$se))
  expect_identical(a$original,g$original)
  expect_equal(a$original,as.double(fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],
               exdat=grid["x"],eydat=grid["y"]))),tolerance=1e-8)
  expect_true(all(a$bands$simultaneous[,1]<=a$bands$pointwise[,1] &
                  a$bands$simultaneous[,2]>=a$bands$pointwise[,2]))
  expect_true(all(a$bands$bonferroni[,1]<=a$bands$simultaneous[,1] &
                  a$bands$bonferroni[,2]>=a$bands$simultaneous[,2]))
})
