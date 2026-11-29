test_that("ordered conditional pairs require a compatible law and retain clustering", {
  set.seed(610)
  d <- data.frame(x=rnorm(63L),y=rnorm(63L))
  b <- npcdistbw(y~x,data=d,bws=c(.4,.45),bandwidth.compute=FALSE)
  c <- np_conditional_bias_control("block-reference")
  admit <- function(law,grad=FALSE,cdf=TRUE)
    .np_conditional_control(c,b,cdf,"bootstrap","bias-corrected","default",law,grad,FALSE,FALSE)
  expect_true(admit("geom"))
  expect_true(admit("fixed"))
  expect_error(admit("inid"),"block-reference")
  expect_error(admit("geom",grad=TRUE),"block-reference")
  grid <- data.frame(x=c(-.1,.2,.4),y=c(-.6,.3,.7))
  sel <- .np_udist_bc_block_request(d["x"],"fixed",4L)
  root <- function(scope,selection)
    .np_with_seed(810,.np_conditional_time_reference(b,d$x,d$y,grid,99L,.05,scope,selection))
  before <- .Random.seed
  point <- root("pointwise",sel)
  all <- root("all",sel)
  expect_identical(point$bands$pointwise,all$bands$pointwise)
  expect_identical(names(point$bands),"pointwise")
  expect_false(point$resolution.limited)
  expect_true(all$resolution.limited)
  expect_identical(all$block.selection$length,4L)
  expect_true(all(all$bands$simultaneous[,1]<=all$bands$pointwise[,1]))
  expect_true(all(all$bands$bonferroni[,2]>=all$bands$simultaneous[,2]))
  expect_identical(before,.Random.seed)
})

test_that("fixed ordered level bands recognize two zero polynomial degrees", {
  i <- seq_len(80L)
  d <- data.frame(x=sin(i/11), z=cos(i/13), y=sin(i/15))
  control <- np_conditional_bias_control("block-reference")
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    for (bwtype in c("fixed", "generalized_nn", "adaptive_nn")) {
      for (degree in list(c(0L, 0L), c(1L, 0L), c(0L, 1L))) {
        b <- make(y~x+z, data=d, bwtype=bwtype, regtype="lp", degree=degree,
                  bws=if (bwtype=="fixed") rep(.35,3) else rep(18,3), bandwidth.compute=FALSE)
        call <- function(law, gradient=FALSE)
          .np_conditional_control(control, b, cdf, "bootstrap", "bias-corrected",
                                  "default", law, gradient, FALSE, FALSE)
        for (law in c("geom","fixed")) {
          if (bwtype=="fixed" && all(degree==0L)) {
            expect_true(call(law))
            expect_error(call(law,TRUE), "block-reference requires")
          } else {
            expect_error(call(law), "block-reference requires")
          }
        }
      }
    }
  }
})
