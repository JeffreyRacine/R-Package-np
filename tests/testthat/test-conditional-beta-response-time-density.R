test_that("ordered beta density calibrates in physical units and protects the small response ranks", {
  d <- data.frame(x=seq(-1,1,length.out=104))
  d$y <- 2+3*plogis(cos(seq_len(nrow(d))*.97)+sin(2*d$x))
  g <- data.frame(x=c(0,.3,-.15,0), y=c(2,4,5,3.2))
  selection <- list(law="fixed",length=4L)
  for (type in c("generalized_nn","adaptive_nn")) {
    fit <- function(y,lo,hi,k) npcdensbw(xdat=d["x"],ydat=data.frame(y=y),
      bwtype=type,bws=c(k,24L),bandwidth.compute=FALSE,regtype="lc",
      cykertype="beta",cykerbound="fixed",cykerlb=lo,cykerub=hi)
    b <- fit(d$y,2,5,22L)
    unit <- fit((d$y-2)/3,0,1,22L)
    for (paired in c(FALSE,TRUE)) {
      calc <- function(b,y,g) .np_with_seed(822L,.np_conditional_ann_inference(
          b,d$x,y,g,79L,.05,FALSE,block.selection=selection,paired.sd=paired))
      z <- calc(b,d$y,g)
      u <- calc(unit,(d$y-2)/3,transform(g,y=(y-2)/3))
      expect_identical(z$grid,g)
      expect_equal(z$original,as.numeric(fitted(npcdens(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))),tolerance=1e-8)
      expect_equal(3*z$bands$simultaneous,u$bands$simultaneous,tolerance=1e-8)
      expect_equal(z$calibration,if (paired) "symmetric-sd" else "pairs-percentile")
      expect_error(calc(fit(d$y,2,5,5L),d$y,g),"above five")
    }
  }
})
