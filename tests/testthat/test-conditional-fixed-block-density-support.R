test_that("ordered fixed-bandwidth density uses the fitted conditioning and response supports", {
  d <- data.frame(x=seq(.03,.93,length.out=111L))
  d$y <- 2+.4*d$x+2*d$x^2
  grid <- expand.grid(x=c(.12,.54,.81),y=c(2,3.2,5))
  sel <- .np_udist_bc_block_request(d["x"],"fixed",4L)
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    b <- npcdensbw(y~x,data=d,bws=c(.28,.19),bandwidth.compute=FALSE,
      cykertype=kernel,cxkerbound="range",cykerbound="fixed",cykerlb=2,cykerub=5)
    z <- .np_with_seed(730L,.np_conditional_time_reference(b,d$x,d$y,grid,
      79L,.05,"all",sel,FALSE,"asymmetric-sd"))
    truth <- fitted(npcdens(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(z$original,as.numeric(truth),tolerance=1e-9)
    expect_true(all(z$bands$pointwise[grid$y==5,1L]<=0))
    expect_true(all(z$bands$simultaneous[,2L]>=z$bands$pointwise[,2L]))
    expect_identical(z$law,"fixed")
    expect_error(.np_conditional_time_reference(b,d$x,d$y,data.frame(x=.5,y=5.01),
      79L,.05,"all",sel,FALSE), "fitted support")
  }
})


test_that("fixed compact conditioning reproduces native density and CDF levels", {
  d <- data.frame(x=seq(.03,.97,length.out=103))
  d$y <- 2+plogis(3*d$x+cos(seq_len(nrow(d))))
  grid <- expand.grid(x=c(.15,.55,.92),y=c(2,2.5,3))
  selection <- .np_udist_bc_block_request(d["x"],"fixed",4L)
  for (cdf in c(FALSE,TRUE)) for (kernel in c("epanechnikov","uniform")) {
    newbw <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    b <- newbw(y~x,data=d,bws=c(.18,.25),bandwidth.compute=FALSE,
               cxkertype=kernel,cykertype="epanechnikov",cxkerbound="range",
               cykerbound="fixed",cykerlb=2,cykerub=3)
    got <- .np_with_seed(73L,.np_conditional_time_reference(b,d$x,d$y,grid,79L,.05,"all",selection,cdf))
    native <- fitted(fit(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(got$original,as.numeric(native),tolerance=1e-9)
    expect_true(all(got$bands$simultaneous[,2L]>=got$bands$pointwise[,2L]))
  }
})
