test_that("compact fixed conditioning gives native levels and finite score bands", {
  d <- data.frame(x=seq(.03,.97,length.out=101L))
  d$y <- .5+.3*sin(6*d$x)
  g <- expand.grid(x=c(.2,.52,.85),y=c(0,.4,.75,1))
  for (kernel in c("epanechnikov","uniform")) for (cdf in c(TRUE,FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    evaluate <- if (cdf) npcdist else npcdens
    bw <- make(y~x,data=d,bws=c(.13,.18),bandwidth.compute=FALSE,
      cxkertype=kernel,cykerbound="fixed",cykerlb=0,cykerub=1)
    z <- .np_with_seed(103L,.np_conditional_bounded_response(
      bw,d$x,d$y,g,99L,.05,"all","asymptotic",cdf=cdf))
    native <- fitted(evaluate(bws=bw,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
    expect_equal(z$original,as.numeric(native),tolerance=1e-10)
    expect_true(all(z$bands$simultaneous[,1]<=z$bands$pointwise[,1]))
    expect_true(all(z$bands$simultaneous[,2]>=z$bands$pointwise[,2]))
    if (cdf) expect_equal(z$se[g$y %in% c(0,1)],rep(0,6))
  }
})

test_that("an empty compact pairs resample refuses and preserves the seed", {
  d <- data.frame(x=c(seq(0,.25,length.out=40L),.9),
                  y=seq(.15,.85,length.out=41L))
  for (cdf in c(TRUE,FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    b <- make(y~x,data=d,bws=c(.18,.05),bandwidth.compute=FALSE,
      cxkertype="uniform",cykerbound="fixed",cykerlb=0,cykerub=1)
    call <- function(g) .np_with_seed(185L,.np_conditional_bounded_response(
      b,d$x,d$y,g,99L,.05,"all","bootstrap",cdf=cdf))
    set.seed(493L)
    old <- .Random.seed
    expect_error(call(data.frame(x=.9,y=.5)),"zero compact conditioning mass")
    expect_identical(old,.Random.seed)
    expect_true(all(is.finite(call(data.frame(x=.14,y=.5))$center)))
    expect_identical(old,.Random.seed)
  }
})

test_that("compact conditioning preserves representable Gaussian-response tail SDs", {
  d <- data.frame(x=seq(.05,.95,length.out=80L),y=seq(.82,.92,length.out=80L))
  b <- npcdistbw(y~x,data=d,bws=c(.017,.40),bandwidth.compute=FALSE,
    cxkertype="epanechnikov",cykerbound="fixed",cykerlb=0,cykerub=1)
  for (method in c("asymptotic","bootstrap")) {
    z <- .np_with_seed(243L,.np_conditional_bounded_response(b,d$x,d$y,
      data.frame(x=.3,y=.12),199L,.05,"all",method))
    expect_gt(z$se,0)
    expect_lt(z$se,sqrt(.Machine$double.xmin))
    expect_true(is.finite(z$critical))
  }
})
