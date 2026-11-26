test_that("declared and empirical response faces have distinct population uncertainty", {
  set.seed(915)
  x <- runif(95); y <- plogis(.3*x+rnorm(95))
  d <- data.frame(x,y)
  for (type in c("adaptive_nn","generalized_nn")) for (mode in c("fixed","range")) {
    args <- list(formula=y~x, data=d, bwtype=type, cykerbound=mode, cykertype="uniform",
                 regtype="lc", bws=c(18,22), bandwidth.compute=FALSE)
    if (mode=="fixed") args <- c(args, list(cykerlb=0, cykerub=1))
    b <- do.call(npcdistbw,args)
    end <- c(b$cykerlb,b$cykerub)
    grid <- expand.grid(x=c(.15,.81), y=end)
    seed <- .Random.seed
    z <- .np_conditional_ann_inference(b,x,y,grid,39L,.05,TRUE)
    expect_equal(z$center,rep(c(0,1),each=2L))
    for (v in z$bands) {
      if (mode=="fixed") expect_equal(unname(v),cbind(z$center,z$center))
      else expect_true(all(v[,2L]>v[,1L]))
    }
    if (mode=="fixed") {
      expect_identical(z$B,0L)
      expect_identical(.Random.seed,seed)
      expect_identical(z$structural.endpoints,seq_len(4L))
    } else {
      expect_identical(z$B,39L)
      expect_identical(z$structural.endpoints,integer())
    }
    expect_true(.np_conditional_ann_admit(b,"asymptotic",NULL,"default",FALSE,FALSE,FALSE,TRUE,TRUE))
    expect_error(.np_conditional_ann_admit(b,"asymptotic",NULL,"asymmetric-sd",FALSE,FALSE,FALSE,TRUE,TRUE),
                 "nearest-pairs")
  }
})

test_that("conditioning-tail references are invariant to reflection and row order", {
  set.seed(319); x <- runif(88L); y <- plogis(x+rnorm(length(x))); xb <- range(x)
  g <- expand.grid(x=c(xb[1L],median(x),xb[2L]),y=c(.2,.5,.8)); p <- sample.int(length(x))
  ref <- function(x,y,g,prob) .np_conditional_nn_tail_reference(x,y,unique(g$x),unique(g$y),
    match(g$x,unique(g$x)),match(g$y,unique(g$y)),c(0,1),FALSE,prob,.05,nrow(g))
  for (prob in c(FALSE,TRUE)) {
    a <- ref(x,y,g,prob)
    expect_equal(ref(x[p],y[p],g,prob),a,tolerance=1e-12)
    # For an odd-sized window, reflection may swap the two folds; both are enclosed.
    expect_equal(ref(-x,y,transform(g,x=-x),prob),a,tolerance=1e-11)
    expect_true(all(is.finite(a$joint[g$x!=median(x),])))
  }
})
