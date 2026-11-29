test_that("conditional bootstrap normal intervals publish their estimate standard error", {
  set.seed(706)
  x <- runif(49); y <- x + .23*rnorm(length(x)); d <- data.frame(x,y)
  for (constructor in list(npcdensbw,npcdistbw)) {
    bw <- constructor(y~x,data=d,bws=c(.24,.32),bandwidth.compute=FALSE)
    for (surface in c(FALSE,TRUE)) {
      z <- suppressWarnings(plot(bw,errors="bootstrap",bootstrap="inid",interval="normal-sd",
        center="bias-corrected",band="pointwise",neval=4L,perspective=surface,
        xtrim=.1,ytrim=.1,B=39L,random.seed=713L,output="data"))
      for (j in seq_along(z$panels)) {
        f <- as.data.frame(z,panel=j,target=1L,band="pointwise")
        expect_true(all(is.finite(f$std_error) & f$std_error >= 0))
        expect_identical(z$inference[[j]]$std_error_reference,"estimate")
        expect_equal(f$lower,f$bias_corrected-qnorm(.975)*f$std_error,tolerance=1e-12)
        expect_equal(f$upper,f$bias_corrected+qnorm(.975)*f$std_error,tolerance=1e-12)
      }
    }
  }
  expect_null(.np_plot_conditional_bootstrap_se(list(),c(TRUE,FALSE)))
  expect_equal(.np_plot_conditional_bootstrap_se(list(bootstrap.se=c(0,.25)),c(TRUE,FALSE)),c(NA,.25))
})

test_that("conditional bootstrap SE respects empty conditioning-response surface cells", {
  set.seed(9781)
  d <- data.frame(x=runif(150))
  d$y <- d$x+rexp(150)
  b <- npcdensbw(y~x,data=d,bws=c(.25,.3),bandwidth.compute=FALSE,
                 cxkertype="uniform",cykertype="uniform")

  fit <- suppressWarnings(plot(b,errors="bootstrap",bootstrap="inid",B=39L,
    interval="normal-sd",band="pointwise",center="estimate",neval=12L,
    random.seed=349L,perspective=TRUE,output="data"))
  empty.total <- 0L
  for (j in seq_along(fit$panels)) {
    grid <- fit$panels[[j]]$grid
    nxy <- mapply(function(x,y) sum(abs(d$x-x)<b$xbw & abs(d$y-y)<b$ybw),grid[[1]],grid[[2]])
    nx <- vapply(grid[[1]],function(x) sum(abs(d$x-x)<b$xbw),integer(1))
    empty <- nx>0 & nxy==0
    tab <- as.data.frame(fit,panel=j,band="pointwise")
    expect_true(all(is.na(tab$std_error[empty]) & is.na(tab$lower[empty])))
    expect_true(all(is.finite(tab$std_error[nxy>0])))
    empty.total <- empty.total + sum(empty)
  }
  expect_gt(empty.total,0L)
})
