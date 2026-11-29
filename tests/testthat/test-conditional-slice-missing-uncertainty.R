test_that("conditional slices retain every requested row when uncertainty is unavailable", {
  set.seed(9781)
  d <- data.frame(x=runif(150)); d$y <- d$x + rexp(150)
  bw <- npcdensbw(y~x,data=d,bws=c(.25,.3),bandwidth.compute=FALSE,
                  cxkertype="uniform",cykertype="uniform")
  observed.empty <- 0L
  for (method in c("asymptotic","bootstrap")) {
    for (scope in c("pointwise","bonferroni","simultaneous","all")) {
      args <- list(x=bw, errors=method, band=scope, center="estimate",neval=12L,
                   perspective=FALSE, output="data", random.seed=349L)
      if (scope=="pointwise") args$interval <- "normal-sd"
      if (method=="bootstrap") {args$B<-99L;args$bootstrap<-"inid"}
      obj <- suppressWarnings(do.call(plot,args))
      for (j in seq_along(obj$panels)) {
        g <- obj$panels[[j]]$grid
        nx <- vapply(g[[1]],function(x) sum(abs(d$x-x)<bw$xbw),integer(1))
        nxy <- mapply(function(x,y) sum(abs(d$x-x)<bw$xbw & abs(d$y-y)<bw$ybw),g[[1]],g[[2]])
        blank <- nx>0L & nxy==0L
        observed.empty <- observed.empty+sum(blank)
        for (band in if (scope=="all") c("pointwise","bonferroni","simultaneous") else scope) {
          tab <- as.data.frame(obj,panel=j,band=band)
          expect_equal(nrow(tab),12L)
          expect_equal(tab$estimate,(nxy/(2*bw$ybw*nx)),tolerance=1e-12)
          unavailable <- if (band=="simultaneous" && (any(blank) || method=="asymptotic")) rep(TRUE,12L) else blank
          expect_identical(is.na(tab$lower),unavailable)
          expect_identical(is.na(tab$upper),unavailable)
          if (scope=="pointwise" && method=="bootstrap") expect_identical(is.na(tab$std_error),blank)
        }
      }
    }
  }
  expect_gt(observed.empty,0L)
})

test_that("unequal conditional panel lengths use their actual grid", {
  set.seed(4319)
  d <- data.frame(x=runif(85),u=factor(rep_len(c("a","b","c"),85)))
  d$y <- d$x + rnorm(85,sd=.25)
  for (constructor in list(npcdensbw,npcdistbw)) {
    bw <- constructor(y~x+u,data=d,bws=c(.28,.2,.25),bandwidth.compute=FALSE)
    for (common in c(FALSE,TRUE)) {
      obj <- suppressWarnings(plot(bw,errors="bootstrap",bootstrap="inid",B=49L,random.seed=12L,
        interval="normal-sd",band="pointwise",center="estimate",perspective=FALSE,neval=7L,
        common.scale=common,output="data"))
      sizes <- vapply(seq_along(obj$panels),function(j) {
        tab <- as.data.frame(obj,panel=j)
        expect_equal(nrow(tab),nrow(obj$panels[[j]]$grid))
        expect_true(all(is.finite(tab$estimate)))
        expect_equal(tab$upper-tab$estimate,qnorm(.975)*tab$std_error,tolerance=1e-12)
        nrow(tab)
      },integer(1L))
      expect_equal(sort(unname(sizes)),c(3L,7L,7L))
    }
  }
})
