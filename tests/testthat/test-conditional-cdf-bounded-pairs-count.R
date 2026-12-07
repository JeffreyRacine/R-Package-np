test_that("known response supports retain the two fitted CDFs and enclose local count limits", {
  i <- seq_len(96L)
  d <- data.frame(x=rep((1:24)/25,each=4L),y=plogis(.9*sin(i*.71)+.5*cos(i*.41)))
  fit <- function(yb,dd=d,range=FALSE) {
    bounds <- if (range) list(cykerbound="range") else
      list(cykerbound="fixed",cykerlb=yb[1L],cykerub=yb[2L])
    do.call(npcdistbw,c(list(formula=y~x,data=dd,bws=c(.15,.18),bandwidth.compute=FALSE,
                             cxkerbound="fixed",cxkerlb=0,cxkerub=1),bounds))
  }
  args <- function(bw) list(x=bw,center="bias-corrected",errors="bootstrap",bootstrap="inid",
    interval="reference-pairs",band="simultaneous",bias.control=np_conditional_bias_control("smoothed-variance"),
    B=99L,random.seed=514L,xtrim=.1,ytrim=.1,neval=5L,output="data")
  get.plot <- function(a) suppressWarnings(do.call(plot,a))
  for (bd in list(c(0,1),c(-Inf,1),c(0,Inf))) {
    bw <- fit(bd); z <- args(bw); pd <- get.plot(z); v <- as.data.frame(pd)
    meta <- pd$inference[[1L]]
    expect_identical(names(meta$calibration_details$critical_components),c("fitted","broader"))
    expect_match(meta$components$simultaneous$endpoint_construction,"local count")
    base <- z; base[c("bootstrap","B")] <- NULL
    base$errors <- "asymptotic";base$interval <- "normal-sd";base$band <- "pointwise"
    p <- as.data.frame(get.plot(base))
    expect_identical(v[c("estimate","bias_corrected","std_error")],p[c("estimate","bias_corrected","std_error")])
    for (j in c(1L,13L,25L)) {
      dx <- d$x-v$eval_1[j]; dst <- sort(abs(dx))
      use <- which(abs(dx)<=dst[ceiling(nrow(d)^(2/3))])
      sub <- which(abs(dx)<=dst[max(6L,floor(ceiling(nrow(d)^(2/3))/sqrt(2)))])
      Y <- as.numeric(d$y<=v$eval_2[j])
      count.limits <- function(a) {
        c(if(sum(a)>0)qbeta(.025,sum(a),length(a)-sum(a)+1)else 0,
          if(sum(a)<length(a))qbeta(.975,sum(a)+1,length(a)-sum(a))else 1)
      }
      broad <- count.limits(Y[use]);narrow <- count.limits(Y[sub])
      delta <- unname(lm.fit(cbind(1,dx[use]),Y[use])$coefficients[1L])-mean(Y[use])
      expect_lte(v$lower[j],max(0,min(narrow[1L],broad[1L]+min(delta,0)))+1e-12)
      expect_gte(v$upper[j],min(1,max(narrow[2L],broad[2L]+max(delta,0)))-1e-12)
    }
    fb <- .np_with_seed(514L,.np_conditional_smooth_cdf(bw,d["x"],d["y"],data.frame(x=v$eval_1),
                                                      data.frame(y=v$eval_2),.05,99L))
    expect_equal(unname(fb$bands$simultaneous),unname(as.matrix(v[c("lower","upper")])),tolerance=1e-12)
    k <- c(25L,1L,25L,13L)
    repeated <- .np_with_seed(514L,.np_conditional_smooth_cdf(bw,d["x"],d["y"],data.frame(x=v$eval_1[k]),
                                                           data.frame(y=v$eval_2[k]),.05,99L))
    expect_identical(unname(repeated$bands$simultaneous[1L,]),unname(repeated$bands$simultaneous[3L,]))
  }
  b <- fit(c(0,1))
  expect_error(get.plot(args(fit(NULL,range=TRUE))),"known response support")
  expect_error(get.plot(modifyList(args(b),list(bootstrap="fixed"))),"iid pairs")
  expect_error(get.plot(modifyList(args(b),list(xtrim=0))),"deciles|interior")
  expect_error(.np_conditional_smooth_cdf(b,d["x"],d["y"],data.frame(x=.5),data.frame(y=0),.05,99L),"interior")
})

test_that("broader Gaussian donors refine their quadrature on a narrow fitted bandwidth", {
  plan <- .np_conditional_smooth_trunc_plan(c(.42,.5,.58), c(.4,.5,.6), .03297,
                                            c(0,1), jitter.hy=sqrt(2)*.03297)
  fine <- .np_conditional_smooth_trunc_donor(2L, plan)
  expect_identical(vapply(plan$rules, nrow, integer(1)), c(32L,64L,96L,144L))
  expect_true(all(is.finite(fine)))
  base <- .np_conditional_smooth_trunc_plan(c(.42,.5,.58), c(.4,.5,.6), .03297, c(0,1))
  expect_identical(vapply(base$rules, nrow, integer(1)), c(32L,64L,96L))
})

test_that("local count references include tied predictors independently of row order", {
  x <- rep((1:8)/10,each=8L)
  y <- sin(seq_along(x)*.61)
  limits <- function(i) .np_conditional_bounded_reference(x[i],y[i],c(.3,.45),c(-.2,.3),
                 c(1L,2L,1L,2L),c(1L,1L,2L,2L),.05,4L,joint=FALSE,include.ties=TRUE)$point
  expect_equal(limits(seq_along(x)),limits(rev(seq_along(x))),tolerance=1e-12)
})
