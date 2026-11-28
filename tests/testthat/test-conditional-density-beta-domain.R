test_that("beta density point intervals respect the conditioning domain", {
  i <- seq_len(90L)
  d <- data.frame(x=.5+.33*sin(i*.37), y=plogis(cos(i*.21)+sin(i*.37)))
  make <- function(domain) {
    z <- d
    if (domain=="upper") z$x <- -z$x
    args <- list(formula=y~x,data=z,bws=c(.14,.11),bandwidth.compute=FALSE,
                 cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1)
    if (domain!="raw") args <- c(args,list(cxkerbound="fixed",
        cxkerlb=if (domain=="lower") 0 else -Inf,cxkerub=if (domain=="upper") 0 else Inf))
    g <- if (domain=="upper") -c(.45,.56) else c(.45,.56)
    list(bws=do.call(npcdensbw,args),x=z["x"],y=z["y"],ex=data.frame(x=g),ey=data.frame(y=c(.48,.56)))
  }
  run <- function(d,band,paired=FALSE)
    do.call(.np_conditional_smooth_density,c(d,list(alpha=.05,band=band,paired=paired,B=39L)))
  a <- run(make("lower"),"pmzsd")
  b <- run(make("upper"),"pmzsd")
  expect_equal(a$center,b$center,tolerance=1e-12)
  expect_equal(a$se,b$se,tolerance=1e-12)
  for (domain in c("lower","upper")) {
    z <- make(domain)
    joint <- .np_with_seed(711L, run(z,"simultaneous",TRUE))
    expect_identical(joint$law,"inid")
    expect_match(joint$endpoint.construction,"local response-spacing")
    local <- .np_conditional_density_spacing(z$x$x,z$y$y,z$ex$x,z$ey$y,
      1:2,1:2,c(0,1),.05,2L,FALSE,include.ties=TRUE)$point
    radius <- pmax(joint$critical*joint$se,joint$center-local[,1L],local[,2L]-joint$center)
    expect_equal(joint$bands$simultaneous[,1L],joint$center-radius,tolerance=1e-12)
    expect_equal(joint$bands$simultaneous[,2L],joint$center+radius,tolerance=1e-12)
    together <- .np_with_seed(711L, suppressWarnings(run(z,"all")))
    for (scope in c("pointwise","bonferroni","simultaneous")) {
      alone <- .np_with_seed(711L, suppressWarnings(run(z,scope)))
      expect_identical(together$bands[[scope]],alone$bands[[scope]])
      expect_identical(together$settings$critical.components$endpoint[[scope]],alone$endpoint.construction)
    }
    expect_true(all(together$bands$simultaneous[,1L] >= together$bands$bonferroni[,1L]))
    expect_true(all(together$bands$simultaneous[,2L] <= together$bands$bonferroni[,2L]))
    expect_error(run(z,"pointwise",TRUE),"half-line predictor")
    expect_error(run(z,"all",TRUE),"half-line predictor")
  }
  z <- make("raw")
  a <- run(z,"bonferroni")
  expect_equal(a$bands$bonferroni[,2L],a$center+qnorm(1-.025/2)*a$se,tolerance=1e-12)
  set.seed(711L)
  expect_gt(run(z,"simultaneous",TRUE)$critical,0)
})
