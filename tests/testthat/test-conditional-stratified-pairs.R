test_that("stratified CDF respects the group-specific empirical reference and fixed support", {
  x <- data.frame(g=factor(rep(letters[1:4], c(19,24,37,44)), ordered=TRUE))
  y <- data.frame(y=(seq_len(nrow(x))-.5)/nrow(x))
  b <- npcdistbw(xdat=x, ydat=y, bws=c(.14,.2), bandwidth.compute=FALSE,
                 cykertype="beta", cykerbound="fixed", cykerlb=0, cykerub=1)
  ex <- x[rep(c(1L,44L,100L), each=5L), ,drop=FALSE]
  ey <- data.frame(y=rep(c(0,.25,.5,.75,1),3L))
  run <- function(x,y,ex,ey) .np_with_seed(852L,
    .np_conditional_strata_inference(b,x,y,ex,ey,199L,.05,TRUE))
  a <- run(x,y,ex,ey)
  edges <- ey$y %in% c(0,1)
  for (sc in c("pointwise","simultaneous","bonferroni")) {
    expect_equal(unname(a$bands[[sc]][edges,1L]),ey$y[edges])
    expect_equal(unname(a$bands[[sc]][edges,2L]),ey$y[edges])
  }
  expect_equal(unname(a$sample.size.by.group), c(19L,37L,44L))
  ag <- -expm1(log(.95)/3)
  for (level in unique(as.character(ex$g))) {
    at <- ex$g==level & !edges
    obs <- y$y[x$g==level]
    fn <- ecdf(obs)(ey$y[at])
    eps <- sqrt(log(2/ag)/(2*length(obs)))
    expect_true(all(a$bands$simultaneous[at,1L] <= pmax(0,fn-eps)))
    expect_true(all(a$bands$simultaneous[at,2L] >= pmin(1,fn+eps)))
  }
  set.seed(832)
  before <- .Random.seed
  z <- .np_conditional_strata_inference(b,x,y,ex[edges,,drop=FALSE],ey[edges,,drop=FALSE],199L,.05,TRUE)
  expect_identical(before,.Random.seed)
  expect_identical(z$draws,0L)
  expect_equal(z$critical,0)
  bad <- ex
  bad$g <- factor(bad$g)
  expect_error(run(x,y,bad,ey),"categorical target")
  task <- list(bsz=1L,value=matrix(c(0L,0L,3L),ncol=1L))
  plan <- list(ix=1L,iy=1L,groups=list(1:2),signed=matrix(1,1L,3L))
  expect_error(.np_conditional_strata_block(task,plan),"empty displayed group")
})

test_that("stratified CDFs recognize only declared radial support endpoints", {
  x <- data.frame(g=factor(rep(c("a","b"), each=32L)))
  y <- data.frame(y=seq(.08,.92,length.out=64L))
  g <- x[c(1L,33L,33L),,drop=FALSE]
  control <- np_conditional_bias_control("stratified-pairs")
  check <- function(b,cdf) .np_conditional_control(control,b,cdf,"bootstrap",
    "bias-corrected","default","inid",FALSE,FALSE,FALSE)
  for (k in c("gaussian","epanechnikov","uniform")) {
    for (bounds in list(c(0,1),c(0,Inf),c(-Inf,1))) {
      a <- list(formula=y~g,data=cbind(x,y),cykertype=k,cykerbound="fixed",
                cykerlb=bounds[1L],cykerub=bounds[2L],bws=c(.2,.08),bandwidth.compute=FALSE)
      b <- do.call(npcdistbw,a)
      expect_true(check(b,TRUE))
      density <- do.call(npcdensbw,a)
      expect_true(check(density,FALSE))
      faces <- bounds[is.finite(bounds)]
      ey <- data.frame(y=rep_len(faces,3L))
      z <- .np_conditional_strata_inference(b,x,y,g,ey,99L,.05,TRUE)
      density.band <- .np_with_seed(891L,.np_conditional_strata_inference(density,x,y,g,ey,99L,.05,FALSE))
      expect_true(all(density.band$bands$simultaneous[,2L] > density.band$bands$simultaneous[,1L]))
      expect_identical(z$draws,0L)
      for (sc in names(z$bands)) {
        expect_equal(unname(z$bands[[sc]][,1L]),ey$y)
        expect_equal(unname(z$bands[[sc]][,2L]),ey$y)
      }
      outside <- ey
      outside$y[1L] <- if (is.finite(bounds[1L])) bounds[1L]-.01 else bounds[2L]+.01
      expect_error(.np_conditional_strata_inference(b,x,y,g,outside,99L,.05,TRUE),
                   "declared response support")
    }
  }
  ranged <- npcdistbw(y~g,data=cbind(x,y),cykertype="uniform",cykerbound="range",
                      bws=c(.2,.08),bandwidth.compute=FALSE)
  expect_true(check(ranged,TRUE))
  expect_error(check(ranged,FALSE),"stratified-pairs")
  targets <- data.frame(y=c(ranged$cykerlb,.5,ranged$cykerub))
  z <- .np_with_seed(891L,.np_conditional_strata_inference(ranged,x,y,g,targets,99L,.05,TRUE))
  expect_identical(z$structural.endpoints,integer())
  expect_identical(z$draws,99L)
  for (band in z$bands)
    expect_true(all(band[,2L] > band[,1L]))
  targets$y[2L] <- ranged$cykerub + .1
  expect_error(.np_conditional_strata_inference(ranged,x,y,g,targets,99L,.05,TRUE),
               "fitted response range")
})
