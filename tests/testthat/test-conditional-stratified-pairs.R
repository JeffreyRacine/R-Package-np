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
