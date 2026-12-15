test_that("a direct finite operator differentiates the empirical anchor", {
  z <- ordered(rep(1:3,3))
  w <- rep(1:3,each=3)
  y <- c(1,2,-1,1,-1,3,1,2,4)
  a <- .np_iv_fd_geometry(z)
  wrap <- function(x) {
    K <- outer(as.integer(x),as.integer(x),function(i,j)ifelse(i==j,1,.1))
    list(n=length(y),m=length(y),rows=function(i) K[i,,drop=FALSE])
  }
  S <- wrap(w)
  P <- wrap(z)
  make <- function(q).np_iv_fd_operator(a,S,P,q=q)
  o <- make(rep(1,9))
  for(tk in c(FALSE,TRUE)){
    model <- function(g) .np_iv_fd_system(g,tk,if(tk).1 else 3L,.5/o$L)
    sys <- model(o)
    est <- sys$state(y)
    expect_equal(mean(est$f),mean(y),tolerance=1e-10)
    expect_equal(est$e[1L],est$e[2L])
    v <- matrix(seq_along(y))
    expect_equal(sum(v*est$e),sum(sys$back(v)*y),tolerance=1e-10)
    h <- 1e-5
    perturb <- h*(seq_along(y)==3)
    score <- .np_iv_fd_score(o,sys,est,3L)
    fd <- (model(make(1+perturb))$state(y)$f-model(make(1-perturb))$state(y)$f)/(2*h)
    expect_equal(score$f,fd,tolerance=1e-8)
  }
})
