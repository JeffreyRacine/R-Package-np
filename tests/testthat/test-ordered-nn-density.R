test_that("ordered NN density pilots follow original time order", {
  set.seed(307)
  x <- rnorm(76)
  b <- npudensbw(dat=data.frame(x),bws=13L,bwtype="adaptive_nn",bandwidth.compute=FALSE)
  a <- .np_udens_time_group_prepare(b,data.frame(x),"bias-corrected","fixed","symmetric-sd","all",4L,FALSE)
  g <- c(-.41,.18)
  plan <- list(sorted=x[a$order],order=a$order,kernel=a$kernel,
               rank=a$rank,ann=a$ann,grid=g)
  actual <- .np_udens_nn_two_scale(plan,rep.int(1L,length(x)),1/sqrt(2),donor.rows=TRUE)
  h <- vapply(x,function(t)sort(abs(x-t))[14],0.)
  expected <- vapply(seq_along(x),function(i)
    2*dnorm(g,x[i],h[i]/sqrt(2))-dnorm(g,x[i],h[i]),numeric(2))
  expect_equal(actual,expected,tolerance=1e-12)
  expect_identical(a$plot.block.selection$length,4L)
  expect_error(.np_udens_nn_two_scale(plan,rep(2L,length(x)),donor.rows=TRUE),"original sample")
  b <- npudensbw(dat=data.frame(x),bws=13L,bwtype="generalized_nn",bandwidth.compute=FALSE)
  expect_error(.np_udens_time_group_prepare(b,data.frame(x),"bias-corrected","geom","symmetric-sd","all",4L,FALSE),"ordered nearest-neighbour")
})

