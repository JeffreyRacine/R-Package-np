test_that("population intersection preserves events, exact groups and empty families", {
  f <- .np_population_limits
  x <- c(1,1,1,1,1+.Machine$double.eps,1,1)
  y <- c(2,1,1,3,2,1,2)
  lo <- c(-Inf,.3,.1,0,-1,.9,0)
  hi <- c(.9,1,.8,.7,.2,1,.1)
  g <- c(rep("a",5),"b","b")
  z <- f(lo,hi,TRUE,g,TRUE,y,x)
  expect_equal(z$restricted_lower, c(.3,.3,.3,.3,0,NA,NA))
  expect_equal(z$restricted_upper, c(.7,.7,.7,.7,.2,NA,NA))
  expect_identical(z$empty_set, g=="b")
  i <- c(7,2,5,3,6,1,4)
  expect_identical(f(lo[i],hi[i],TRUE,g[i],TRUE,y[i],x[i]),structure(z[i,], row.names=seq_along(i)))
  m <- f(lo,hi,TRUE,g,FALSE,y,x)
  expect_equal(m$restricted_lower,pmax(lo,0))
  expect_equal(m$restricted_upper,pmin(hi,1))
  expect_false(any(m$empty_set))
  expect_true(f(-2,-1,FALSE,1,FALSE)$empty_set)
  expect_true(f(1.2,2,TRUE,1,FALSE)$empty_set)
  expect_equal(f(-Inf,Inf,FALSE,1,FALSE)$restricted_upper,Inf)
  expect_error(f(NA,1,TRUE,1,FALSE),"complete")
  expect_error(f(1,0,TRUE,1,FALSE),"ordered")
})

test_that("saved extraction keeps original levels, endpoints, seed and plot intact", {
  panel <- .np_plot_data_panel(data.frame(x=1:3), "X",
    .np_plot_data_values(c(.1,.4,.8),"level"),
    .np_plot_data_intervals(list(pointwise=cbind(c(-.1,.1,.4),c(.5,.6,1.2))),
                            "level",.05,"f"),
    list(kind="curve",coordinates="eval_1"))
  p <- .np_plot_data("npudens",list(errors="asymptotic",center="estimate",
    gradients=FALSE,band="pointwise"),list(a=panel),
    .np_plot_data_target("level",quantity="density",label="density",inference_id="i"),
    list(i=list(errors="asymptotic",center="estimate")),list(f=list(scope="within panel")))
  old <- serialize(p,NULL)
  seed <- get0(".Random.seed",.GlobalEnv,inherits=FALSE)
  d <- np_plot_bounds(population=TRUE, p)
  expect_identical(seed,get0(".Random.seed",.GlobalEnv,inherits=FALSE))
  expect_identical(old,serialize(p,NULL))
  expect_identical(d[names(as.data.frame(p))],as.data.frame(p))
  expect_equal(d$restricted_lower,pmax(d$lower,0))
  expect_error(np_plot_bounds(p), "population")
  p$targets$quantity <- "gradient"
  expect_error(np_plot_bounds(population=TRUE, p),"population|target")
})
