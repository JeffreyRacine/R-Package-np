test_that("automatic single-index inference follows the verified fitted direction", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(832)
  d <- data.frame(x = rnorm(92), z = runif(92))
  d$y <- d$x + .45 * d$z + rnorm(92, sd = .5)
  bw <- npindexbw(y ~ x + z, data = d, regtype = "ll", nmulti = 1L)
  request <- function(object, ...) {
    plot(object, ..., output = "data", center = "bias-corrected", errors = "bootstrap",
         neval = 12L, B = 399L, random.seed = 88L, band = "all")
  }
  payload <- function(x) x$panels[[1L]][c("grid", "values", "intervals")]
  before <- .Random.seed
  auto <- request(bw)
  explicit <- request(bw, direction.refit = TRUE)
  expect_equal(payload(auto), payload(explicit), tolerance = 1e-10)
  expect_true(all(grepl("selected automatically", summary(auto)$bands$conditioning)))
  fixed <- suppressWarnings(request(bw, direction.refit = FALSE))
  wild <- suppressWarnings(request(bw, bootstrap = "wild"))
  expect_equal(payload(wild), payload(explicit), tolerance = 1e-10)
  expect_null(fixed$inference[[1L]][["direction_refits"]])
  manual <- suppressWarnings(npindexbw(y ~ x + z, data = d, regtype = "ll",
    bws = c(bw$beta, bw$bw), bandwidth.compute = FALSE))
  expect_identical(manual$pmethod, "Manual")
  expect_equal(payload(suppressWarnings(request(manual))),
               payload(suppressWarnings(request(manual, direction.refit = FALSE))), tolerance = 1e-10)
  bw$fval <- bw$fval + 1
  expect_warning(saved <- request(bw), "Keeping the fitted direction fixed")
  expect_equal(payload(saved), payload(fixed), tolerance = 1e-10)
  expect_true(all(grepl("Keeping the fitted direction fixed", summary(saved)$bands$conditioning)))
  expect_identical(.Random.seed, before)
})

test_that("the Gaussian pilot differentiates a moving weighted fit", {
  x <- seq(-1,1,length.out=77L)
  y <- sin(5*x)+x^2
  h <- .28
  grid <- seq(-.95,.95,length.out=35L)
  for (p in 2:4) {
    level <- function(g) {
      u <- (x-g)/h
      stats::lm.wfit(outer(u,0:p,`^`),y,exp(-u^2/2))$coefficients[1L]
    }
    eps <- 1e-5
    ref <- vapply(grid,function(g)(level(g+eps)-level(g-eps))/(2*eps),numeric(1L))
    rows <- .np_index_moving_rows(x,grid,h,p)
    part <- .np_index_moving_rows(x,grid,h,p,y)
    expect_equal(as.numeric(rows%*%y),ref,tolerance=1e-7)
    expect_equal(as.numeric(rowSums(part)),ref,tolerance=1e-7)
    expect_lt(max(abs(rowSums(rows))),1e-11)
  }
})
