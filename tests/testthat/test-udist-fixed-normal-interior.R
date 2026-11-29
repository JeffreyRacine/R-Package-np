test_that("whole-line fixed CDF normal intervals use the requested signed-donor scale", {
  d <- data.frame(x = seq(-1, 1, length.out = 67L)^3)
  g <- data.frame(x = c(-.22, 0, .15))
  h <- .27
  b <- npudistbw(dat = d, bws = h, ckertype = "uniform", bandwidth.compute = FALSE)
  prepare <- function(method, law = NULL, calibration = NULL, bandwidth = b)
    .np_udist_orthant_prepare(bandwidth, d, "bias-corrected", method, law, calibration, "pmzsd")
  main <- punif(outer(g$x, d$x, "-") / h, -1, 1)
  A <- 2 * main - punif(outer(g$x, d$x, "-") / (sqrt(2) * h), -1, 1)
  count <- .np_with_seed(712L, rmultinom(99L, nrow(d), rep(1/nrow(d), nrow(d))))
  for (method in c("asymptotic", "bootstrap")) {
    gaussian <- identical(method, "asymptotic")
    state <- prepare(method, if (!gaussian) "inid")
    result <- .np_with_seed(712L, .np_udist_orthant_inference(state, g, .05, 99L, "pointwise"))
    expect_length(state$kernels, 2L)
    expect_equal(result$original.center, rowMeans(main), tolerance = 2e-13)
    expect_equal(result$center, rowMeans(A), tolerance = 2e-13)
    expected <- if (gaussian) apply(A, 1L, sd)/sqrt(nrow(d)) else apply(A %*% count/nrow(d), 1L, sd)
    expect_equal(result$se, expected, tolerance = 2e-13)
    expect_identical(result$settings$draws, if (gaussian) 0L else 99L)
    expect_error(.np_udist_orthant_inference(state, data.frame(x = -1), .05, 99L, "pointwise"), "10th and 90th")
    expect_error(.np_udist_orthant_inference(state, g, .05, 99L, "simultaneous"), "pointwise")
  }
  expect_error(prepare("bootstrap", "fixed"), "orthant-envelope")
  expect_error(prepare("bootstrap", "inid", "asymmetric-sd"), "orthant-envelope")
  bounded <- npudistbw(dat=d, bws=h, ckertype="epanechnikov", ckerorder=4L, ckerbound="fixed", ckerlb=-2, ckerub=2, bandwidth.compute=FALSE)
  expect_error(prepare("asymptotic", bandwidth=bounded), "orthant-envelope")
})

test_that("known-support scalar CDF intervals use normalized donors at both fitted scales", {
  d <- data.frame(x = seq(.05, .94, length.out = 67L)^1.5)
  g <- data.frame(x = c(.14, .4, .61))
  for (kernel in c("gaussian", "epanechnikov", "uniform")) {
    for (limits in list(c(0, 1), c(0, Inf), c(-Inf, 1))) {
      h <- .32
      b <- npudistbw(dat=d, bws=h, ckertype=kernel, ckerbound="fixed",
                     ckerlb=limits[1L], ckerub=limits[2L], bandwidth.compute=FALSE)
      cdf <- switch(kernel, gaussian=pnorm, uniform=function(q) punif(q, -1, 1),
                    epanechnikov=function(q) { v <- pmax(-1, pmin(1, q / sqrt(5))); .5 + .25*v*(3-v^2) })
      rows <- function(s) {
        low <- cdf((limits[1L]-d$x)/s)
        mass <- cdf((limits[2L]-d$x)/s) - low
        t(vapply(g$x, function(v) (cdf((v-d$x)/s)-low)/mass, numeric(nrow(d))))
      }
      main <- rows(h)
      A <- 2 * main - rows(sqrt(2) * h)
      for (method in c("asymptotic", "bootstrap")) {
        boot <- method == "bootstrap"
        state <- .np_udist_orthant_prepare(b, d, "bias-corrected", method, if (boot) "inid", NULL, "pmzsd")
        result <- .np_with_seed(412L, .np_udist_orthant_inference(state,g,.05,99L,"pointwise"))
        ct <- .np_with_seed(412L, rmultinom(99L,nrow(d),rep(1/nrow(d),nrow(d))))
        sd.ref <- if (boot) apply(A %*% ct/nrow(d),1L,sd) else apply(A,1L,sd)/sqrt(nrow(d))
        expect_equal(result$original.center,rowMeans(main),tolerance=2e-12)
        expect_equal(result$center,rowMeans(A),tolerance=2e-12)
        expect_equal(result$se,sd.ref,tolerance=2e-12)
        expect_identical(result$settings$draws,if (boot) 99L else 0L)
      }
    }
  }
  for (mode in c("range","beta")) {
    b <- if (mode == "range") npudistbw(dat=d,bws=.32,ckerbound="range",bandwidth.compute=FALSE) else
      npudistbw(dat=d,bws=.32,ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
    expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"orthant-envelope")
  }
})

test_that("fully covered uniform donors cannot supply a pointwise normal CDF scale", {
  for (offset in c(0, 5)) {
    s <- if (offset == 0) 1 else 2
    # Extreme donor distances are 7/8 and 3/4 in the unit interval.
    d <- data.frame(x = offset + s * seq(1/8, 3/4, length.out = 65L))
    lo <- offset
    hi <- offset + s
    make <- function(h, kernel = "uniform", upper = hi)
      npudistbw(dat=d, bws=h*s, ckertype=kernel, ckerbound="fixed",
                ckerlb=lo, ckerub=upper, bandwidth.compute=FALSE)
    normal <- function(b, law)
      .np_udist_orthant_prepare(b, d, "bias-corrected",
        if (law == "inid") "bootstrap" else "asymptotic",
        if (law == "inid") law, NULL, "pmzsd")
    for (law in c("gaussian", "inid")) {
      expect_error(normal(make(7/8), law), "positive variance")
      expect_error(normal(make(1.25), law), "positive variance")
      expect_length(normal(make(7/8 - 1/128), law)$kernels, 2L)
      expect_length(normal(make(1.25, upper=Inf), law)$kernels, 2L)
      expect_length(normal(make(1.25, "epanechnikov"), law)$kernels, 2L)
    }
    protected <- .np_udist_orthant_prepare(make(1.25), d, "bias-corrected",
                                            "asymptotic", NULL, NULL, "pointwise")
    expect_length(protected$kernels, 3L)
  }
})
