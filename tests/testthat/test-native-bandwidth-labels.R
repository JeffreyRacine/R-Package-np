test_that("new native bandwidths publish consistent names for their training roles", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves())
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(np.messages = FALSE)
  withr::local_seed(904L)
  X <- seq(.04, .96, length.out = 45L)
  Y <- sin(4 * X) + rnorm(length(X), sd = .1)
  Z <- runif(length(X))
  group <- factor(Y > median(Y))
  rb <- npregbw(xdat = X, ydat = Y, bws = .3, bandwidth.compute = FALSE)
  fit <- npreg(rb)
  g <- X[1:5]
  expect_identical(as.numeric(predict(fit, newdata = data.frame(X = g))),
                   as.numeric(predict(fit, exdat = g)))
  expect_error(predict(fit, newdata = data.frame(xdat = g)), "must include columns 'X'")
  # A stored training identity remains authoritative on subsequent prediction.
  previous <- npregbw(xdat = data.frame(xdat = X), ydat = Y,
                      bws = .3, bandwidth.compute = FALSE)
  previous.fit <- npreg(unserialize(serialize(previous, NULL)))
  expect_identical(as.numeric(predict(previous.fit, newdata = data.frame(xdat = g))),
                   as.numeric(predict(previous.fit, exdat = g)))
  expect_error(predict(previous.fit, newdata = data.frame(X = g)), "must include columns 'xdat'")
  ix <- suppressWarnings(npindexbw(xdat = X, ydat = Y, bws = c(1, .3), bandwidth.compute = FALSE))
  for (bw in list(rb, ix)) {
    expect_identical(bw$xnames, "X")
    expect_identical(bw$varnames$x, "X")
    expect_identical(names(bw$xdati$iord), "X")
    expect_identical(names(bw$dati$x$all.lev), "X")
  }
  for (select in list(npcdensbw, npcdistbw)) {
    bw <- select(xdat = X, ydat = group, bws = c(.2, .3), bandwidth.compute = FALSE)
    expect_identical(c(bw$xnames, bw$ynames), c("X", "group"))
    expect_identical(names(bw$ydati$iuno), "group")
    expect_identical(bw$ydati$all.lev[[1L]], levels(group))
  }
  sb <- npscoefbw(xdat = X, ydat = Y, zdat = Z, bws = .3, bandwidth.compute = FALSE)
  expect_identical(c(sb$xnames, sb$znames), c("X", "Z"))
  pb <- npplregbw(xdat = X, ydat = Y, zdat = Z, bws = matrix(.3, 2, 1),
                  bandwidth.compute = FALSE)
  expect_identical(c(pb$bw[[2L]]$xnames, pb$bw[[2L]]$ynames), c("Z", "X"))
  expect_identical(names(pb$bw[[2L]]$xdati$iord), "Z")
})
