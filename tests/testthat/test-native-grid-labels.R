test_that("native evaluation and fitted predictor names follow their own inputs", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves())
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(np.messages = FALSE)
  withr::local_seed(904L)
  X <- seq(.04, .96, length.out = 45L)
  Y <- sin(4 * X) + rnorm(length(X), sd = .1)
  Z <- runif(length(X))
  group <- factor(Y > median(Y))
  x_grid <- seq(.23, .7, length.out = 8L)
  y_grid <- rev(x_grid)
  z_grid <- x_grid
  d <- data.frame(X, Y, Z, group)
  b <- npregbw(Y ~ X, data = d, bws = .3, bandwidth.compute = FALSE)
  native <- npregbw(xdat = X, ydat = Y, bws = .3, bandwidth.compute = FALSE)
  fetch <- function(...) (function() npreg(b, ...))()
  for (fit in list(npreg(b, exdat = x_grid), fetch(exdat = x_grid),
                   npreg(native, exdat = x_grid),
                   npreg(Y ~ X, data = d, exdat = x_grid, bws = .3, bandwidth.compute = FALSE),
                   npreg(bws = native, txdat = X, tydat = Y, exdat = x_grid))) {
    expect_identical(fit$eval[["x_grid", exact = TRUE]], x_grid)
  }
  expect_identical(names(npreg(b, newdata = data.frame(X = x_grid))$eval), "X")
  expect_identical(names(npreg(b, exdat = d$X)$eval), "d$X")
  expect_identical(names(do.call(npreg, list(b, exdat = x_grid))$eval), "exdat")
  expect_identical(names(npreg(b, exdat = data.frame(custom = x_grid))$eval), "custom")
  calls <- 0L
  value <- function() { calls <<- calls + 1L; x_grid }
  expect_identical(names(npreg(b, exdat = value())$eval), "value()")
  expect_identical(calls, 1L)
  # The evaluation vector owns its display label; the fitted role still
  # establishes the identity of the unconditional training frame.
  u <- npudensbw(dat = X, bws = .3, bandwidth.compute = FALSE)
  v <- npudistbw(dat = X, bws = .3, bandwidth.compute = FALSE)
  z <- X
  expect_identical(names(npudens(u, tdat = z)$eval), "X")
  expect_identical(names(npudist(v, tdat = z)$eval), "X")
  expect_identical(names(npudens(u, edat = x_grid)$eval), "x_grid")
  expect_identical(names(npudist(v, edat = x_grid)$eval), "x_grid")
  expect_identical(names(npksum(u, txdat = X, exdat = x_grid)$eval), "x_grid")
  expect_identical(names(npksum(.3, txdat = X, exdat = x_grid)$eval), "exdat")
  cb <- npcdensbw(xdat = X, ydat = Y, bws = c(.3, .3), bandwidth.compute = FALSE)
  db <- npcdistbw(xdat = X, ydat = Y, bws = c(.3, .3), bandwidth.compute = FALSE)
  for (fit in list(npcdens(cb, exdat = x_grid, eydat = y_grid),
                   npcdist(db, exdat = x_grid, eydat = y_grid))) {
    expect_identical(names(fit$xeval), "x_grid")
    expect_identical(names(fit$yeval), "y_grid")
  }
  for (estimate in list(npcdens, npcdist)) {
    from.formula <- estimate(Y ~ X, data = d, exdat = x_grid, eydat = y_grid,
                             bws = c(.3, .3), bandwidth.compute = FALSE)
    from.native <- estimate(txdat = X, tydat = Y, exdat = x_grid, eydat = y_grid,
                            bws = c(.3, .3), bandwidth.compute = FALSE)
    for (fit in list(from.formula, from.native)) {
      expect_identical(fit$xeval[["x_grid", exact = TRUE]], x_grid)
      expect_identical(fit$yeval[["y_grid", exact = TRUE]], y_grid)
    }
  }
  materialized <- do.call(npcdens, list(txdat = X, tydat = Y, bws = c(.3, .3),
                                        bandwidth.compute = FALSE))
  expect_identical(names(materialized$xeval), materialized$bws$xnames)
  expect_identical(names(materialized$yeval), materialized$bws$ynames)
  with.bandwidth <- do.call(npcdens, list(bws = cb, txdat = X, tydat = Y))
  expect_identical(names(with.bandwidth$xeval), "txdat")
  expect_identical(names(with.bandwidth$yeval), "tydat")
  expect_identical(names(npqreg(db, exdat = x_grid)$xeval), "x_grid")
  mb <- npcdensbw(group ~ X, data = d, bws = c(.2, .3), bandwidth.compute = FALSE)
  mf <- npconmode(mb, newdata = d[1:8, ])
  expect_identical(names(mf$yeval), "group")
  expect_identical(levels(mf$yeval[[1L]]), levels(group))
  sb <- npscoefbw(xdat = X, ydat = Y, zdat = Z, bws = .3, bandwidth.compute = FALSE)
  sc <- npscoef(sb, exdat = x_grid, ezdat = z_grid)
  expect_identical(names(sc$eval), c("exdat", "ezdat"))
  expect_identical(names(sc$eval$exdat), "x_grid")
  expect_identical(names(sc$eval$ezdat), "z_grid")
  no.z <- npscoefbw(xdat = X, ydat = Y, bws = .3, bandwidth.compute = FALSE)
  expect_identical(names(npscoef(no.z, txdat = X, tydat = Y, exdat = x_grid)$eval), "x_grid")
  pb <- npplregbw(xdat = X, ydat = Y, zdat = Z, bws = matrix(.3, 2, 1),
                  bandwidth.compute = FALSE)
  pf <- npplreg(pb, exdat = x_grid, ezdat = z_grid, se = TRUE)
  expect_identical(c(names(pf$evalx), names(pf$evalz)), c("x_grid", "z_grid"))
  expect_identical(names(pf$xcoef), "x_grid")
  expect_identical(names(pf$xcoeferr), "x_grid")
  expect_identical(dimnames(pf$xcoefvcov), list("x_grid", "x_grid"))
})

test_that("only the public caller supplies the MPI result's grid label", {
  withr::local_options(npRmpi.autodispatch.context = TRUE)
  id <- "test-native-grid-label-owner"
  expect_false(exists(id, envir = .npRmpi_invocations, inherits = FALSE))
  payload <- .npRmpi_invocation_frame(id, create = TRUE)
  on.exit(.npRmpi_invocation_drop(id), add = TRUE)
  fit <- structure(list(eval = data.frame(edat = 1:3)), class = "npdensity")
  call <- quote(npudens(edat = .__npRmpi_autod_edat_2))
  vectors <- list(edat = TRUE)
  expect_identical(.np_restore_grid_names(fit, call, payload, vectors), fit)
  local.fit <- .np_restore_grid_names(fit, call, environment(), vectors)
  expect_identical(names(local.fit$eval), ".__npRmpi_autod_edat_2")
})
