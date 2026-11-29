test_that("saved bandwidth refits reject competing model specifications", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(list(np.messages = FALSE))
  d <- data.frame(x = seq(.1, .9, length.out = 32L), z = cos(seq_len(32L)))
  d$y <- sin(d$x * 4) + d$z / 8
  for (family in c("npudens", "npudist", "npreg", "npcdens", "npcdist")) {
    fit <- get(family)
    select <- get(paste0(family, "bw"))
    one.sided <- family %in% c("npudens", "npudist")
    f <- if (one.sided) ~ x else y ~ x
    other <- if (one.sided) ~ z else y ~ z
    h <- if (family %in% c("npcdens", "npcdist")) c(.25, .3) else .25
    bw <- select(f, data = d, bws = h, bandwidth.compute = FALSE)
    ref <- fitted(fit(bws = bw))
    expect_error(fit(formula = other, bws = bw), "formula conflicts with the saved bandwidth")
    expect_error(fit(other, bws = bw), "positional formula.*saved bandwidth")
    expect_error(fit(f, bws = bw), "positional formula.*saved bandwidth")
    expect_identical(fitted(fit(formula = f, bws = bw)), ref)
    expect_identical(fitted(fit(formula = f, data = d, bws = h, bandwidth.compute = FALSE)), ref)
    expect_identical(fitted(fit(f, data = d, bws = h, bandwidth.compute = FALSE)), ref)
  }
})

test_that("saved regression formula checks preserve promises, terms and data inputs", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(list(np.messages = FALSE))
  d <- data.frame(x = 1:28 / 28, z = cos(1:28), y = sin(1:28))
  f <- y ~ x + z
  bw <- npregbw(f, data = d, bws = c(.2, .3), bandwidth.compute = FALSE)
  for (other in list(x ~ x + z, y ~ z + x, y ~ I(x) + z, y ~ stop("RHS was evaluated"))) {
    expect_error(npreg(bws = bw, formula = other), "formula conflicts with the saved bandwidth")
  }
  expect_error(npreg(bws = bw, formula = f, formula = y ~ x), "only one.*formula")
  expect_error(npreg(bws = bw, formula = "y ~ x + z"), "formula object")
  expect_error(npreg(bws = bw, formula = local(y ~ x + z)), "different environment")
  n <- 0L
  get.formula <- function() { n <<- n + 1L; f }
  expect_identical(fitted(npreg(bws = bw, formula = get.formula())), fitted(npreg(bws = bw)))
  expect_identical(n, 1L)
  bw.native <- npregbw(xdat = d[c("x", "z")], ydat = d$y,
                       bws = c(.2, .3), bandwidth.compute = FALSE)
  expect_error(npreg(bws = bw.native, formula = f), "has no stored formula")
  expect_error(npreg(bws = bw, formula = y ~ z, txdat = d[c("x", "z")], tydat = d$y),
               "formula conflicts with the saved bandwidth")
  expect_identical(fitted(npreg(bws = bw, data = d)), fitted(npreg(bws = bw)))
})

test_that("mode and semiparametric bandwidths reject a changed response or predictor role", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(list(np.messages = FALSE))
  i <- seq_len(36L)
  d <- data.frame(x = i / 36, z = cos(i), w = sin(i / 4),
                  y = sin(i), g = factor(rep(1:2, 18L)))
  for (family in c("npconmode", "npscoef", "npplreg")) {
    modal <- family == "npconmode"
    f <- if (modal) g ~ x else y ~ x | z
    h <- switch(family, npconmode = c(.25, .2), npscoef = .45,
                npplreg = matrix(c(.45, .45), nrow = 2L))
    fit <- get(family)
    select <- if (modal) npcdensbw else get(paste0(family, "bw"))
    bw <- select(f, data = d, bws = h, bandwidth.compute = FALSE)
    alternatives <- if (modal) list(g ~ w, y ~ x) else list(y ~ w | z, y ~ x | w, w ~ x | z)
    for (other in alternatives)
      expect_error(fit(formula = other, bws = bw), "formula conflicts with the saved bandwidth")
    expect_error(fit(f, bws = bw), "positional formula.*saved bandwidth")
    ref <- fit(bws = bw)
    named <- fit(bws = bw, formula = f)
    expect_identical(fitted(named), fitted(ref))
    expect_identical(fitted(fit(bws = bw, formula = f, data = d)), fitted(ref))
    expect_identical(fitted(fit(f, data = d, bws = h, bandwidth.compute = FALSE)), fitted(ref))
    expect_identical(predict(named, newdata = d[1:3, ]), predict(ref, newdata = d[1:3, ]))
    if (modal) {
      p <- fit(bws = bw, formula = f, probabilities = TRUE)
      expect_identical(p$probabilities, fit(bws = bw, probabilities = TRUE)$probabilities)
      expect_identical(predict(p, type = "prob", newdata = d[1:3, ]),
                       predict(fit(bws = bw, probabilities = TRUE), type = "prob", newdata = d[1:3, ]))
    }
  }
})
