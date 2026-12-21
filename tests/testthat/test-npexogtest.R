test_that("finite exogeneity tests reproduce literal deleted markers and density spectrum", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(), add = TRUE)
  }
  i <- seq_len(96)
  z <- factor(ifelse(i %% 2L == 0L, "a", ifelse(i %% 3L, "b", "c")))
  w <- factor((i %% 8L) < 3L)
  y <- sin(i) + i %% 2L
  d <- data.frame(y, z, w)
  # Independent, explicitly deleted regression and indicator matrices.
  A <- outer(as.integer(z), as.integer(z), "==") * 1
  diag(A) <- 0
  Q <- diag(length(i)) - A / rowSums(A)
  J <- unname(model.matrix(~ w - 1))
  H <- unname(model.matrix(~ z - 1))
  e <- drop(Q %*% y)
  S <- drop(crossprod(J, e)) / sqrt(length(i))
  Z <- Q %*% J
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope), add = TRUE)
  set.seed(881L)
  xi <- matrix(rnorm(length(i) * 399L), nrow = length(i))
  reference <- t(Z) %*% (xi * e) / sqrt(length(i))
  tail <- (1 + sum(apply(abs(reference), 2L, max) >= max(abs(S)))) / 400
  before <- .Random.seed
  a <- npexogtest(y ~ z | w, data = d, method = "song-yuan",
                 calibration = "original", random.seed = 881L)
  b <- npexogtest(y, z, w, method = "song-yuan", statistic = "ks",
                 calibration = "original", random.seed = 881L)
  expect_identical(before, .Random.seed)
  expect_s3_class(a, "htest")
  expect_identical(a$calibration$rule, "original")
  # Zero process, positive variance. Each joint cell has balanced responses.
  z0 <- factor(rep(1:2, each = 60))
  w0 <- factor(rep(c(1, 2, 1, 2), c(40, 20, 20, 40)))
  y0 <- rep(c(-1, 1), 60)
  zero <- npexogtest(y0, z0, w0, method = "blundell-horowitz")
  expect_gt(zero$calibration$eigenvalue, 0)
  expect_equal(unname(zero$statistic), 0)
  expect_identical(zero$p.value, 1)
  expect_identical(npexogtest(y0, z0, w0, method = "song-yuan")$p.value, 1)
  expect_error(npexogtest(y0 * 1e-250, z0, w0, method = "blundell-horowitz"),
               "variance")
  expect_equal(unname(a$statistic), sum(colMeans(J) * S^2), tolerance = 1e-11)
  expect_equal(unname(b$statistic), max(abs(S)), tolerance = 1e-11)
  expect_identical(a$p.value, tail)
  expect_identical(b$p.value, tail)
  expect_equal(sum(a$rows.by.rank), length(y))
  expect_equal(sum(a$calibration$multipliers.by.rank), 399L)
  expect_equal(a$sample.rank, 2L)

  P <- crossprod(H, J) / length(i)
  U <- J - H %*% solve(crossprod(H), crossprod(H, J))
  gram <- crossprod((U %*% t(P)) * e) / length(i)
  spectrum <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
  bh <- npexogtest(y, z, w, method = "blundell-horowitz", calibration = "original")
  expect_equal(unname(bh$statistic), sum((P %*% S)^2), tolerance = 1e-11)
  expect_equal(bh$calibration$eigenvalue, spectrum[1L], tolerance = 1e-11)
  expect_lt(max(abs(spectrum[-1L])), 1e-12)
  expect_identical(before, .Random.seed)
  # For exact matching the refined residual is the orthogonal
  # within-cell projection. Use the same normal draws but account for
  # the diagonal of that projection in the multiplier variances.
  R <- diag(length(i)) - H %*% solve(crossprod(H), t(H))
  r <- drop(R %*% y)
  process <- drop(crossprod(J, r)) / sqrt(length(i))
  V <- (R %*% J) * (abs(r) / sqrt(diag(R)))
  draws <- crossprod(V, xi) / sqrt(length(i))
  expected <- (1 + sum(apply(abs(draws), 2L, max) >= max(abs(process)))) / 400
  sy <- npexogtest(y ~ z | w, data = d, method = "song-yuan", random.seed = 881L)
  expect_identical(sy$calibration$rule, "refined")
  expect_equal(unname(sy$statistic), sum(colMeans(J) * process^2), tolerance = 1e-11)
  expect_identical(sy$p.value, expected)
  density <- npexogtest(y, z, w, method = "blundell-horowitz")
  ev <- sum((V %*% t(P))^2) / length(i)
  expect_identical(density$calibration$rule, "refined")
  expect_equal(density$calibration$eigenvalue, ev, tolerance = 1e-11)
  expect_equal(density$p.value, 2 * pnorm(-sqrt(sum((P %*% process)^2) / ev)),
               tolerance = 1e-11)
  expect_identical(before, .Random.seed)
  invisible.shift <- y + c(.2, -.5, 1)[z]
  for (method in c("song-yuan", "blundell-horowitz")) {
    direct <- npexogtest(y, z, w, method = method)
    shifted <- npexogtest(invisible.shift, z, relevel(w, levels(w)[2L]), method = method)
    expect_equal(direct$statistic, shifted$statistic, tolerance = 1e-11)
    expect_equal(direct$p.value, shifted$p.value, tolerance = 1e-11)
  }
  d$y[4L] <- NA_real_
  expect_error(npexogtest(y ~ z | w, data = d, method = "song-yuan"), "missing")
  trimmed <- npexogtest(y ~ z | w, data = d, subset = i > 1,
                        na.action = na.omit, method = "song-yuan")
  expect_equal(trimmed$n, 94L)
  expect_equal(trimmed$retained, as.character(i[-c(1L, 4L)]))
  expect_identical(before, .Random.seed)
})

test_that("incompatible and unidentified routes fail before resampling", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(), add = TRUE)
  }
  i <- seq_len(40)
  y <- sin(i)
  z <- factor(i %% 2L)
  w <- factor(i %% 3L == 0L)
  sy <- "song-yuan"
  expect_error(npexogtest(y, z, w), "one numeric column")
  expect_error(npexogtest(y, z, w, method = sy, calibration = NULL), "calibration")
  expect_error(npexogtest(y, z, w, method = "song"), "in full")
  expect_error(npexogtest(y, z, w, method = sy, stat = stop("forced")), "unused")
  expect_error(npexogtest(y, z, w, method = sy, B = 1.2), "integer")
  # A single density direction is analytic, even when simulation
  # settings are supplied. They must not affect its reference law.
  analytic <- npexogtest(y, z, w, method = "blundell-horowitz",
                         calibration = "original", B = 3, random.seed = 7)
  expect_identical(analytic$calibration$tail$B, 0L)
  expect_equal(analytic$p.value, analytic$calibration$tail.check, tolerance = 1e-12)
  expect_s3_class(npexogtest(y, z, ordered(w), method = sy), "htest")
  expect_s3_class(npexogtest(y, i, w, method = sy), "htest")
  expect_error(npexogtest(y, factor(i == 1), w, method = sy), "at least two")
  expect_error(npexogtest(y, z, z, method = sy), "variance")
  expect_error(npexogtest(1 * (i %% 2L), z, w, method = sy), "variance")
  expect_error(npexogtest(y ~ z | w, data = data.frame(y, z), method = sy), "w")
  expect_error(npexogtest(y ~ z | z, method = sy), "distinct")
  expect_s3_class(npexogtest(y ~ z | w | i, method = sy), "htest")
  expect_error(npexogtest(y, z, factor(i %% 4L < 2), method = "blundell-horowitz"),
               "projection")

  # Reference from a separate matrix implementation on a fixed design.
  i <- 0:71
  zn <- ((i * 17) %% 73) / 72
  wn <- ((i * 13) %% 79) / 78
  yn <- cos(i * .31) + zn
  a <- npexogtest(yn, zn, wn, method = sy)
  b <- npexogtest(yn, zn, wn, method = "blundell-horowitz")
  expect_equal(unname(a$calibration$observed), c(.229491257846259, .0152374360864554),
               tolerance = 1e-8)
  expect_equal(as.numeric(b$statistic), .002567816819759, tolerance = 1e-8)
  expect_identical(a$calibration$rule, "refined")
  expect_identical(b$calibration$rule, "refined")
  expect_error(npexogtest(yn, zn, wn, method = sy, calibration = "refined",
                          control = list(h = .4)), "no smoothing")
  expect_error(npexogtest(yn, zn, wn, method = sy, calibration = "paper"),
               "calibration|original")
})

test_that("overlap and exact support are distinct from numerical rank", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(), add = TRUE)
  }
  z <- factor(rep(1:2, each = 60))
  w <- factor(rep(c(1, 2, 1, 2), c(59, 1, 1, 59)))
  y <- sin(seq_along(z))
  expect_warning(a <- npexogtest(y, z, w, method = "song-yuan", calibration = "original", B = 7L),
                 "over half the reference variance")
  expect_identical(a$support$count.rank, 2L)
  expect_equal(as.numeric(a$support$minority.counts), c(1, 1))
  expect_lt(a$support$score.effective.n, 3)
  expect_gt(a$support$max.score.share, 0.4)
  expect_equal(a$support$overlapping.rows, 120)
  expect_equal(a$support$gaussian.tail.floor, 0.15730, tolerance = 1e-4)
  expect_warning(b <- npexogtest(y, z, w, method = "blundell-horowitz", calibration = "original"),
                 "over half the reference variance")
  expect_equal(b$support$gaussian.tail.floor, 0.15038, tolerance = 1e-4)
  expect_gte(b$p.value, b$support$gaussian.tail.floor)
  d <- data.frame(y, z, w)
  names(d)[2L] <- "y"
  expect_error(npexogtest(y ~ z | w, data = d, method = "song-yuan"), "unique")
  expect_error(npexogtest(matrix(y), z, w, method = "song-yuan"), "vector")
  expect_error(npexogtest(as.Date(y, origin = "1970-01-01"), z, w,
                          method = "song-yuan"), "vector")
})
