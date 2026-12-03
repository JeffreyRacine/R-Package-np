test_that("joint uncertainty follows complete response refits at fixed tuning", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  set.seed(768390)
  n <- 48L
  d <- data.frame(z=runif(n),u=factor(rep(letters[1:3],length.out=n)),
                  x=rnorm(n),v=rnorm(n))
  d$y <- .8*d$x-.35*d$v+sin(4*d$z)+rnorm(n)
  new <- d[c(4,9,4,7,2),]
  new$z[2] <- NA
  variances <- .2+d$z
  for (type in c("fixed","generalized_nn","adaptive_nn")) {
    b <- npplregbw(y~x+v|z+u,data=d,bws=c(if(type=="fixed") .3 else 12,.25),
                   plmethod="joint.cv",bandwidth.compute=FALSE,bwtype=type,regtype="lp",degree=1)
    fit <- npplreg(b,se=TRUE,error.variance=variances)
    out <- predict(fit,newdata=new,se.fit=TRUE)
    oracle <- vapply(seq_len(n),function(i) {
      dd <- d
      dd$y <- as.double(seq_len(n)==i)
      rr <- npplreg(b,data=dd)
      c(coef(rr),predict(rr,newdata=new))
    },numeric(2+nrow(new)))
    map <- fit$inference$map
    expect_equal(unname(map),unname(oracle[1:2,]),tolerance=1e-10)
    expect_equal(unname(vcov(fit)),unname(tcrossprod(sweep(oracle[1:2,],2L,sqrt(variances),"*"))),tolerance=1e-10)
    expect_equal(unname(out$se.fit),unname(sqrt(drop((oracle[-(1:2),]^2)%*%variances))),tolerance=1e-10)
    gg <- predict(fit,ezdat=new[c("z","u")],type="g",se.fit=TRUE)
    gmap <- oracle[-(1:2),] - as.matrix(new[c("x","v")]) %*% oracle[1:2,]
    expect_equal(unname(gg$se.fit),unname(sqrt(drop((gmap^2)%*%variances))),tolerance=1e-10)
    expect_equal(gg$fit,unname(out$fit-drop(as.matrix(new[c("x","v")])%*%coef(fit))),tolerance=1e-10)
    expect_identical(is.na(out$fit),is.na(new$z))
    expect_equal(unname(coef(fit,se=TRUE)),unname(sqrt(diag(vcov(fit)))))
    limits <- predict(fit,newdata=new,interval="simultaneous")
    expect_equal(limits[,3]-limits[,1],qnorm(1-.05/(2*4))*out$se.fit)
  }
  fit <- npplreg(b,se=TRUE,newdata=new)
  expect_equal(se(fit),predict(fit,newdata=new,se.fit=TRUE)$se.fit)
  expect_equal(predict(fit,interval="confidence"),predict(fit,newdata=new,interval="confidence"))
  expect_lt(confint(fit,"x")[1],coef(fit)[["x"]])
  expect_error(npplreg(b,se=TRUE,error.variance=-1),"nonnegative")
  expect_error(npplreg(b,error.variance=1),"requires se")
  selected <- npplregbw(y~x+v|z+u,data=d,plmethod="joint.cv",
      regtype="lp",degree=1,nomad.opts=list(MAX_BB_EVAL=3L))
  expect_error(npplreg(selected,se=TRUE),"independent")
  held <- d
  held$y <- held$y+rnorm(n)
  expect_true(is.finite(vcov(npplreg(selected,data=held,se=TRUE))[1L]))
})

test_that("joint search releases its progress owner when refinement is interrupted", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = TRUE)
  on.exit(options(old), add = TRUE)
  activity <- .np_progress_bandwidth_activity_step
  interrupt <- structure(list(message = "joint heartbeat interruption", call = NULL),
                         class = c("interrupt", "condition"))
  testthat::local_mocked_bindings(
    .np_progress_is_interactive = function() TRUE,
    .np_progress_bandwidth_activity_step = function(...) {
      if (identical(.np_progress_runtime$bandwidth_state$label, "Refining bandwidth"))
        stop(interrupt)
      activity(...)
    }
  )
  set.seed(39982)
  n <- 48L
  d <- data.frame(z = runif(n), u = factor(rep(1:2,n/2)), x = rnorm(n))
  d$y <- d$x + sin(4*d$z) + rnorm(n)
  failed <- tryCatch(suppressMessages(npplregbw(y~x|z+u, data=d, plmethod="joint.cv",
    bandwidth.compute=TRUE, bws=c(.25,.3), search.engine="nomad+powell",
    nomad.opts=list(MAX_BB_EVAL=3L), powell.maxeval=5L)), interrupt=identity)
  expect_s3_class(failed, "interrupt")
  expect_null(.np_progress_registry$active_id)
  expect_null(.np_progress_runtime$bandwidth_state)
})

test_that("structural joint limits contain the saturated categorical reference", {
  set.seed(19277)
  n <- 103L
  d <- data.frame(x = rnorm(n), v = rnorm(n), f = factor(sample(letters[1:3], n, TRUE)),
                  z = ordered(sample(1:2, n, TRUE)), y = rnorm(n))
  d <- d[!(d$f == "c" & d$z == "2"), ]
  b <- npplregbw(y ~ x + v | f + z, data = d, plmethod = "joint.cv",
                 nmulti = 1L, nomad.opts = list(MAX_BB_EVAL = 11L))
  fit <- npplreg(b)
  independent <- lm(y ~ 0 + interaction(f, z, drop = TRUE) + x + v, data = d)
  mat <- model.matrix(independent)
  ib <- match(c("x", "v"), names(coef(independent)))
  query <- d[c(3L, 7L, 11L), ]
  for (var in list(NULL, seq(.25, 1.4, length.out = nrow(d)))) {
    covariance <- if (is.null(var)) vcov(independent) else {
      a <- solve(crossprod(mat), t(mat))
      tcrossprod(sweep(a, 2L, sqrt(var), "*"))
    }
    df <- if (is.null(var)) df.residual(independent) else Inf
    ci <- confint(fit, target = "structural", error.variance = var)
    h <- qt(.975, df) * sqrt(diag(covariance)[ib]) +
      abs(unname(coef(fit)) - unname(coef(independent)[ib]))
    expect_equal(unname(ci[, 2L]), unname(coef(fit) + h), tolerance = 1e-11)
    for (type in c("mean", "g")) {
      weights <- mat[c(3L,7L,11L), , drop = FALSE]
      if (type == "g") weights[, ib] <- 0
      reference <- drop(weights %*% coef(independent))
      sd <- sqrt(rowSums((weights %*% covariance) * weights))
      out <- predict(fit, newdata = query, type = type, target = "structural",
                     interval = "simultaneous", error.variance = var)
      half <- abs(out[,1L] - reference) + qt(1-.05/6, df) * sd
      expect_equal(as.numeric(out[,2L]), as.numeric(out[,1L] - half), tolerance = 1e-11)
      expect_equal(as.numeric(out[,3L]), as.numeric(out[,1L] + half), tolerance = 1e-11)
      expect_equal(predict(b, newdata = query, type = type, target = "structural",
                           interval = "simultaneous", error.variance = var), out)
    }
  }
  novel <- query[1L, , drop = FALSE]
  novel$f <- factor("c", levels = levels(d$f))
  novel$z <- ordered("2", levels = levels(d$z))
  outside <- suppressWarnings(predict(fit, newdata = novel, target = "structural", interval = "confidence"))
  expect_true(all(is.na(outside[,2:3])))
})

test_that("saved positive-degree signed research objects retain the public guard", {
  set.seed(731)
  d <- data.frame(y = rnorm(40), x = rnorm(40), z = runif(40))
  b <- npplregbw(y ~ x | z, data = d, bws = .2, bandwidth.compute = FALSE,
                 regtype = "ll", plmethod = "joint.cv")
  f <- npplreg(b)
  b$smoother$ckerorder <- 4L
  f$bws <- b
  expect_error(npplreg(b), "higher-order joint kernels")
  expect_error(predict(f, newdata = d[1:3, ]), "higher-order joint kernels")
  expect_error(npplreghat(b, output = "matrix"), "higher-order joint kernels")
})

test_that("structural joint inference uses exact replicated numeric smoothing values", {
  set.seed(917)
  n <- 160L
  d <- data.frame(years = sample(8:15, n, TRUE), f = factor(sample(c("a","b"), n, TRUE)),
                  x = rnorm(n), y = rnorm(n))
  b <- npplregbw(y ~ x | years + f, data = d, bws = c(1.4,.18),
                 plmethod = "joint.cv", bandwidth.compute = FALSE)
  fit <- npplreg(b)
  m <- lm(y ~ 0 + interaction(years, f, drop = TRUE) + x, data = d)
  ci <- confint(fit, target = "structural")
  half <- abs(coef(fit) - coef(m)["x"]) + qt(.975, df.residual(m)) * sqrt(vcov(m)["x","x"])
  expect_equal(unname(ci[1, ]), as.numeric(coef(fit) + c(-1,1)*half))
  grid <- d[1:2, , drop = FALSE]
  grid$years[2] <- grid$years[1] + 8*.Machine$double.eps*grid$years[1]
  grid$f <- grid$f[rep(1,2)]
  lim <- predict(fit, newdata = grid, target = "structural", interval = "confidence")
  expect_identical(rownames(lim), rownames(grid))
  expect_identical(attr(lim, "target"), "structural")
  expect_identical(attr(lim, "coverage"), "pointwise")
  expect_true(all(is.finite(lim[1, ])))
  expect_true(is.finite(lim[2,1]) && all(is.na(lim[2,2:3])))
  d$years <- runif(n)
  one <- npplreg(y ~ x | years + f, data = d, plmethod = "joint.cv",
                 bws = c(.2,.18), bandwidth.compute = FALSE)
  expect_error(confint(one, target = "structural"), "within-stratum variation")
})

test_that("joint structural predictions accept native vectors", {
  set.seed(329)
  z <- factor(rep(1:3, 26))
  x <- rnorm(length(z))
  y <- x + rnorm(length(z))
  b <- npplregbw(xdat = x, ydat = y, zdat = z, bws = .1,
                 plmethod = "joint.cv", bandwidth.compute = FALSE)
  f <- npplreg(b)
  ix <- seq_len(5L)
  for (type in c("mean", "g")) {
    interval <- function(ex, ez) predict(f, exdat = ex, ezdat = ez, type = type,
                               interval = "confidence", target = "structural")
    expect_equal(interval(x[ix], z[ix]), interval(data.frame(x = x[ix]), data.frame(z = z[ix])))
  }
})
