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
