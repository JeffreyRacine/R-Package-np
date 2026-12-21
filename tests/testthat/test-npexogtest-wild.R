test_that("Paired HLR and Lapenta-Lavergne retain observation-level contributions", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  }
  old <- options(np.messages = FALSE, np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  i <- 0:119
  j <- i %% 60
  z <- ((17*j) %% 61)/61
  x <- ((13*j) %% 67)/67
  w <- ((19*i) %% 127)/127
  y <- cos(i*.7) + z + .35*sin(2*pi*w)
  a <- data.frame(y, z, w, x, g = ordered(i %% 2))
  ll <- "lapenta-lavergne"
  hlr <- "hsiao-li-racine"
  set.seed(449L)
  seed <- .Random.seed
  expect_identical(formals(npexogtest)$B, 399L)
  bh <- "blundell-horowitz"
  for (rule in c("original","refined")) {
    a1 <- npexogtest(y,z,w,method=bh,calibration=rule,B=29L)
    a2 <- npexogtest(y,z,w,method=bh,calibration=rule,B=29L,
                     control=list(engine="operator"))
    expect_equal(a1$statistic,a2$statistic,tolerance=1e-9)
    expect_equal(a1$calibration$spectrum$trace,a2$calibration$spectrum$trace,
                 tolerance=1e-9)
    expect_equal(a1$support$max.trace.share,a2$support$max.trace.share,
                 tolerance=1e-9)
    expect_equal(a2$p.value,(1+a2$calibration$tail$exceed)/30)
    expect_identical(a2$calibration$engine,"operator")
    expect_equal(sum(a2$rows.by.rank),length(y))
  }
  expect_error(npexogtest(y,z,w,method=bh,control=list(engine="op")),"in full")
  expect_error(npexogtest(y,z,w,method=bh,control=list(eng="operator")),"engine")
  # Wide kernels and both types of conditioning variable.
  for (rule in c("refined","original")) for (ctrl in list(x,a$g)) {
    ctl <- if (rule=="original") list(b=if (is.factor(ctrl)) .8 else 1.3, h=.6) else list()
    run <- function(engine) npexogtest(y,z,w,x=ctrl,method=bh,B=29L,
      calibration=rule,control=c(ctl,list(engine=engine)))
    spec <- run("spectral")
    op <- run("operator")
    expect_equal(op$statistic,spec$statistic,tolerance=1e-9)
    expect_equal(op$calibration$spectrum$trace,spec$calibration$spectrum$trace,
                 tolerance=1e-9)
  }
  d <- list(z[1:30],x[1:30])
  cg <- .np_bho_fit(d,30L,NULL,limit=0L)
  direct <- .np_exog_k2_fit(d,30L)
  expect_identical(cg$solver,"CG")
  expect_equal(cg$qvar,direct$qvar,tolerance=1e-9)
  expect_equal(.np_bho_apply(cg,diag(30)),.np_exog_k2_apply(direct,diag(30)),
               tolerance=1e-9)
  # Balanced cell means. The observed form is zero with positive variance.
  cell <- expand.grid(z=1:3,w=1:3,rep=1:4)
  for (rule in c("original","refined")) {
    null <- suppressWarnings(npexogtest(c(-5,1,2,2)[cell$rep],cell$z,cell$w,
      method=bh,calibration=rule,B=29L,control=list(engine="operator")))
    expect_equal(null$p.value,1)
    expect_gte(null$statistic,0)
    expect_lt(null$statistic,1e-12*null$calibration$spectrum$trace)
  }
  expect_warning(expect_identical(.np_bho_score(-1e-16,1,1),0),"rounded to zero")
  expect_error(.np_bho_score(-1e-11,1,1),"unresolved")
  expect_error(.np_bho_score(-1e-16,1,1e-9),"unresolved")
  expect_identical(seed,.Random.seed)
  fit <- npexogtest(y ~ z | w | x, data = a)
  explicit <- npexogtest(y, z, w, x = x, method = hlr, B = 399L,
                         control = list(scale = "range"), calibration = "refined")
  expect_equal(fit$statistic, explicit$statistic)
  expect_identical(fit$p.value, explicit$p.value)
  expect_identical(fit$calibration$scale, "range")
  expect_identical(sum(fit$calibration$multipliers.by.rank), 399L)
  expect_equal(sum(fit$rows.by.rank), length(y))
  expect_equal(npexogtest(y, 7*z + 3, 11*w, x = .2*x)$statistic,
               fit$statistic, tolerance = 1e-8)
  # Changing response units must not change the joint calibration.
  tiny <- npexogtest(y*1e-14, z, w, x = x)
  expect_equal(tiny$statistic, fit$statistic, tolerance = 1e-9)
  expect_identical(tiny$p.value, fit$p.value)
  expect_warning(npexogtest(y, z, z, B = 39L), "no excluded instrument")
  # Dense observation-space reference for the default no-control scores.
  # Only some regression profiles repeat. The bootstrap is not the oracle.
  id <- 0:39
  zz <- (id %% 29)/28
  ww <- ((17*id) %% 41)/40
  yy <- cos(id*.31) + .3*ww
  std <- function(t) {
    t <- t - mean(t)
    t/sqrt(mean(t^2))
  }
  gram <- function(t, h) exp(-.5*(outer(t, t, "-")/h)^2)
  n <- length(yy)
  Q <- qr.Q(qr(cbind(1, zz, zz^2, zz^3)))
  P <- diag(n) - tcrossprod(Q)
  J <- gram(zz, .5*n^(-.2)) + gram(std(zz), n^(-.2))
  L <- P %*% solve(diag(n) + P %*% J %*% P, P)
  a0 <- drop(L %*% yy)
  kernels <- list(broad = gram(ww, .2) + .5*gram(std(ww), .5),
                  fine = gram(std(ww), .2))
  ref <- vapply(kernels, function(K) {
    M <- L %*% K %*% t(L)
    den <- sqrt(sum(diag(M)*a0^2))
    diag(M) <- 0
    sum(a0*(M %*% a0))/den
  }, numeric(1L))
  # Equal D profiles have different instruments and outcomes.
  for (compress in c(FALSE, TRUE)) {
    options(np.profile.compress = compress)
    gold <- npexogtest(yy, zz, ww, B = 39L)
    expect_equal(gold$calibration$components, ref, tolerance = 1e-9)
    small <- npexogtest(yy*1e-14, zz, ww, B = 39L)
    expect_equal(small$statistic, gold$statistic, tolerance = 1e-9)
    expect_identical(small$p.value, gold$p.value)
    big <- yy + 1e10
    shifted <- npexogtest(big, zz, ww, B = 39L)
    rounded <- npexogtest(big - 1e10, zz, ww, B = 39L)
    expect_equal(shifted$statistic, rounded$statistic, tolerance = 1e-9)
    expect_identical(shifted$p.value, rounded$p.value)
    h <- npexogtest(y ~ z | w | x + g, data = a, B = 73L,
                    control = list(scale = "as-is"))
    expect_equal(h$p.value, 5/74)
    expect_equal(sum(h$rows.by.rank), length(y))
    expect_equal(length(h$support$blocks), 2L)
    # Independent dense reference, including the projected diagonal
    # for HLR and transpose of the normalized smoother for LR.
    for (s in c("bc","lr","icm")) {
      f <- npexogtest(y, z, w, x = x, method = ll, statistic = s,
                      B = 73L)
      expect_identical(f$calibration$rule, "refined")
      v <- plogis(scale(cbind(w,x)))
      K <- Reduce("*",lapply(as.data.frame(scale(v)),function(a) {
        u <- pi * outer(a,a,"-")
        ifelse(u==0,1,sin(u)/u)
      }))
      design <- sweep(cbind(z,x),2L,f$calibration$bandwidth,"/")
      H <- exp(-as.matrix(stats::dist(design))^2/2)
      H <- H/rowSums(H)
      e <- y-H%*%y
      q <- switch(s,bc=e-H%*%e,lr=e-crossprod(H,e),icm=e)
      expect_equal(as.numeric(f$statistic),sum(q*(K%*%q))/length(y),tolerance=1e-10)
      g <- npexogtest(y,z,1000*w+20,x=3-2*x,method=ll,statistic=s,B=73L)
      expect_equal(f$statistic,g$statistic,tolerance=1e-10)
      expect_identical(f$p.value,g$p.value)
      expect_equal(sum(f$rows.by.rank), length(y))
      expect_equal(sum(f$calibration$grid.by.rank), 31)
    }
    expect_identical(.Random.seed, seed)
  }
  expect_error(npexogtest(y, z, w, method = "hsiao"), "in full")
  expect_error(npexogtest(y, z, w, calibration = "original"), "requires refined")
  expect_error(npexogtest(y, z, w, B = 1), "integer")
  expect_error(npexogtest(y, z, w, statistic = "cvm"), "statistic")
  expect_error(npexogtest(y, z, w, control = list(scale = "rang")), "in full")
  expect_error(npexogtest(y, z, w, x = z), "rank deficient")
  expect_error(npexogtest(y, z, w, x = w), "residual instrument")
  expect_error(npexogtest(y, z, w, method = ll), "choose statistic")
  expect_error(npexogtest(y, z, w, x = x, method = ll, statistic = "bc",
                          calibration = "original"), "refined")
  plain <- npexogtest(y,z,w,method=ll,statistic="bc",B=9L)
  adj <- npexogtest(y,z,w,method=ll,statistic="bc",calibration="refined",B=9L)
  expect_identical(plain$calibration$mark.scale,"as-is")
  expect_identical(adj$calibration$mark.scale,"standardized")
  expect_identical(plain$calibration$aicc,adj$calibration$aicc)
  adjust <- function(v,rule="refined")
    npexogtest(y,z,v,method=ll,statistic="bc",calibration=rule,B=9L)
  for (v in list(-1000*w,w*1e-12,w+1e8)) {
    h <- adjust(v)
    expect_equal(adj$statistic,h$statistic,tolerance=1e-7)
    expect_identical(adj$p.value,h$p.value)
  }
  binary <- as.numeric(w>.6)
  expect_warning(o1 <- adjust(binary,"original"),"binary w")
  expect_warning(o2 <- adjust(binary),"binary w")
  expect_equal(o1$statistic,o2$statistic,tolerance=1e-10)
  expect_identical(o1$p.value,o2$p.value)
  expect_warning(adjust(c(w[-1],1e6)),"central half")
  expect_error(adjust(w+1000,"original"),"refined")
  expect_error(npexogtest(y,z,w,x=data.frame(x,g=a$g),method=ll,
                          statistic="bc"), "one numeric control")
  expect_error(npexogtest(y, z, w, method = "blundell-horowitz",
                          calibration = "original", control = list(draws = 100L)), "incompatible")
  # The finest candidate has insufficient residual degrees of freedom.
  # The error arises in a rank-owned task. Verify subsequent pool reuse.
  expect_error(npexogtest(y[1:20], 1:20, w[1:20], x = x[1:20],
                          calibration = "refined", method = ll, statistic = "lr"),
               "AICc trace")
  expect_s3_class(npexogtest(y, z, w, B = 2L), "htest")
  expect_identical(.Random.seed, seed)
})
