test_that("paired slope maps share a draw family and distinguish scale from SE", {
  x <- seq(0,1,length.out=140)
  d <- data.frame(x=x,y=x+exp(-200*(x-.5)^2)+.17*sin(seq_along(x)))
  b <- npregbw(y~x,data=d,regtype="lp",degree=2L,bernstein.basis=TRUE,
               bws=.05,bwscaling=FALSE,bandwidth.compute=FALSE)
  args <- list(x=b,gradients=TRUE,center="bias-corrected",output="data",
               neval=27L,random.seed=28L)
  for (err in c("asymptotic","bootstrap")) {
    n <- if (err=="bootstrap") list(B=199L) else list(gaussian.draws=199L)
    q <- c(args,list(errors=err),n)
    getplot <- function(control,band="simultaneous")
      do.call(plot,c(q,list(bias.control=control,band=band)))
    set.seed(19L)
    before <- .Random.seed
    z <- getplot(NULL)
    expect_identical(.Random.seed,before)
    a <- getplot(np_bias_control())
    tab <- function(v) as.data.frame(v,panel=1L,band="simultaneous")
    info <- z$inference[[1L]]$paired_slope
    expect_null(a$inference[[1L]][["paired_slope"]])
    # Frozen reference from the independently checked two-pilot calculation.
    # The center is invariant to the session's choice of random generator.
    expect_equal(unname(tab(z)$bias_corrected[14L]), .99987209603631,
                 tolerance=1e-7)
    w <- info$rows$weight
    expect_length(w,27L)
    expect_true(all(is.finite(w) & w>=0 & w<=1) && any(w>0))
    expect_equal(info$rows$broad,tab(a)$bias_corrected,tolerance=1e-9)
    expect_equal(unname(info$degree),c(5L,3L))
    # The internal predictor has been standardized. Report spacing in input units.
    expect_equal(info$support.radius,3/139)
    expect_equal(unname(info$bandwidth["fine"]),.05)
    expect_gt(max(abs(info$rows$fine-info$rows$broad)),.01)
    excess <- pmax(0,info$rows$energy-stats::qchisq(.95,3L))
    cost <- pmax(1,(info$rows$fine.se/info$rows$broad.se)^2)
    expect_equal(w,pmin(.5,excess/(excess+stats::qchisq(.95,3L)*cost)))
    expect_equal(tab(z)$bias_corrected,(1-w)*tab(a)$bias_corrected+w*info$rows$fine)
    expect_equal(info$radius.scale,(1-2*w)*tab(a)$std_error+2.4*w*info$rows$midpoint.se)
    expect_true(all(is.na(tab(z)$std_error)))
    # A common maximum must dominate the ordinary one-map critical.
    crit <- function(v,s) (tab(v)$upper-tab(v)$lower)/(2*s)
    expect_true(all(crit(z,info$radius.scale)+1e-9 >=
                    crit(a,tab(a)$std_error)))
    expect_match(paste(capture.output(print(summary(z))),collapse=" "), "Paired slope pilots")
    expect_identical(tab(unserialize(serialize(z,NULL))),tab(z))
    normal <- do.call(plot,c(q,list(interval="normal-sd")))
    expect_null(normal$inference[[1L]][["paired_slope"]])
  }
})


test_that("four-site radius includes holes, endpoints and ties", {
  radius <- function(x) npRmpi:::.np_bias_site_radius(x,4L)
  expect_equal(radius(c(0,1,2,3,3)),3)
  expect_equal(radius(c(0:3,20:23)),10)
  expect_equal(radius(c(0:3,20:23,100)),79)
  expect_error(radius(c(1,1,2,3)),"too few distinct")
})

test_that("sparse local moments have a stable basis and preserve the RNG", {
  spec <- list(xcon=data.frame(x=c(0,.06,.09,.10,.13,.18)),
               paired=list(diagnostic=.009))
  g <- data.frame(x=c(0,.018))
  set.seed(29L)
  before <- .Random.seed
  A <- npRmpi:::.np_bias_paired_moments(spec,g)
  expect_identical(before,.Random.seed)
  expect_equal(apply(abs(A),1L,max),rep(1,6L))
  for (i in 1:2) {
    rows <- A[i+c(0L,2L,4L),,drop=FALSE]
    expect_lt(kappa(rows,exact=TRUE),10)
    u <- (spec$xcon$x-g$x[i])/.009
    raw <- exp(-u^2/2)*cbind(1,u,u^2)
    expect_lt(max(abs(qr.resid(qr(t(rows)),raw))),1e-12)
  }
})

test_that("the default slope correction protects the complete midpoint", {
  x <- seq(0, 1, length.out=120L)
  d <- data.frame(x=x, y=x+exp(-200*(x-.5)^2)+.17*sin(seq_along(x)))
  for (p in 2:5) {
    args <- list(formula=y~x, data=d, bws=.05, bwscaling=FALSE,
                 bandwidth.compute=FALSE)
    args <- c(args, list(regtype="lp", degree=p, bernstein.basis=TRUE))
    b <- do.call(npregbw, args)
    set.seed(42)
    prior <- .Random.seed
    z <- plot(b, gradients=TRUE, center="bias-corrected", output="data",
              errors="bootstrap", B=199L, band="simultaneous", neval=27L,
              random.seed=28L)
    expect_identical(prior, .Random.seed)
    m <- z$inference[[1L]]$paired_slope
    expect_identical(m$version, 4L)
    expect_equal(unname(m$degree[2L]), max(3L, p+1L))
    expect_equal(m$relative, 1.2)
    v <- m$rows
    w <- v$weight
    expect_true(all(w >= 0 & w <= .5) && any(w > 0))
    expect_equal(m$radius.scale, (1-2*w)*v$broad.se+2*w*1.2*v$midpoint.se)
    tab <- as.data.frame(z, panel=1L, band="simultaneous")
    expect_equal(tab$bias_corrected, (1-w)*v$broad+w*v$fine)
    expect_true(all(is.na(tab$std_error)))
  }
})

test_that("spacing uses the actual auxiliary polynomial order", {
  x <- c(0:6,20:29)
  for (k in 4:7) {
    g <- c(range(x), (head(x,-k)+tail(x,-k))/2)
    exact <- max(vapply(g, function(t) sort(abs(x-t))[k], 0))
    expect_equal(npRmpi:::.np_bias_site_radius(c(x,x), k), exact)
  }
})
