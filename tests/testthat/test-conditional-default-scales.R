test_that("conditional covariance contracts both response features on repeated unordered targets", {
  x <- seq(-1,1,length.out=65)
  y <- cos(seq_along(x)) + x
  grid <- data.frame(x=c(.4,-.1,.4,.4,-.1), y=c(1,-1,0,1,1))
  h <- c(.4,.5)
  for (cdf in c(FALSE,TRUE)) {
    z <- .np_conditional_den_context(x,y,grid,h)
    if (cdf) {
      z$ref <- as.numeric(z$gy > median(y))
      ref <- .np_conditional_conditional_cov(z,.np_conditional_moments(z,sqrt(2),96L),"analytic")
    } else {
      z <- .np_conditional_jack_context(z)
      ref <- .np_conditional_jack_pilot(z)$covariance
    }
    expect_equal(.np_conditional_lc_cov(z,cdf,FALSE),ref,tolerance=1e-12)
    expect_equal(.np_conditional_lc_cov(z,cdf,FALSE,tile=1L),ref,tolerance=1e-12)
    expect_equal(.np_conditional_lc_cov(z,cdf,TRUE),diag(ref),tolerance=1e-12)
  }
})

test_that("short corrected LC calls use the complete scale and respect explicit pairs", {
  d <- data.frame(x=seq(-1,1,length.out=65))
  d$y <- cos(seq_len(nrow(d))) + d$x
  for (cdf in c(FALSE,TRUE)) {
    bw <- if(cdf) npcdistbw else npcdensbw
    b <- bw(y~x,data=d,bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
    for (method in c("bootstrap","asymptotic")) {
      boot <- method=="bootstrap"
      control <- np_conditional_bias_control(if(boot || cdf) "analytic" else "jackknife")
      args <- list(x=b,errors=method,center="bias-corrected",output="data",neval=5L,
                   perspective=TRUE,random.seed=42L)
      extra <- list(bias.control=control)
      if (boot) {
        args$B <- 199L
        extra$bootstrap <- "conditional-pilot"
        extra$interval <- "symmetric-sd"
      }
      set.seed(451)
      before <- globalenv()$.Random.seed
      draw <- function(a) suppressWarnings(do.call(plot,a))
      a <- draw(args)
      n <- draw(c(args,list(interval="normal-sd")))
      ref <- draw(c(args,list(band="all"),extra))
      expect_identical(before,globalenv()$.Random.seed)
      expect_identical(a$panels,n$panels)
      p <- a$panels[[1]]
      v <- ref$panels[[1]]$values
      expect_equal(p$values$std_error,v$std_error,tolerance=1e-11)
      expect_equal(p$intervals$lower,v$bias_corrected-qnorm(.975)*v$std_error,tolerance=1e-11)
      expect_equal(p$intervals$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=1e-11)
      info <- summary(a)$bands
      expect_identical(info$interval,"normal-sd")
      expect_identical(info$interval_argument,"omitted")
      if (boot) {
        expect_identical(info$resampling,"conditional-pilot")
        expect_identical(info$bootstrap_argument,"default")
        expect_identical(summary(draw(c(args,list(bootstrap="inid"))))$bands$resampling,"inid")
      } else {
        expect_true(is.na(info$reported_draws))
        expect_identical(draw(c(args,list(band="all")))$panels,ref$panels)
      }
    }
  }
})

test_that("conditional range protection reports the joint Gaussian budget by scope", {
  d <- data.frame(x=seq(-1,1,length.out=65))
  d$y <- cos(seq_len(nrow(d))) + d$x
  for (bw in list(npcdensbw,npcdistbw)) {
    b <- bw(y~x,data=d,bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
    saved <- plot(b, errors="asymptotic", center="bias-corrected", band="all",
                  neval=4L, perspective=TRUE, gaussian.draws=199L, output="data")
    tab <- summary(saved)$bands
    expect_identical(tab$reported_draws[match(c("pointwise","simultaneous","bonferroni"),tab$band)],
                     c(NA_character_,"199","199"))
    expect_match(tab$endpoint[tab$band=="bonferroni"],"simulated simultaneous")
  }
})

test_that("larger marginal grids preserve common donor draws and row order", {
  x <- seq(-1,1,length.out=41)
  y <- sin(x)
  g <- data.frame(x=rep(c(.1,-.3),26),y=seq(-1,1,length.out=52))
  g <- rbind(g,g[1,,drop=FALSE])
  for (boot in c(FALSE,TRUE)) {
    run <- function(i) {
      set.seed(42)
      .np_conditional_normal_grid(x,y,g[i,,drop=FALSE],c(.45,.4),129L,.05,NULL,boot)
    }
    a <- run(seq_len(nrow(g)))
    end <- globalenv()$.Random.seed
    i <- c(52L,1L,51L,53L)
    b <- run(i)
    expect_identical(globalenv()$.Random.seed,end)
    expect_equal(unname(a$bands$pmzsd[i,]),unname(b$bands$pmzsd),tolerance=1e-12)
  }
})
