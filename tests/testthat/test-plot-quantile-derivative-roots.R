test_that("explicit scalar median slope intervals retain their target and positive-mixture draws", {
  d <- data.frame(x=seq(-1,1,length.out=60L))
  d$y <- d$x + sin(seq_len(nrow(d)))
  bw <- npcdistbw(y~x,data=d,bws=c(.41,.53),bwscaling=FALSE,bandwidth.compute=FALSE)
  fit <- npqreg(bws=bw,tau=.5)
  for (interval in c("sd","percentile")) {
    p <- suppressWarnings(plot(fit,gradients=TRUE,center="bias-corrected",errors="bootstrap",
      bootstrap="fixed",boot.control=np_boot_control(blocklen=4L),interval=interval,band="all",
      random.seed=31L,B=79L,neval=4L,output="data"))
    b <- summary(p)$bands
    expect_identical(unname(b$interval),rep(interval,3L))
    expect_true(all(grepl("median derivative",b$endpoint,fixed=TRUE)))
    expect_true(all(grepl("twice the main conditional median derivative", b$correction_uncertainty, fixed=TRUE)))
    expect_true(all(grepl("bandwidths are held fixed", b$conditioning, fixed=TRUE)))
    expect_identical(p$inference[[1L]]$target,"first conditional median derivative")
  }
})
