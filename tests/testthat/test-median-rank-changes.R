test_that("adjacent median limits jointly invert independent signs with shared groups", {
  for (ns in list(c(9L,10L,11L),c(1L,10L,24L),c(14L,13L))) {
    g <- c("Z","A","9")[seq_along(ns)]
    ix <- seq_len(sum(ns))
    x <- data.frame(stage = ordered(rep(rev(g),rev(ns)), levels=g))
    y <- sin(ix/8) + ix/1000
    bw <- npcdistbw(xdat=x, ydat=y, bws=c(.22,.3), bandwidth.compute=FALSE)
    fit <- npqreg(bws=bw, tau=.5)
    z <- plot(fit, errors="rank", contrast="adjacent", output="data")
    p <- z$panels[[1L]]
    expect_equal(nrow(summary(z)$bands), 1L)
    expect_equal(nrow(z$coverage_families[[1L]]$members), length(ns)-1L)
    expect_null(p$display$overlay)
    expect_match(summary(z)$bands$conditioning, "Group sizes")
    expect_match(summary(z)$bands$correction_uncertainty, "Joint sign")
    if (length(ns) == 2L) {
      wide <- plot(fit, errors = "rank", contrast = "adjacent", output = "data", alpha = 1e-18)
      expect_identical(wide$panels[[1L]]$intervals$status, "unbounded")
      expect_identical(wide$panels[[1L]]$intervals$lower, -Inf)
      expect_identical(wide$panels[[1L]]$intervals$upper, Inf)
    }
    a <- lapply(split(y,x$stage),sort)
    expect_equal(p$values$estimate,unname(diff(vapply(a,stats::median,0))))
    f <- expand.grid(lapply(ns,function(n)0:n))
    w <- rep(1,nrow(f))
    D <- list()
    T <- 0
    for (j in seq_along(ns)) {
      n <- ns[j]
      v <- f[[j]]
      w <- w * dbinom(v,n,.5)
      D[[j]] <- 2*(dbinom(v,n,v/n,log=TRUE)-dbinom(v,n,.5,log=TRUE))
      if(j>1L) {
        opp <- (v-n/2)*(f[[j-1L]]-ns[j-1L]/2)<0
        T <- pmax(T, ifelse(opp,D[[j-1L]]+D[[j]],pmax(D[[j-1L]],D[[j]])))
      }
    }
    ix <- order(T)
    threshold <- T[ix[which(cumsum(w[ix])>=.95)[1L]]]
    keep <- T <= threshold+1e-11
    rec <- z$inference[[1L]]$calibration_details
    expect_equal(rec$sign_probability, sum(w[keep]), tolerance=1e-12)
    expect_equal(rec$cutoff,threshold,tolerance=1e-10)
    for(j in 2:length(ns)) {
      i <- j-1L
      u <- f[[i]][keep]+1L
      v <- f[[j]][keep]+1L
      expect_identical(p$intervals$lower[i],min(c(-Inf,a[[j]])[v]-c(a[[i]],Inf)[u]))
      expect_identical(p$intervals$upper[i],max(c(a[[j]],Inf)[v]-c(-Inf,a[[i]])[u]))
    }
    if(min(ns)==1L) expect_identical(p$intervals$status[1L],"unbounded")
    expect_error(plot(fit,errors="rank",contrast="adjacent",gradients=TRUE),"median levels")
    expect_error(plot(fit,errors="rank",contrast="adjacent",band="all"),"simultaneously")
    expect_error(plot(fit,errors="rank",contrast="adjacent",data.overlay=TRUE),"overlaid")
    expect_error(plot(fit,errors="rank",contrast="adjacent",bootstrap="inid"))
  }
})
