test_that("fixed beta intervals condition on the fitted predictor range", {
  d <- data.frame(x=seq(2.5,4.9,length.out=83L))
  d$y <- 1.5+.35*cos(2*d$x)
  grid <- expand.grid(x=c(min(d$x),3.38,max(d$x)),y=c(1,1.57,2))
  for (cdf in c(TRUE,FALSE)) {
    make <- if(cdf) npcdistbw else npcdensbw
    fitted.range <- make(y~x,data=d,bws=c(.21,.42),bandwidth.compute=FALSE,
      cxkertype="beta",cxkerbound="range",cykertype="beta",cykerbound="fixed",
      cykerlb=1,cykerub=2)
    declared <- make(y~x,data=d,bws=c(.21,.42),bandwidth.compute=FALSE,
      cxkertype="beta",cxkerbound="fixed",cxkerlb=fitted.range$cxkerlb,
      cxkerub=fitted.range$cxkerub,cykertype="beta",cykerbound="fixed",cykerlb=1,cykerub=2)
    for (provider in c("bounded-response","block-reference")) {
      law <- if(provider=="block-reference") "fixed" else "inid"
      expect_true(.np_conditional_control(np_conditional_bias_control(provider),fitted.range,cdf,
        "bootstrap","bias-corrected","default",law,FALSE,FALSE,FALSE))
      evaluate <- if (provider=="block-reference") function(b) {
        selection <- .np_udist_bc_block_request(d["x"],"fixed",3L)
        .np_conditional_time_reference(b,d$x,d$y,grid,49L,.05,"all",selection,cdf)
      } else function(b) .np_conditional_bounded_response(b,d$x,d$y,grid,49L,.05,"all","bootstrap",cdf)
      with.range <- .np_with_seed(723L,evaluate(fitted.range))
      explicit <- .np_with_seed(723L,evaluate(declared))
      for(name in c("center","original","bands","se"))
        expect_identical(with.range[[name]],explicit[[name]])
    }
  }
})
