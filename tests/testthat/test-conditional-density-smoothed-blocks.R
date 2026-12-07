test_that("ordered conditional density pairs publish and honor the selected length and law", {
  i <- seq_len(76L)
  d <- data.frame(x=sin(.37*i),y=.4*sin(.37*i)+cos(.61*i))
  bw <- npcdensbw(y~x,data=d,bws=c(.33,.42),bandwidth.compute=FALSE)
  args <- list(x=bw,errors="bootstrap",interval="reference-pairs",band="simultaneous",
    center="bias-corrected",bias.control=np_conditional_bias_control("smoothed-density"),
    random.seed=721L,B=95L,output="data",neval=3L,xtrim=.1,ytrim=.1)
  f <- function(law,L=NULL) {
    a <- args;a$bootstrap <- law
    if(!is.null(L))a$boot.control <- np_boot_control(blocklen=L)
    suppressWarnings(do.call(plot,a))
  }
  iid <- as.data.frame(f("inid"))
  for (law in c("fixed","geom")) {
    one <- f(law,1L)
    expect_identical(as.data.frame(one),iid)
    expect_identical(one$inference[[1L]]$resampling_law,law)
    expect_match(one$inference[[1L]]$dependence,"length 1")
    p <- f(law,5L);tab <- as.data.frame(p)
    expect_match(p$inference[[1L]]$dependence,"length 5")
    expect_identical(tab$bias_corrected,iid$bias_corrected)
    expect_identical(tab$std_error,iid$std_error)
    actual <- p$inference[[1L]]$critical_value
    ref <- .np_with_seed(721L,{
       drawer <- .np_block_indices_drawer(nrow(d),95L,5L,law)
       indices <- drawer(1L,95L)
       vals <- apply(indices,2L,function(index) {
         fit <- function(hx,hy) vapply(seq_len(nrow(tab)),function(j) {
           w <- dnorm(tab$eval_1[j],d$x[index],hx);sum(w*dnorm(tab$eval_2[j],d$y[index],hy))/sum(w)
         },0.)
         cen <- 2*fit(.42/sqrt(2),.33/sqrt(2))-fit(.42,.33)
         max(abs(cen-tab$bias_corrected)/tab$std_error)
       })
       as.numeric(quantile(vals,.95,type=1L))
    })
    expect_equal(actual,ref,tolerance=1e-10)
    expect_equal(tab$lower,tab$bias_corrected-ref*tab$std_error,tolerance=1e-10)
    expect_equal(tab$upper,tab$bias_corrected+ref*tab$std_error,tolerance=1e-10)
  }
  expect_error(f("inid",5L),"block")
})
