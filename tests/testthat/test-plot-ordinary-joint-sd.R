test_that("ordinary joint SD calibrates whole centered curves and preserves exact constant columns", {
  a <- seq(-2,2,length.out=79L)
  z <- cbind(a,sin(4*a),1-1e-8*cos(a),1)
  result <- .np_plot_ordinary_boot_sd(z,.05,"all")
  d <- sweep(z,2L,z[1L,],"-")
  s <- apply(d,2L,sd)
  mx <- apply(abs(scale(d[,s>0,drop=FALSE])),1L,max)
  joint <- max(qnorm(.975),sort(mx)[ceiling(.95*(nrow(z)+1))])
  expect_equal(result$inference$se,s,tolerance=1e-13,ignore_attr=TRUE)
  expect_equal(result$all.err$simultaneous[,1],joint*s,tolerance=1e-13,ignore_attr=TRUE)
  expect_identical(result$all.err$simultaneous[,1],result$all.err$simultaneous[,2])
  expect_equal(result$all.err$bonferroni[,1],max(joint,qnorm(1-.025/3))*s,
               tolerance=1e-13,ignore_attr=TRUE)
  for (sc in names(result$all.err))
    expect_identical(.np_plot_ordinary_boot_sd(z,.05,sc)$err,result$all.err[[sc]])
  constant <- .np_plot_ordinary_boot_sd(matrix(1,79L,2L),.05,"all")
  expect_identical(unname(constant$inference$se),c(0,0))
  expect_true(all(constant$all.err$bonferroni==0))
  expect_error(.np_plot_ordinary_boot_sd(matrix(1,8L,2L),.05,"simultaneous"),"Insufficient bootstrap draws")
  z[2L,3L] <- NaN
  expect_error(.np_plot_ordinary_boot_sd(z,.05,"all"),"finite values")
})

test_that("public engine arguments exclude internal interval selectors", {
  internal <- c(".ordinary.sd", ".require.sd", ".np.structural.training")
  engines <- list(.np_plot_rbandwidth_engine, .np_plot_bandwidth_engine,
                  .np_plot_dbandwidth_engine, .np_plot_conbandwidth_engine,
                  .np_plot_condbandwidth_engine, .np_plot_sibandwidth_engine,
                  .np_plot_plbandwidth_engine, .np_plot_scbandwidth_engine)
  for (engine in engines)
    expect_length(intersect(internal, .np_plot_allowed_engine_args(engine)), 0L)
  permitted <- .np_plot_allowed_engine_args(.np_plot_sibandwidth_engine)
  expect_true(all(c("direction.refit", "gradient.order") %in% permitted))
})
