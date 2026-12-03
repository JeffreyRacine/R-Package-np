test_that("public dots routes reject a misspelled public option without forcing it", {
  # New routes in the public policy automatically receive a mutation probe.
  for (route in names(.np_public_dots_owners)) {
    option <- .np_public_dots_policy(route)$suggest
    option <- if ("bwtype" %in% option) "bwtype" else option[[1L]]
    typo <- paste0(option,"x")
    args <- setNames(list(quote(stop("forced typo"))),typo)
    expect_error(eval(as.call(c(list(as.name(route)),args))),typo,fixed=TRUE)
  }
})

test_that("new fit and saved-result methods reject unconsumed arguments", {
  routes <- list(
    lsqregression=c("summary","fitted","residuals","quantile"),
    lsqregressionbandwidth=c("summary","print"),
    qregression=c("summary","fitted","quantile"),
    np_plot_data=c("summary","print"),
    summary_np_plot_data="print",
    pljointregression=c("summary","coef","fitted","vcov","confint","nobs","residuals"),
    pljointbandwidth="summary", npcdensshape=c("fitted","weights","print"),
    npquantileshape=c("summary","print","weights","fitted","quantile","residuals"))
  for (cl in names(routes)) for (generic in routes[[cl]]) {
    object <- structure(list(), class=cl)
    expect_error(do.call(generic,list(object,digitts=quote(stop("forced typo")))),
                 "digitts", fixed=TRUE, info=paste(generic,cl))
  }
})

test_that("automatic bounds honor the default and user-specified ranges", {
  expect_equal(.np_degree_normalize_bounds(2L)$candidates,list(0:10,0:10))
  expect_equal(.np_degree_normalize_bounds(2L,c(1L,3L),c(5L,3L))$candidates,
               list(1:5,3L))
})

test_that("saved replay rejects a misspelled graphics argument before drawing", {
  saved <- structure(list(),class="np_plot_data")
  expect_error(plot(saved, ylabb=stop("forced typo")), "did you mean ylab", fixed=TRUE)
})

test_that("registered public result methods account for their dots", {
  ns <- environment(.np_public_dots_policy)
  registration <- getNamespaceInfo(ns,"S3methods")
  classes <- c("pljointregression","pljointbandwidth","summary.pljointregression",
               "lsqregression","lsqregressionbandwidth","qregression","np_plot_data",
               "summary_np_plot_data","npquantileshape","npcdensshape")
  methods <- registration[registration[,2L] %in% classes &
                          registration[,1L] != "compute.bootstrap.errors",3L]
  unexplained <- Filter(function(name) {
    fn <- get(name,envir=ns)
    used <- all.names(body(fn),functions=TRUE)
    "..." %in% names(formals(fn)) &&
      !any(c("...","...length","...names","NextMethod","UseMethod","match.call","sys.call") %in% used) &&
      !identical(body(fn)[[1L]],quote(stop))
  }, methods)
  expect_equal(unname(unexplained), character())
})
