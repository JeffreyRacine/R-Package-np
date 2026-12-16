test_that("retired gradient spelling fails without forcing its value", {
  pkg <- environmentName(environment(npreg))
  for (route in c("npreg", "npcdens", "npcdist", "npindex", "nplsqreg")) {
    fun <- getFromNamespace(route, pkg)
    expect_error(fun(gradient_order = stop("retired value forced")),
                 "unused argument 'gradient_order'; did you mean 'gradient.order'?",
                 fixed = TRUE, info = route)
    expect_error(fun(gradient.order = 1L, gradient_order = NULL),
                 "unused argument 'gradient_order'", fixed = TRUE, info = route)
  }
})

test_that("stored gradients reject evaluation grids without forcing them", {
  for (cls in c("npregression", "condensity", "condistribution",
                "singleindex", "conmode")) {
    obj <- structure(list(), class = cls)
    expect_error(gradients(obj, newdata = stop("forced")), "cannot use 'newdata'")
    expect_error(gradients(obj, se = TRUE, exdat = stop("forced")), "cannot use 'exdat'")
    expect_error(gradients(obj, eydat = NULL), "cannot use 'eydat'")
  }
})

test_that("gradient accessors reject the retired spelling at entry", {
  pkg <- environmentName(environment(npreg))
  supported <- c("npregression", "condensity", "condistribution", "singleindex",
                 "lsqregression", "npregiv")
  unsupported <- c("qregression", "conmode", "npregivderiv")
  for (cls in c(supported, unsupported)) {
    fun <- getFromNamespace(paste0("gradients.", cls), pkg)
    # These methods inspect the fit for constraints before reading dots.
    obj <- if (cls %in% c("npregression", "singleindex")) {
      constrained <- structure(list(), class = cls, np.shape.required = TRUE)
      expect_error(fun(constrained, gradient_order = stop("forced")),
                   "constrained bandwidth", fixed = TRUE)
      structure(list(), class = cls)
    } else quote(stop("object forced"))
    for (value in list(NULL, 1L, quote(stop("retired value forced")))) {
      call <- as.call(c(list(fun, x = obj),
                        list(gradient_order = value)))
      err <- tryCatch(eval(call), error = conditionMessage)
      expect_match(err, "unused argument 'gradient_order'", fixed = TRUE, info = cls)
      expect_identical(grepl("did you mean", err, fixed = TRUE), cls %in% supported)
    }
    call <- as.call(list(fun, x = obj, gradient.order = 1L, gradient_order = 1L))
    expect_error(eval(call), "unused argument 'gradient_order'",
                 fixed = TRUE, info = cls)
  }
})

test_that("plot spelling checks retain the canonical dotted boundary", {
  pkg <- environmentName(environment(npreg))
  validate <- getFromNamespace(".np_plot_validate_public_dots", pkg)
  engine <- getFromNamespace(".np_plot_engine_for_bws", pkg)
  normalize <- getFromNamespace(".np_plot_normalize_public_dots", pkg)
  supported <- c("rbandwidth", "conbandwidth", "condbandwidth", "sibandwidth")
  for (cls in c(supported, "scbandwidth", "plbandwidth", "bandwidth", "dbandwidth")) {
    bws <- structure(list(), class = cls)
    expect_error(validate(alist(gradient_order = stop("value forced")),
                          method = engine(bws), bws = bws),
                 "retired plot argument: gradient_order; use gradient.order",
                 fixed = TRUE, info = cls)
    if (cls %in% supported)
      expect_invisible(validate(alist(gradient.order = stop("value forced")),
                                method = engine(bws), bws = bws))
  }
  for (value in list(NULL, 1.5, Inf, NA_real_, c(2L, 1L)))
    expect_identical(normalize(list(gradient.order = value)), list(gradient.order = value))
  expect_error(validate(alist(gradient_order = stop("value forced")),
                        method = engine(structure(list(), class = "condbandwidth")),
                        context = "plot.qregression"),
               "retired plot argument: gradient_order; use gradient.order", fixed = TRUE)
})

test_that("unsupported quantile orders and single-index limits are unchanged", {
  pkg <- environmentName(environment(npreg))
  reject <- getFromNamespace(".npqreg_reject_gradient_order_dots", pkg)
  for (name in c("gradient.order", "gradient_order")) {
    err <- tryCatch(reject(setNames(list(1L), name)), error = conditionMessage)
    expect_match(err, name, fixed = TRUE)
    expect_false(grepl("did you mean", err, fixed = TRUE))
  }
  check <- getFromNamespace(".np_singleindex_reject_higher_gradient_order", pkg)
  expect_invisible(check(list(gradient.order = 1L)))
  expect_error(check(list(gradient.order = 2L)), "only first-order", fixed = TRUE)
})

test_that("only ordinary regression rejects order and se.fit before forcing dots", {
  x <- structure(list(grad = matrix(1), gerr = matrix(0.1),
                      bws = list(regtype = "ll", ncon = 1L)),
                 class = "npregression")
  forward <- function(...) gradients(x, ...)
  expect_error(forward(order = stop("forced")), "'order'.*'gradient.order'")
  expect_error(forward(se.fit = stop("forced")), "'se.fit'.*'se'")
  expect_error(forward(order = NULL, gradient.order = 1L), "'order'")
  expect_error(forward(se.fit = FALSE, se = TRUE), "'se.fit'")
  expect_error(forward(ignored = stop("forced"), order = 1L), "'order'")
  expect_error(forward(order = stop("forced"), exdat = NULL), "cannot use 'exdat'")
  expect_error(forward(gradient_order = NULL, se.fit = TRUE), "unused argument 'gradient_order'")
  expect_identical(gradients(x, TRUE, 1L), x$gerr)
  expect_identical(forward(ordering = 2L, se.fit.extra = TRUE), x$grad)
  other <- structure(list(grad = x$grad), class = "singleindex")
  expect_identical(gradients(other, order = 1L, se.fit = TRUE), other$grad)

  x$gerr <- NULL
  expect_error(forward(se.fit = NULL), "'se.fit'")
  attr(x, "np.shape.required") <- TRUE
  expect_error(forward(order = stop("forced")), "constrained bandwidth")
})
