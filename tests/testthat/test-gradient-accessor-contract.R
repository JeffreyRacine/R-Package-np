test_that("gradient accessors fail fast when gradients are unavailable", {
  npreg.obj <- structure(
    list(
      grad = NA,
      gerr = NA,
      bws = list(regtype = "ll", ncon = 1L, icon = TRUE, degree = 1L)
    ),
    class = "npregression"
  )
  expect_error(gradients(npreg.obj), "gradients are not available")
  expect_error(gradients(npreg.obj, se = TRUE), "gradient standard errors were not computed")

  si.obj <- structure(list(grad = NA, gerr = NA), class = "singleindex")
  expect_error(gradients(si.obj), "gradients are not available")
  expect_error(gradients(si.obj, se = TRUE), "gradient standard errors were not computed")

  cd.obj <- structure(list(congrad = NA, congerr = NA), class = "condensity")
  expect_error(gradients(cd.obj), "gradients are not available")
  expect_error(gradients(cd.obj, se = TRUE), "gradient standard errors were not computed")

  cdf.obj <- structure(list(congrad = NA, congerr = NA), class = "condistribution")
  expect_error(gradients(cdf.obj), "gradients are not available")
  expect_error(gradients(cdf.obj, se = TRUE), "gradient standard errors were not computed")
})

test_that("missing optional outputs give safe family-specific no-search refits", {
  specs <- list(
    npregression = c("npreg", "grad", "gerr"),
    condensity = c("npcdens", "congrad", "congerr"),
    condistribution = c("npcdist", "congrad", "congerr"),
    lsqregression = c("nplsqreg", "quantgrad", "quantgerr"),
    qregression = c("npqreg", "quantgrad", "quantgerr"))
  for (cls in names(specs)) {
    spec <- specs[[cls]]
    fields <- setNames(list(NA, NA), spec[2:3])
    model <- structure(fields, class = cls)
    expect_error(gradients(model), paste0(
      "Refit without repeating bandwidth search: ", spec[[1]],
      "(bws = model$bws, gradients = TRUE)."), fixed = TRUE)
    expect_error(gradients(model, se = TRUE), paste0(
      "Refit without repeating bandwidth search: ", spec[[1]],
      "(bws = model$bws, gradients = TRUE, se = TRUE)."), fixed = TRUE)
  }
  for (spec in list(c("npregression", "npreg"), c("smoothcoefficient", "npscoef"),
                   c("lsqregression", "nplsqreg"), c("condensity", "npcdens"),
                   c("condistribution", "npcdist"))) {
    model <- structure(list(se = FALSE), class = spec[[1]])
    expect_error(se(model), paste0(
      "standard errors were not computed. Refit without repeating bandwidth search: ",
      spec[[2]], "(bws = model$bws, se = TRUE)."), fixed = TRUE)
  }
  model <- structure(list(), class = "conmode")
  expect_error(gradients(model),
    "npconmode(bws = model$bws, gradients = TRUE).", fixed = TRUE)
  expect_error(gradients(model, se = TRUE),
    "gradient standard errors are not available for conmode objects", fixed = TRUE)
  expect_identical(
    .np_se_refit_hint(quote(`my fit`), "npreg", "gradients = TRUE"),
    "Refit without repeating bandwidth search: npreg(bws = `my fit`$bws, gradients = TRUE).")
  expect_match(.np_se_refit_hint(quote(models[[1]]), "npreg"),
               "Replace 'object' with your fitted model.", fixed = TRUE)
  expect_identical(.np_index_refit_hint(quote(model), gradients = TRUE, se = TRUE),
    "Refit without repeating bandwidth search: npindex(bws = model$bws, gradients = TRUE, se = TRUE).")
})

test_that("regression recovery keeps evaluation rows and polynomial orders", {
  model <- structure(list(trainiseval = FALSE, gradient.order = 2L,
                          grad = matrix(1), gerr = NULL,
                          bws = list(regtype = "lp", ncon = 1L, nuno = 0L,
                                     nord = 0L, icon = TRUE, degree = 2L)),
                     class = "npregression")
  advice <- function(...) {
    conditionMessage(expect_error(gradients(model, ...), class = "error"))
  }
  msg <- advice(se = TRUE)
  expect_match(msg, "original newdata or exdat")
  expect_match(msg, "na.action", fixed = TRUE)
  expect_match(msg, "gradients = TRUE, gradient.order = 2L, se = TRUE", fixed = TRUE)
  expect_false(grepl("npreg(bws", msg, fixed = TRUE))
  msg <- advice(gradient.order = 1L)
  expect_match(msg, "original newdata or exdat")
  expect_match(msg, "gradient.order = 1L", fixed = TRUE)
  expect_false(grepl("predict", msg, fixed = TRUE))

  model$trainiseval <- TRUE
  expect_match(advice(se = TRUE),
               "npreg(bws = model$bws, gradients = TRUE, gradient.order = 2L, se = TRUE)",
               fixed = TRUE)
  msg <- advice(se = TRUE, gradient.order = stop("forced"))
  expect_match(msg, "desired gradient.order", fixed = TRUE)
  expect_match(msg, "original order, use gradients = TRUE, gradient.order = 2L", fixed = TRUE)
  expect_identical(advice(se = TRUE, gradient.order = 1L), msg)
  model$gradient.order <- c(2L, 1L)
  expect_match(advice(se = TRUE), "gradient.order = c(2L, 1L)", fixed = TRUE)
})
