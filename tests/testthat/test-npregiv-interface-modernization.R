iv_interface_fixture <- function(n = 24L) {
  set.seed(9010)
  w <- rnorm(n)
  v <- rnorm(n, sd = 0.24)
  z <- 0.4 * w + v
  y <- z^2 - 0.45 * v + rnorm(n, sd = 0.06)
  data.frame(y = y, z = z, w = w)
}

iv_interface_package <- function() {
  if ("npRmpi" %in% loadedNamespaces()) "npRmpi" else "np"
}

test_that("npregivderiv resolves the LL default stage by stage", {
  pkg <- iv_interface_package()
  method <- getFromNamespace("npregivderiv.default", pkg)
  resolver <- getFromNamespace(".np_iv_resolve_deriv_smoothing", pkg)
  stage.args <- getFromNamespace(".np_iv_deriv_stage_args", pkg)
  stage.spec <- getFromNamespace(".np_iv_stage_spec", pkg)

  expect_identical(eval(formals(method)$regtype), c("ll", "lc", "lp"))
  spec <- resolver(
    regtype = c("ll", "lc", "lp"), degree = NULL, nomad = FALSE,
    regtype.missing = TRUE, degree.missing = TRUE, nomad.missing = TRUE
  )
  expect_null(spec$requested$regtype)
  expect_identical(spec$effective$regtype, "ll")
  expect_identical(spec$effective$degree, 1L)
  expect_identical(spec$effective$source, "derivative-default")
  expect_identical(stage.args(spec, data.frame(x = 1:3)),
                   list(regtype = "ll"))
  expect_identical(stage.args(spec, data.frame(x = factor(c("a", "b", "a")))),
                   list(regtype = "lc"))
  expect_identical(stage.spec(
    "factor", spec, data.frame(x = factor(c("a", "b", "a")))
  )$regtype, "lc")
})

test_that("IV formula grammar is explicit and transformation safe", {
  dat <- iv_interface_fixture()
  parse.iv <- getFromNamespace(".np_iv_parse_formula", iv_interface_package())
  parsed <- parse.iv(y ~ I(z + 0) | w, "npregiv()")
  expect_named(parsed$roles, c("z", "w"))
  expect_identical(parsed$roles$z$labels, "I(z + 0)")
  dat$wf <- ordered(ifelse(dat$w > 0, "high", "low"),
                    levels = c("low", "high"))
  parsed.factor <- parse.iv(y ~ z | wf, "npregiv()")
  frame.factor <- model.frame(parsed.factor$combined, data = dat)
  role.frame <- getFromNamespace(".np_iv_role_frame", iv_interface_package())
  expect_s3_class(role.frame(frame.factor, parsed.factor$roles$w,
                             "npregiv()")$wf, "ordered")

  expect_error(parse.iv(y ~ z:w | w, "npregiv()"),
               "interaction operators", fixed = TRUE)
  expect_error(parse.iv(y ~ . | w, "npregiv()"),
               "does not support '.'", fixed = TRUE)
  w <- dat$w
  expect_error(npregiv(y ~ z | w, data = dat[c("y", "z")],
                       nmulti = 1L, iterate.max = 2L),
               "data must contain columns", fixed = TRUE)
  z <- dat$z
  expect_error(npregiv(y ~ z | w, data = dat,
                       newdata = data.frame(other = seq_len(nrow(dat))),
                       nmulti = 1L, iterate.max = 2L),
               "newdata must contain columns", fixed = TRUE)
})

test_that("npregiv formula, modern degree spelling, and accessors preserve state", {
  if (identical(iv_interface_package(), "npRmpi"))
    skip("tests/validation/run_delegated_numerical_contract.R blocks 07-08 own installed MPI coverage")
  dat <- iv_interface_fixture()

  native <- suppressWarnings(npregiv(
    y = dat$y, z = dat$z, w = dat$w,
    nmulti = 1L, iterate.max = 2L
  ))
  formula <- suppressWarnings(npregiv(
    y ~ z | w, data = dat,
    nmulti = 1L, iterate.max = 2L
  ))
  modern.ll <- suppressWarnings(npregiv(
    y = dat$y, z = dat$z, w = dat$w, regtype = "ll",
    nmulti = 1L, iterate.max = 2L
  ))

  expect_identical(formula$phi, native$phi)
  expect_identical(modern.ll$phi, native$phi)
  expect_identical(formula$call[[1L]], quote(npregiv))
  expect_false("..." %in% names(formula$call))
  expect_null(attr(formula$call, ".Environment"))
  expect_identical(fitted(formula), formula$phi)
  expect_identical(gradients(formula), formula$phi.deriv.1)
  expect_equal(residuals(formula), dat$y - formula$phi, tolerance = 0)
  expect_s3_class(summary(formula), "summary.npregiv")
  expect_identical(summary(formula)$evaluated, length(formula$selection$grid))
  expect_identical(formula$method, "landweber-fridman")
  expect_identical(formula$regularization, "adaptive")
  expect_true(formula$selection$truncated)
  expect_false(formula$selection$compared)
  expect_identical(formula$smoothing.spec$effective$degree, 1L)
  expect_error(
    npregiv(y = dat$y, z = dat$z, w = dat$w,
            p = 1L, regtype = "lc", nmulti = 1L, iterate.max = 2L),
    "p is no longer supported", fixed = TRUE
  )
  expect_error(
    npregiv(y = dat$y, z = dat$z, w = dat$w,
            nomad = TRUE, nmulti = 1L, iterate.max = 2L),
    "automatic-degree NOMAD search is not available", fixed = TRUE
  )

  dat.na <- dat
  dat.na$y[c(3L, 11L)] <- NA_real_
  formula.na <- suppressWarnings(npregiv(
    y ~ z | w, data = dat.na, na.action = na.exclude,
    nmulti = 1L, iterate.max = 2L
  ))
  expect_length(formula.na$phi, nrow(dat) - 2L)
  expect_length(fitted(formula.na), nrow(dat))
  expect_true(all(is.na(fitted(formula.na)[c(3L, 11L)])))
  expect_true(all(is.na(gradients(formula.na)[c(3L, 11L)])))
  expect_true(all(is.na(residuals(formula.na)[c(3L, 11L)])))
})

test_that("npregivderiv formula and regression-consistent accessors preserve state", {
  if (identical(iv_interface_package(), "npRmpi"))
    skip("tests/validation/run_delegated_numerical_contract.R blocks 07-08 own installed MPI coverage")
  dat <- iv_interface_fixture()

  native <- suppressWarnings(npregivderiv(
    y = dat$y, z = dat$z, w = dat$w,
    nmulti = 1L, iterate.max = 2L
  ))
  formula <- suppressWarnings(npregivderiv(
    y ~ z | w, data = dat,
    nmulti = 1L, iterate.max = 2L
  ))

  expect_identical(formula$phi, native$phi)
  expect_identical(formula$phi.prime, native$phi.prime)
  expect_identical(formula$call[[1L]], quote(npregivderiv))
  expect_false("..." %in% names(formula$call))
  expect_null(attr(formula$call, ".Environment"))
  expect_identical(fitted(formula), formula$phi)
  expect_identical(gradients(formula), formula$phi.prime)
  expect_equal(residuals(formula), dat$y - formula$phi, tolerance = 0)
  expect_s3_class(summary(formula), "summary.npregivderiv")
  expect_identical(summary(formula)$evaluated, length(formula$selection$grid))
  expect_identical(formula$method, "landweber-fridman")
  expect_identical(formula$regularization, "adaptive")
  expect_true(formula$selection$truncated)
  expect_false(formula$selection$compared)
  expect_output(print(summary(formula)),
                "Instrumental Kernel Derivative Estimation", fixed = TRUE)
  expect_output(print(summary(formula)), "States evaluated", fixed = TRUE)
  expect_identical(formula$smoothing.spec$effective$regtype, "ll")
  expect_error(
    npregivderiv(y = dat$y, z = dat$z, w = dat$w,
                 nomad = "auto", nmulti = 1L, iterate.max = 2L),
    "NOMAD routing is not yet available", fixed = TRUE
  )
  expect_error(
    npregivderiv(y = dat$y, z = dat$z, w = dat$w, x = dat$w),
    "does not support a separate exogenous x", fixed = TRUE
  )
})

test_that("IV smoothing is selected by regtype and degree only", {
  pkg <- iv_interface_package()
  for (method in c("npregiv.default", "npregivderiv.default")) {
    f <- getFromNamespace(method, pkg)
    expect_false("p" %in% names(formals(f)))
    expect_identical(eval(formals(f)$regtype), c("ll", "lc", "lp"))
    expect_error(f(1:5, 1:5, 1:5, p = TRUE), "p is no longer supported", fixed = TRUE)
  }
  for (f in list(npregiv, npregivbw, npregivderiv, npregivderivbw)) {
    expect_error(f(1:5, z = 1:5, w = 1:5, p = 1L), "p is no longer supported", fixed = TRUE)
    expect_error(f(y ~ z | w, data = iv_interface_fixture(), regtype = "ll", p = 1),
                 "p is no longer supported", fixed = TRUE)
  }
  # A logical p must not partially match penalize.iteration.
  expect_error(npregiv(1:5, 1:5, 1:5, p = FALSE), "p is no longer supported", fixed = TRUE)
  resolve <- getFromNamespace(".np_iv_resolve_npregiv_smoothing", pkg)
  expect_identical(resolve(NULL, NULL, FALSE)$effective, resolve("ll", NULL, FALSE)$effective)
  expect_identical(resolve("lc", NULL, FALSE)$effective$degree, 0L)
  expect_identical(resolve("lp", 2L, FALSE)$effective$degree, 2L)
  expect_error(resolve(NULL, 2L, FALSE), "requires an explicit regtype")
  expect_error(resolve("lp", NULL, FALSE), "degree must be supplied")
})
