test_that("IV kernel activity preserves its stage, iteration and numerical call", {
  old <- options(np.messages = TRUE)
  on.exit(options(old), add = TRUE)
  x <- data.frame(x = seq(-1, 1, length.out = 96L))
  previous <- .np_progress_runtime$fit_forward
  previous.active <- .np_progress_runtime$iv_kernel_activity
  clock <- new.env(parent = emptyenv())
  clock$now <- 0
  now <- function() { clock$now <- clock$now + 2.1; clock$now }
  result <- capture_progress_shadow_trace(
    .np_progress_select_iv(expr = {
      .np_progress_iv_set_object("E[y|w]", iteration = 7L)
      value <- .np_iv_kernel_activity(nrow(x),
        .np_iv_kernel_activity(nrow(x),
          npksum(txdat = x, bws = .4, leave.one.out = TRUE)$ksum))
      expect_identical(.np_progress_runtime$fit_forward, previous)
      expect_identical(.np_progress_runtime$iv_kernel_activity, previous.active)
      expect_error(.np_iv_kernel_activity(nrow(x), stop("IV scope sentinel")),
                   "IV scope sentinel")
      expect_identical(.np_progress_runtime$fit_forward, previous)
      expect_identical(.np_progress_runtime$iv_kernel_activity, previous.active)
      value
    }), force_renderer = "single_line", now = now
  )
  lines <- vapply(result$trace, `[[`, character(1L), "line")
  events <- vapply(result$trace, `[[`, character(1L), "event")
  iv <- lines[events == "render" & grepl("IV regression (E[y|w]", lines, fixed = TRUE)]
  expect_gt(length(iv), 1L)
  expect_true(all(grepl("iteration 7", iv, fixed = TRUE)))
  expect_false(any(grepl("Fitting", lines, fixed = TRUE)))
  options(np.messages = FALSE)
  expect_identical(result$value,
                   npksum(txdat = x, bws = .4, leave.one.out = TRUE)$ksum)
})

test_that("IV activity is inert without an enabled owner", {
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  previous <- .np_progress_runtime$fit_forward
  expect_identical(.np_iv_kernel_activity(96L, 17L), 17L)
  expect_identical(.np_iv_kernel_activity(0L, 18L), 18L)
  expect_false(withVisible(.np_iv_kernel_activity(96L, invisible(17L)))$visible)
  expect_identical(.np_progress_runtime$fit_forward, previous)
})

capture_progress_shadow_with_conditions <- function(expr, force_renderer = NULL, now = function() 0) {
  messages <- character()
  warnings <- character()

  shadow <- withCallingHandlers(
    capture_progress_shadow_trace(expr, force_renderer = force_renderer, now = now),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  list(
    value = shadow$value,
    trace = shadow$trace,
    final_line = shadow$final_line,
    messages = sub("\n$", "", messages),
    warnings = warnings
  )
}

progress_time_counter <- function(start = 0, by = 2.1) {
  current <- start
  function() {
    current <<- current + by
    current
  }
}

make_iv_data <- function(n = 18) {
  set.seed(42)
  z <- runif(n)
  w <- z + rnorm(n, sd = 0.1)
  y <- z^2 + rnorm(n, sd = 0.1)
  list(y = y, z = z, w = w)
}

cached_landweber_single_line <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      dat <- make_iv_data()
      old_opts <- options(np.messages = TRUE)
      on.exit(options(old_opts), add = TRUE)
      cache <<- capture_progress_shadow_with_conditions(
        getFromNamespace(".np_iv_original_level", "np")(y = dat$y, z = dat$z, w = dat$w, method = "Landweber-Fridman", iterate.max = 2),
        force_renderer = "single_line",
        now = progress_time_counter()
      )
    }
    cache
  }
})

cached_tikhonov_single_line <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      dat <- make_iv_data()
      old_opts <- options(np.messages = TRUE)
      on.exit(options(old_opts), add = TRUE)
      cache <<- capture_progress_shadow_with_conditions(
        getFromNamespace(".np_iv_original_level", "np")(
          y = dat$y,
          z = dat$z,
          w = dat$w,
          method = "Tikhonov",
          iterate.Tikhonov = TRUE,
          iterate.Tikhonov.num = 2
        ),
        force_renderer = "single_line",
        now = progress_time_counter()
      )
    }
    cache
  }
})

cached_landweber_no_residual_smoothing <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      dat <- make_iv_data()
      old_opts <- options(np.messages = TRUE)
      on.exit(options(old_opts), add = TRUE)
      cache <<- capture_progress_shadow_with_conditions(
        getFromNamespace(".np_iv_original_level", "np")(
          y = dat$y,
          z = dat$z,
          w = dat$w,
          method = "Landweber-Fridman",
          smooth.residuals = FALSE,
          iterate.max = 2
        ),
        force_renderer = "single_line",
        now = progress_time_counter()
      )
    }
    cache
  }
})

cached_npregivderiv_parity <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      old_opts <- options(np.messages = TRUE)
      on.exit(options(old_opts), add = TRUE)

      dat <- make_iv_data()
      legacy <- capture_progress_shadow_with_conditions(
        getFromNamespace(".np_iv_original_direct", "np")(y = dat$y, z = dat$z, w = dat$w, iterate.max = 2),
        force_renderer = "legacy",
        now = progress_time_counter()
      )

      single_line <- capture_progress_shadow_with_conditions(
        getFromNamespace(".np_iv_original_direct", "np")(y = dat$y, z = dat$z, w = dat$w, iterate.max = 2),
        force_renderer = "single_line",
        now = progress_time_counter()
      )

      cache <<- list(legacy = legacy, single_line = single_line)
    }
    cache
  }
})

shadow_lines_matching <- function(shadow, pattern) {
  lines <- vapply(shadow$trace, `[[`, character(1L), "line")
  lines[grepl(pattern, lines)]
}

shadow_signature <- function(shadow, pattern) {
  lines <- vapply(shadow$trace, `[[`, character(1L), "line")
  events <- vapply(shadow$trace, `[[`, character(1L), "event")
  keep <- grepl(pattern, lines) & events == "render"

  data.frame(
    event = events[keep],
    line = lines[keep],
    stringsAsFactors = FALSE
  )
}

test_that("Landweber npregiv single-line progress reports object labels with outer iterations", {
  single_line <- cached_landweber_single_line()

  lines <- vapply(single_line$trace, `[[`, character(1L), "line")

  expect_s3_class(single_line$value, "npregiv")
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[y\\|w\\], elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[[^)]*\\|z\\], elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[y-phi\\(z\\)\\|w\\], iteration 1, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[E\\[y-phi\\(z\\)\\|w\\]\\|z\\], iteration 1, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_false(any(grepl("Iterating Landweber-Fridman solve", lines, fixed = TRUE)))
  expect_false(any(grepl("%|eta ", lines)))
})

test_that("Tikhonov npregiv single-line progress restores historical object labels", {
  single_line <- cached_tikhonov_single_line()

  lines <- vapply(single_line$trace, `[[`, character(1L), "line")

  expect_s3_class(single_line$value, "npregiv")
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[y\\|w\\], elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[E\\[y\\|w\\]\\|z\\], elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(alpha, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[phi\\(z\\)\\|w\\], iteration [0-9]+, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[E\\[phi\\(z\\)\\|w\\]\\|z\\], iteration [0-9]+, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(phi\\(z\\), iteration [0-9]+, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_false(any(grepl("Iterating Tikhonov solve", lines, fixed = TRUE)))
  expect_false(any(grepl("%|eta ", lines)))
})

test_that("Landweber npregiv without residual smoothing reports the alternate historical objects", {
  single_line <- cached_landweber_no_residual_smoothing()

  lines <- vapply(single_line$trace, `[[`, character(1L), "line")

  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[phi\\(z\\)\\|w\\], iteration 1, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
  expect_true(any(grepl("^\\[np\\] IV regression \\(E\\[E\\[y\\|w\\]-E\\[phi\\(z\\)\\|w\\]\\|z\\], iteration 1, elapsed [0-9]+\\.[0-9]s\\)$", lines)))
})

test_that("npregivderiv single-line progress matches legacy semantics", {
  parity <- cached_npregivderiv_parity()
  legacy <- parity$legacy
  single_line <- parity$single_line

  pattern <- "^\\[np\\] IV derivative"
  lines <- shadow_lines_matching(single_line, pattern)

  expect_s3_class(single_line$value, "npregivderiv")
  expect_equal(shadow_signature(single_line, pattern), shadow_signature(legacy, pattern))
  prep <- "f_Z(z), S_Z(z)"
  expect_false(any(grepl(prep, single_line$messages, fixed = TRUE)))
  expect_false(any(grepl(prep, legacy$messages, fixed = TRUE)))
  expect_true(endsWith(lines[[1L]], prep))
  expect_true(endsWith(lines[[2L]], "E[y|w]"))
  expect_false(grepl("elapsed 0.0s", lines[[2L]], fixed = TRUE))
  expect_true(any(grepl("^\\[np\\] IV derivative\\.\\.\\. elapsed [0-9]+\\.[0-9]s: E\\[y\\|w\\]$", lines)))
  expect_true(any(grepl("^\\[np\\] IV derivative\\.\\.\\. elapsed [0-9]+\\.[0-9]s: d/dz E\\[y\\|z\\]$", lines)))
  expect_true(any(grepl("E\\[y-phi_0\\(z\\)\\|w\\]$", lines)))
  expect_true(any(grepl("T\\*\\{E\\[y-phi_0\\(z\\)\\|w\\]\\}$", lines)))
  expect_true(any(grepl("iteration 1, elapsed [0-9]+\\.[0-9]s: E\\[y-phi\\(z\\)\\|w\\]$", lines)))
  expect_true(any(grepl("iteration 1, elapsed [0-9]+\\.[0-9]s: T\\*\\{E\\[y-phi\\(z\\)\\|w\\]\\}$", lines)))
  expect_false(any(grepl("iteration 0", lines, fixed = TRUE)))
  expect_false(any(grepl("iteration 2, .*T\\*", lines)))
  expect_false(any(grepl("Iterating Landweber-Fridman derivative solve|updating phi|E\\(mu\\|w\\)", lines)))
})

test_that("npregivderiv progress labels initialization and component routes truthfully", {
  dat <- make_iv_data()
  old_opts <- options(np.messages = TRUE)
  on.exit(options(old_opts), add = TRUE)

  capture_route <- function(...) {
    capture_progress_shadow_with_conditions(
      getFromNamespace(".np_iv_original_direct", "np")(y = dat$y, z = dat$z, w = dat$w,
                   nmulti = 1L, iterate.max = 2L, ...),
      force_renderer = "single_line",
      now = progress_time_counter()
    )
  }
  route_lines <- function(x) {
    lines <- vapply(x$trace, `[[`, character(1L), "line")
    lines[grepl("^\\[np\\] IV derivative", lines)]
  }

  component <- route_lines(capture_route(smooth.residuals = FALSE))
  expect_true(any(grepl("E\\[phi_0\\(z\\)\\|w\\]$", component)))
  expect_true(any(grepl("iteration 1, .*E\\[phi\\(z\\)\\|w\\]$", component)))
  expect_true(any(grepl("T\\*\\{E\\[y-phi\\(z\\)\\|w\\]\\}$", component)))

  nested <- route_lines(capture_route(start.from = "EEywz"))
  expect_true(any(grepl("d/dz E\\[E\\[y\\|w\\]\\|z\\]$", nested)))

  supplied <- route_lines(capture_route(starting.values = rep(0, length(dat$y))))
  expect_false(any(grepl("d/dz", supplied, fixed = TRUE)))
})

test_that("npregivderiv releases its progress owner after an internal error", {
  dat <- make_iv_data()
  old_opts <- options(np.messages = TRUE)
  on.exit(options(old_opts), add = TRUE)
  registry <- getFromNamespace(".np_progress_registry", "np")

  expect_error(
    capture_progress_shadow_with_conditions(
      npregivderiv(y = dat$y, z = dat$z, w = dat$w,
                   bwmethod = "invalid", nmulti = 1L, iterate.max = 2L),
      force_renderer = "single_line",
      now = progress_time_counter()
    ),
    "invalid|arg"
  )
  expect_null(registry$active_id)

  reuse <- capture_progress_shadow_with_conditions(
    npregivderiv(y = dat$y, z = dat$z, w = dat$w,
                 nmulti = 1L, iterate.max = 2L),
    force_renderer = "single_line",
    now = progress_time_counter()
  )
  expect_s3_class(reuse$value, "npregivderiv")
  expect_null(registry$active_id)
})

test_that("npregivderiv mathematical labels fit ordinary terminal budgets", {
  fit <- getFromNamespace(".np_progress_fit_single_line", "np")
  labels <- c(
    "[np] IV derivative... iteration 1000, elapsed 1234.5s: T*{E[y-phi(z)|w]}",
    "[npRmpi] IV derivative... iteration 1000, elapsed 1234.5s: T*{E[y-phi(z)|w]}"
  )

  for(width in c(76L, 80L, 116L, 120L)) {
    for(label in labels) {
      fitted <- fit(label, max_width=width)
      expect_lte(nchar(fitted, type="width"), width)
      expect_match(fitted, "iteration 1000", fixed=TRUE)
      expect_match(fitted, "elapsed 1234.5s", fixed=TRUE)
      expect_match(fitted, "T*{E[y-phi(z)|w]}", fixed=TRUE)
    }
  }
})

test_that("npregivderiv progress preserves disabled and absent message options", {
  dat <- make_iv_data()
  original <- options()
  had_option <- "np.messages" %in% names(original)
  original_value <- original[["np.messages"]]
  on.exit({
    if(had_option) {
      options(np.messages=original_value)
    } else {
      options(np.messages=NULL)
    }
  }, add=TRUE)

  options(np.messages=FALSE)
  disabled <- capture_progress_shadow_with_conditions(
    npregivderiv(y=dat$y, z=dat$z, w=dat$w,
                 nmulti=1L, iterate.max=2L),
    now=progress_time_counter()
  )
  expect_length(disabled$trace, 0L)
  expect_identical(getOption("np.messages"), FALSE)

  options(np.messages=NULL)
  absent <- suppressWarnings(suppressMessages(npregivderiv(
    y=dat$y, z=dat$z, w=dat$w, nmulti=1L, iterate.max=2L
  )))
  expect_s3_class(absent, "npregivderiv")
  expect_false("np.messages" %in% names(options()))
})

test_that("npregivderiv releases its owner after failures at each slow stage", {
  dat <- make_iv_data()
  old_opts <- options(np.messages=TRUE)
  on.exit(options(old_opts), add=TRUE)
  registry <- getFromNamespace(".np_progress_registry", "np")
  original_stage_args <- getFromNamespace(".np_iv_deriv_stage_args", "np")

  fail_iv_call <- function(target) {
    calls <- 0L
    injected <- function(smoothing.spec, txdat, role="w") {
      calls <<- calls + 1L
      if(calls == target) stop("injected derivative-stage failure")
      original_stage_args(smoothing.spec, txdat, role)
    }

    expect_error(
      with_np_progress_bindings(
        list(.np_iv_deriv_stage_args=injected),
        capture_progress_shadow_with_conditions(
          npregivderiv(y=dat$y, z=dat$z, w=dat$w,
                       nmulti=1L, iterate.max=2L),
          force_renderer="single_line",
          now=progress_time_counter()
        )
      ),
      "injected derivative-stage failure"
    )
    expect_null(registry$active_id)
  }

  ## E[y|w], automatic derivative start, initial residual, and the fixed residual bandwidth.
  for(target in 1:3) fail_iv_call(target)

  original_npksum <- getFromNamespace("npksum", "np")
  injected_adjoint <- function(...) {
    args <- list(...)
    is_adjoint <- identical(args[["operator"]], "integral") &&
      identical(args[["ukertype"]], "liracine") &&
      isTRUE(args[["bandwidth.divide"]])
    if(is_adjoint) stop("injected derivative-adjoint failure")
    do.call(original_npksum, args)
  }
  expect_error(
    with_np_progress_bindings(
      list(npksum=injected_adjoint),
      capture_progress_shadow_with_conditions(
        npregivderiv(y=dat$y, z=dat$z, w=dat$w,
                     nmulti=1L, iterate.max=2L),
        force_renderer="single_line",
        now=progress_time_counter()
      )
    ),
    "injected derivative-adjoint failure"
  )
  expect_null(registry$active_id)

  reuse <- suppressWarnings(suppressMessages(npregivderiv(
    y=dat$y, z=dat$z, w=dat$w, nmulti=1L, iterate.max=2L
  )))
  expect_s3_class(reuse, "npregivderiv")
  expect_null(registry$active_id)
})

test_that("npregiv proof-slice progress respects np.messages FALSE", {
  dat <- make_iv_data()
  old_opts <- options(np.messages = FALSE)
  on.exit(options(old_opts), add = TRUE)

  res <- capture_progress_shadow_with_conditions(
    npregiv(y = dat$y, z = dat$z, w = dat$w, method = "landweber-fridman", iterate.max = 2),
    now = progress_time_counter()
  )

  expect_length(res$messages, 0)
  expect_length(res$trace, 0)
})

test_that("npregivderiv proof-slice progress respects suppressMessages", {
  dat <- make_iv_data()
  old_opts <- options(np.messages = TRUE)
  on.exit(options(old_opts), add = TRUE)

  res <- capture_progress_shadow_with_conditions(
    suppressMessages(npregivderiv(y = dat$y, z = dat$z, w = dat$w, iterate.max = 2)),
    now = progress_time_counter()
  )

  expect_length(res$messages, 0)
  expect_length(res$trace, 0)
})

test_that("IV weights count completed panels and release deferred actions", {
  old <- options(np.messages = TRUE)
  on.exit(options(old), add = TRUE)
  op <- list(n = 2L, m = 129L, transpose = function(rhs) rhs[1:2,,drop = FALSE],
             apply = function(rhs) { .np_iv_hat_pulse(); rhs }, offset = function() 0)
  check <- function(expr) capture_progress_shadow_trace(
    expr, force_renderer = "single_line", now = progress_time_counter())
  panel <- check(.np_iv_hat_run("Preparing IV weights",
    .np_iv_hat_result(op, "matrix", stop("unused response"))))
  expect_identical(dim(panel$value), c(129L, 2L))
  lines <- vapply(panel$trace, `[[`, character(1L), "line")
  expect_true(any(grepl("IV weight rows 128/129", lines, fixed = TRUE)))
  expect_error(check(.np_iv_hat_run("Preparing IV weights",
    .np_iv_hat_result(op, "constraint", stop("late response")))), "late response")
  expect_null(.np_progress_registry$active_id)
  expect_null(.np_progress_runtime$iv_hat)
  saved <- check(.np_iv_hat_run("Preparing IV weights",
    .np_iv_hat_result(op, "operator", NULL)))$value
  expect_null(.np_progress_registry$active_id)
  expect_null(.np_progress_runtime$iv_hat)
  expect_identical(formals(saved$apply), formals(op$apply))
  expect_identical(formals(saved$offset), formals(op$offset))
  applied <- check(saved$apply(7L))
  expect_identical(applied$value, 7L)
  lines <- vapply(applied$trace, `[[`, character(1L), "line")
  expect_true(any(grepl("Applying IV weights", lines, fixed = TRUE)))
  expect_null(.np_progress_registry$active_id)
  expect_null(.np_progress_runtime$iv_hat)
})

test_that("IV derivative cleanup can use the last width without probing the terminal", {
  old <- options(np.messages = TRUE)
  on.exit(options(old), add = TRUE)
  n <- 0L
  width <- function() {
    n <<- n + 1L
    if (n == 1L) 80L else 32L
  }
  res <- with_np_progress_bindings(list(.np_progress_output_width = width),
    capture_progress_shadow_trace({
      state <- .np_progress_begin("IV derivative", surface = "iv_solve")
      state <- .np_progress_show_now(state, detail = "f_Z(z), S_Z(z)")
      state <- .np_progress_step_at(state, .np_progress_now(), detail = "E[y|w]", force = TRUE)
      state$finish_width <- state$last_render_width
      .np_progress_end(state, detail = "E[y|w]")
    }, force_renderer = "single_line", now = progress_time_counter()))
  expect_identical(n, 2L)
  expect_identical(vapply(res$trace, `[[`, "", "event"), c("render", "render", "finish"))
  expect_lte(nchar(res$trace[[2L]]$render_line, type = "width"), 32L)
  expect_identical(res$trace[[3L]]$last_width, nchar(res$trace[[2L]]$render_line, type = "width"))
  expect_null(.np_progress_registry$active_id)
})

test_that("adaptive IV progress counts candidates or cases and releases its line", {
  skip_on_cran()
  dat <- make_iv_data()
  opts <- options(np.messages=TRUE)
  on.exit(options(opts),add=TRUE)
  registry <- getFromNamespace(".np_progress_registry","np")
  for (f in list(npregiv,npregivderiv)) for (method in c("landweber-fridman","tikhonov")) {
    shadow <- capture_progress_shadow_with_conditions(
      f(dat$y,dat$z,dat$w,method=method,nmulti=1L),
      force_renderer="single_line",now=progress_time_counter())
    lines <- vapply(shadow$trace, "[[", character(1L), "line")
    expect_true(any(grepl(if (method=="tikhonov") "IV penalties" else "IV iterations",lines)))
    expect_true(any(grepl("IV case contributions",lines)))
    expect_null(registry$active_id)
  }
})
