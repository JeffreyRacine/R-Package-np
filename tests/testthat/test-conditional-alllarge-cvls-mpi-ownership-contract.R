locate_conditional_alllarge_source <- function() {
  roots <- unique(c(
    Sys.getenv("NP_SOURCE_ROOT", unset = ""),
    normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE),
    normalizePath(getwd(), mustWork = FALSE)
  ))
  roots <- roots[nzchar(roots)]
  for (root in roots) {
    path <- file.path(root, "src", "jksum.c")
    if (file.exists(path))
      return(path)
  }
  NULL
}

extract_conditional_alllarge_region <- function(source, start, finish) {
  starts <- gregexpr(start, source, fixed = TRUE)[[1L]]
  if (length(starts) != 1L || starts[[1L]] < 1L)
    stop("all-large region requires one start anchor", call. = FALSE)
  first <- starts[[1L]]
  tail <- substring(source, first, nchar(source))
  finishes <- gregexpr(finish, tail, fixed = TRUE)[[1L]]
  if (length(finishes) != 1L || finishes[[1L]] <= 1L)
    stop("all-large region requires one ordered finish anchor", call. = FALSE)
  last <- finishes[[1L]]

  expect_gt(first, 0L)
  expect_gt(last, 0L)
  substring(tail, 1L, last - 1L)
}

test_that("local density all-large CVLS remains ownership-free", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  local <- extract_conditional_alllarge_region(
    source,
    "static int np_conditional_density_cvls_lp_all_large_stream(",
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_density_cvls_lp_all_large_parallel_stream("
    )
  )

  expect_match(local, "np_conditional_lp_all_large_build_conv_quad(",
               fixed = TRUE)
  expect_match(local, "*cv += quad - 2.0*lin;", fixed = TRUE)
  expect_false(grepl("np_objective_outer_", local, fixed = TRUE))
  expect_false(grepl("num_train*num_train", local, fixed = TRUE))
})

test_that("MPI density all-large CVLS owns complete rows", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  parallel <- extract_conditional_alllarge_region(
    source,
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_density_cvls_lp_all_large_parallel_stream("
    ),
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_density_cvls_lp_all_large_dispatch("
    )
  )

  expect_match(parallel, "np_conditional_outer_preflight_failed(", fixed = TRUE)
  expect_match(parallel, "np_objective_outer_buffer_prepare(", fixed = TRUE)
  expect_match(parallel, "np_objective_outer_owned_rows(", fixed = TRUE)
  expect_match(parallel, "contributions[i] = quad - 2.0*lin;", fixed = TRUE)
  expect_match(parallel, "np_conditional_outer_buffer_finish(", fixed = TRUE)
  expect_match(parallel, '"NP_RMPI_INJECT_CDEN_CVLS_FAIL_RANK"',
               fixed = TRUE)
  expect_match(parallel, "np_conditional_y_row_stream_op_core_suppress(",
               fixed = TRUE)
  expect_match(parallel, "committed = 1;", fixed = TRUE)
  expect_match(parallel, "NP_CONDITIONAL_ALL_LARGE_FAILURE", fixed = TRUE)
  expect_false(grepl("num_train*num_train", parallel, fixed = TRUE))
  expect_false(grepl("alloc_matd(ctx.num_train, ctx.num_train)",
                     parallel, fixed = TRUE))
})

test_that("density all-large dispatcher isolates local and MPI owners", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  dispatch <- extract_conditional_alllarge_region(
    source,
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_density_cvls_lp_all_large_dispatch("
    ),
    "static int np_conditional_distribution_cvls_lp_all_large_stream("
  )

  expect_match(dispatch, "np_objective_outer_rows_enabled(", fixed = TRUE)
  expect_match(
    dispatch,
    "np_conditional_density_cvls_lp_all_large_parallel_stream(",
    fixed = TRUE
  )
  expect_match(
    dispatch,
    "np_conditional_density_cvls_lp_all_large_stream(",
    fixed = TRUE
  )
  calls <- gregexpr(
    "np_conditional_density_cvls_lp_all_large_dispatch(",
    source,
    fixed = TRUE
  )[[1L]]
  expect_length(calls[calls > 0L], 2L)
})

test_that("local distribution all-large CVLS remains ownership-free", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  local <- extract_conditional_alllarge_region(
    source,
    "static int np_conditional_distribution_cvls_lp_all_large_stream(",
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_distribution_cvls_lp_all_large_parallel_stream("
    )
  )

  expect_match(local, "double threshold_loss = 0.0;", fixed = TRUE)
  expect_match(local, "threshold_loss += tvd*tvd;", fixed = TRUE)
  expect_match(local, "cv_accumulator += threshold_loss;", fixed = TRUE)
  expect_match(local, "np_conditional_lp_all_large_row_fit(", fixed = TRUE)
  expect_false(grepl("np_objective_outer_", local, fixed = TRUE))
  expect_false(grepl("num_train*num_train", local, fixed = TRUE))
})

test_that("MPI distribution all-large CVLS owns complete evaluation rows", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  parallel <- extract_conditional_alllarge_region(
    source,
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_distribution_cvls_lp_all_large_parallel_stream("
    ),
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_distribution_cvls_lp_all_large_dispatch("
    )
  )

  expect_match(parallel, "np_conditional_outer_preflight_failed(", fixed = TRUE)
  expect_match(parallel, "np_objective_outer_buffer_prepare(", fixed = TRUE)
  expect_match(parallel, "np_objective_outer_owned_rows(", fixed = TRUE)
  expect_match(parallel, "contributions[j] = row_loss;", fixed = TRUE)
  expect_match(parallel, "np_conditional_outer_buffer_finish(", fixed = TRUE)
  expect_match(parallel, '"NP_RMPI_INJECT_CDIST_CVLS_FAIL_RANK"',
               fixed = TRUE)
  expect_match(parallel, "row_loss += difference*difference;", fixed = TRUE)
  expect_match(parallel, "total += contributions[j];", fixed = TRUE)
  expect_match(parallel, "np_distribution_cvls_finalize(total, ctx.num_train, num_eval,", fixed = TRUE)
  expect_match(parallel, "cdfontrain_extern, cv) != NP_DISTRIBUTION_CVLS_FINALIZE_OK", fixed = TRUE)
  expect_match(parallel, "committed = 1;", fixed = TRUE)
  expect_match(parallel, "NP_CONDITIONAL_ALL_LARGE_FAILURE", fixed = TRUE)
  expect_false(grepl("num_train*num_train", parallel, fixed = TRUE))
  expect_false(grepl("alloc_matd(ctx.num_train, ctx.num_train)",
                     parallel, fixed = TRUE))
})

test_that("distribution all-large dispatcher isolates local and MPI owners", {
  path <- locate_conditional_alllarge_source()
  skip_if(is.null(path), "package source unavailable")
  source <- paste(readLines(path, warn = FALSE), collapse = "\n")
  dispatch <- extract_conditional_alllarge_region(
    source,
    paste0(
      "static NPConditionalAllLargeCvStatus\n",
      "np_conditional_distribution_cvls_lp_all_large_dispatch("
    ),
    paste0(
      "static int np_conditional_density_cvml_lp_block_stream(double *vector_scale_factor,\n",
      "                                                       double *cv);"
    )
  )

  expect_match(dispatch, "np_objective_outer_rows_enabled(", fixed = TRUE)
  expect_match(
    dispatch,
    "np_conditional_distribution_cvls_lp_all_large_parallel_stream(",
    fixed = TRUE
  )
  expect_match(
    dispatch,
    "np_conditional_distribution_cvls_lp_all_large_stream(",
    fixed = TRUE
  )
  calls <- gregexpr(
    "np_conditional_distribution_cvls_lp_all_large_dispatch(",
    source,
    fixed = TRUE
  )[[1L]]
  expect_length(calls[calls > 0L], 4L)
  failures <- gregexpr(
    "all_large_status == NP_CONDITIONAL_ALL_LARGE_FAILURE",
    source,
    fixed = TRUE
  )[[1L]]
  expect_length(failures[failures > 0L], 4L)
})
