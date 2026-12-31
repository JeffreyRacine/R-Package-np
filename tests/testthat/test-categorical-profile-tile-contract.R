profile_empty_matrix <- function(n) {
  matrix(numeric(), nrow = n, ncol = 0L)
}

profile_unordered_kernel <- function(train, eval, lambda, ncat, kernel, operator) {
  same <- train == eval
  if (kernel == 0L) {
    normal <- ifelse(same, 1 - lambda, lambda / (ncat - 1))
    convolution <- ifelse(
      same,
      (1 - lambda)^2 + lambda^2 / (ncat - 1),
      lambda / (ncat - 1) *
        (2 * (1 - lambda) + (ncat - 2) * lambda / (ncat - 1))
    )
    derivative <- ifelse(same, -1, 1 / (ncat - 1))
  } else {
    inverse_norm <- 1 / ((ncat - 1) * lambda + 1)
    normal <- ifelse(same, 1, lambda) * inverse_norm
    convolution <- ifelse(
      same,
      1 + (ncat - 1) * lambda^2,
      lambda * (2 + (ncat - 2) * lambda)
    ) * inverse_norm^2
    derivative <- ifelse(
      same,
      (1 - ncat) * inverse_norm^2,
      inverse_norm * (lambda * (1 - ncat) * inverse_norm + 1)
    )
  }
  switch(
    as.character(operator),
    `0` = normal,
    `1` = convolution,
    `2` = derivative,
    `3` = normal,
    stop("unsupported unordered oracle operator")
  )
}

profile_ordered_normal <- function(train, eval, lambda, support, kernel) {
  distance <- abs(train - eval)
  if (kernel == 0L) {
    return(ifelse(distance == 0, 1 - lambda,
                  0.5 * (1 - lambda) * lambda^distance))
  }
  if (kernel == 1L) {
    return(lambda^distance)
  }
  if (kernel == 2L) {
    return(lambda^distance * (1 - lambda) / (1 + lambda))
  }
  denominator <- vapply(
    train,
    function(value) sum(lambda^abs(value - support)),
    numeric(1)
  )
  ifelse(denominator > 0, lambda^distance / denominator, 0)
}

profile_ordered_derivative <- function(train, eval, lambda, support, kernel) {
  distance <- as.integer(abs(train - eval))
  if (kernel == 0L) {
    return(ifelse(
      distance == 0L,
      -1,
      0.5 * lambda^(distance - 1L) * (distance - (distance + 1) * lambda)
    ))
  }
  if (kernel == 1L) {
    return(ifelse(distance == 0L, 0,
                  distance * lambda^(distance - 1L)))
  }
  if (kernel == 2L) {
    return(lambda^(distance - 1L) *
             (distance * (1 - lambda^2) - 2 * lambda) / (1 + lambda)^2)
  }

  vapply(seq_along(train), function(i) {
    distances <- as.integer(abs(train[[i]] - support))
    terms <- lambda^distances
    derivatives <- ifelse(
      distances == 0L,
      0,
      distances * lambda^(distances - 1L)
    )
    numerator <- lambda^distance[[i]]
    numerator_derivative <- if (distance[[i]] == 0L) {
      0
    } else {
      distance[[i]] * lambda^(distance[[i]] - 1L)
    }
    denominator <- sum(terms)
    (numerator_derivative * denominator -
       numerator * sum(derivatives)) / denominator^2
  }, numeric(1))
}

profile_ordered_convolution <- function(train, eval, lambda, support, kernel,
                                        finite_support) {
  if (finite_support) {
    return(vapply(seq_along(train), function(i) {
      sum(
        profile_ordered_normal(
          rep(train[[i]], length(support)),
          support,
          lambda,
          support,
          kernel
        ) *
          profile_ordered_normal(
            rep(eval, length(support)),
            support,
            lambda,
            support,
            kernel
          )
      )
    }, numeric(1)))
  }

  distance <- as.integer(abs(train - eval))
  if (kernel == 0L) {
    return(ifelse(
      distance == 0L,
      0.5 * (1 - lambda)^2 * (1 + 1 / (1 - lambda^2)),
      (0.5 * (1 - lambda))^2 * lambda^distance *
        (1 + distance + 2 / (1 - lambda^2))
    ))
  }
  if (kernel == 1L) {
    return(numeric(length(train)))
  }
  if (kernel == 2L) {
    scale <- ((1 - lambda) / (1 + lambda))^2
    return(scale * lambda^distance *
             ((1 + lambda^2) / (1 - lambda^2) + distance))
  }
  vapply(seq_along(train), function(i) {
    train_denominator <- sum(lambda^abs(train[[i]] - support))
    eval_denominator <- sum(lambda^abs(eval - support))
    sum(
      lambda^abs(train[[i]] - support) *
        lambda^abs(eval - support)
    ) / (train_denominator * eval_denominator)
  }, numeric(1))
}

profile_ordered_integral <- function(train, eval, lambda, support, kernel) {
  if (kernel == 0L) {
    return(vapply(train, function(center) {
      pmf <- function(z) ifelse(z == center, 1 - lambda,
        0.5 * (1 - lambda) * lambda^abs(z - center))
      anchor <- 0.5 + 0.5 * pmf(center)
      if (eval == center) return(anchor)
      if (eval > center)
        return(anchor + sum(pmf(seq.int(center + 1L, eval))))
      anchor - sum(pmf(seq.int(eval + 1L, center)))
    }, numeric(1L)))
  }
  if (kernel == 1L) {
    return(vapply(train, function(value) {
      sum(lambda^abs(value - support[support <= eval]))
    }, numeric(1)))
  }
  if (kernel == 2L) {
    distance <- as.integer(abs(eval - train))
    geometric <- lambda^distance / (1 + lambda)
    return(ifelse(eval < train, geometric, 1 - lambda * geometric))
  }
  vapply(train, function(value) {
    denominator <- sum(lambda^abs(value - support))
    sum(lambda^abs(value - support[support <= eval])) / denominator
  }, numeric(1))
}

profile_ordered_kernel <- function(train, eval, lambda, support, kernel,
                                   operator, finite_support = FALSE) {
  switch(
    as.character(operator),
    `0` = profile_ordered_normal(train, eval, lambda, support, kernel),
    `1` = profile_ordered_convolution(
      train, eval, lambda, support, kernel, finite_support
    ),
    `2` = profile_ordered_derivative(train, eval, lambda, support, kernel),
    `3` = profile_ordered_integral(train, eval, lambda, support, kernel),
    stop("unsupported ordered oracle operator")
  )
}

profile_tile_call <- function(train_unordered, train_ordered,
                              eval_unordered, eval_ordered,
                              kernel_unordered, kernel_ordered,
                              operator, lambda, ncat, supports,
                              eval_start = 1L,
                              eval_count = nrow(eval_unordered)) {
  package <- if ("npRmpi" %in% loadedNamespaces()) "npRmpi" else "np"
  tile <- getFromNamespace(".np_categorical_profile_kernel_tile", package)
  tile(
    train_unordered,
    train_ordered,
    eval_unordered,
    eval_ordered,
    kernel_unordered,
    kernel_ordered,
    operator,
    lambda,
    ncat,
    supports,
    eval_start,
    eval_count
  )
}

test_that("categorical profile tiles match independent unordered formulas", {
  train <- matrix(c(1, 2, 1, 3, 2, 3), ncol = 1L)
  eval <- matrix(c(1, 3, 2), ncol = 1L)
  empty_train <- profile_empty_matrix(nrow(train))
  empty_eval <- profile_empty_matrix(nrow(eval))

  for (kernel in 0:1) {
    for (operator in 0:3) {
      actual <- profile_tile_call(
        train, empty_train, eval, empty_eval,
        kernel, integer(), operator, 0.27, 3L, list(NULL)
      )
      expected <- vapply(eval[, 1L], function(value) {
        profile_unordered_kernel(
          train[, 1L], value, 0.27, 3L, kernel, operator
        )
      }, numeric(nrow(train)))
      expect_equal(actual, expected, tolerance = 1e-14)
    }
  }
})

test_that("categorical profile tiles match independent ordered formulas", {
  support <- as.double(1:4)
  train <- matrix(c(1, 2, 4, 3, 1, 4), ncol = 1L)
  eval <- matrix(c(1, 3, 4), ncol = 1L)
  empty_train <- profile_empty_matrix(nrow(train))
  empty_eval <- profile_empty_matrix(nrow(eval))

  for (kernel in 0:3) {
    for (operator in 0:3) {
      actual <- profile_tile_call(
        empty_train, train, empty_eval, eval,
        integer(), kernel, operator, 0.31, 4L, list(support)
      )
      expected <- vapply(eval[, 1L], function(value) {
        profile_ordered_kernel(
          train[, 1L],
          value,
          0.31,
          support,
          kernel,
          operator,
          finite_support = operator == 1L && kernel == 1L
        )
      }, numeric(nrow(train)))
      expect_equal(actual, expected, tolerance = 2e-14)
    }
  }
})

test_that("mixed categorical dimensions retain product and tile order", {
  train_unordered <- cbind(
    c(1, 2, 1, 3, 2, 3),
    c(2, 2, 1, 1, 2, 1)
  )
  eval_unordered <- cbind(c(1, 3, 2, 1), c(2, 1, 2, 1))
  train_ordered <- cbind(
    c(1, 2, 4, 3, 1, 4),
    c(3, 2, 1, 2, 3, 1)
  )
  eval_ordered <- cbind(c(1, 3, 4, 2), c(2, 1, 3, 2))
  supports <- list(NULL, NULL, as.double(1:4), as.double(1:3))
  kernels_u <- c(0L, 1L)
  kernels_o <- c(1L, 3L)
  operators <- c(0L, 1L, 1L, 2L)
  lambdas <- c(0.21, 0.38, 0.29, 0.34)
  ncats <- c(3L, 2L, 4L, 3L)

  dense <- profile_tile_call(
    train_unordered, train_ordered,
    eval_unordered, eval_ordered,
    kernels_u, kernels_o, operators, lambdas, ncats, supports
  )
  tiled <- cbind(
    profile_tile_call(
      train_unordered, train_ordered,
      eval_unordered, eval_ordered,
      kernels_u, kernels_o, operators, lambdas, ncats, supports,
      eval_start = 1L, eval_count = 2L
    ),
    profile_tile_call(
      train_unordered, train_ordered,
      eval_unordered, eval_ordered,
      kernels_u, kernels_o, operators, lambdas, ncats, supports,
      eval_start = 3L, eval_count = 2L
    )
  )
  expected <- vapply(seq_len(nrow(eval_unordered)), function(row) {
    profile_unordered_kernel(
      train_unordered[, 1L], eval_unordered[row, 1L],
      lambdas[[1L]], ncats[[1L]], kernels_u[[1L]], operators[[1L]]
    ) *
      profile_unordered_kernel(
        train_unordered[, 2L], eval_unordered[row, 2L],
        lambdas[[2L]], ncats[[2L]], kernels_u[[2L]], operators[[2L]]
      ) *
      profile_ordered_kernel(
        train_ordered[, 1L], eval_ordered[row, 1L],
        lambdas[[3L]], supports[[3L]], kernels_o[[1L]], operators[[3L]],
        finite_support = TRUE
      ) *
      profile_ordered_kernel(
        train_ordered[, 2L], eval_ordered[row, 2L],
        lambdas[[4L]], supports[[4L]], kernels_o[[2L]], operators[[4L]],
        finite_support = TRUE
      )
  }, numeric(nrow(train_unordered)))

  expect_identical(tiled, dense)
  expect_equal(dense, expected, tolerance = 3e-14)
})

test_that("ordered convolution dispatch follows each coordinate kernel", {
  empty_train <- profile_empty_matrix(6L)
  empty_eval <- profile_empty_matrix(3L)
  train_ordered <- cbind(
    c(1, 2, 4, 3, 1, 4),
    c(3, 2, 1, 2, 3, 1)
  )
  eval_ordered <- cbind(c(1, 3, 4), c(2, 1, 3))
  supports <- list(as.double(1:4), as.double(1:3))
  kernels <- c(3L, 1L)
  operators <- c(0L, 1L)
  lambdas <- c(0.31, 0.27)

  actual <- profile_tile_call(
    empty_train, train_ordered, empty_eval, eval_ordered,
    integer(), kernels, operators, lambdas, c(4L, 3L), supports
  )
  expected <- vapply(seq_len(nrow(eval_ordered)), function(row) {
    profile_ordered_kernel(
      train_ordered[, 1L], eval_ordered[row, 1L], lambdas[[1L]],
      supports[[1L]], kernels[[1L]], operators[[1L]]
    ) *
      profile_ordered_kernel(
        train_ordered[, 2L], eval_ordered[row, 2L], lambdas[[2L]],
        supports[[2L]], kernels[[2L]], operators[[2L]],
        finite_support = TRUE
      )
  }, numeric(nrow(train_ordered)))

  expect_equal(actual, expected, tolerance = 3e-14)
})

test_that("profile tiles are independent of categorical compression policy", {
  train_unordered <- matrix(c(1, 2, 1, 3, 2, 3), ncol = 1L)
  eval_unordered <- matrix(c(1, 3, 2), ncol = 1L)
  train_ordered <- matrix(c(1, 2, 4, 3, 1, 4), ncol = 1L)
  eval_ordered <- matrix(c(1, 3, 4), ncol = 1L)
  arguments <- list(
    train_unordered, train_ordered,
    eval_unordered, eval_ordered,
    1L, 3L, c(0L, 2L), c(0.27, 0.31),
    c(3L, 4L), list(NULL, as.double(1:4))
  )
  previous <- options(np.categorical.compress = TRUE)
  on.exit(options(previous), add = TRUE)
  compressed <- do.call(profile_tile_call, arguments)
  options(np.categorical.compress = FALSE)
  uncompressed <- do.call(profile_tile_call, arguments)

  expect_identical(compressed, uncompressed)
})

test_that("high-cardinality profiles stream through bounded tiles", {
  ntrain <- 20000L
  neval <- 257L
  tile_width <- 13L
  train_unordered <- matrix(as.double((seq_len(ntrain) - 1L) %% 17L + 1L),
                            ncol = 1L)
  eval_unordered <- matrix(as.double((seq_len(neval) * 7L) %% 17L + 1L),
                           ncol = 1L)
  train_ordered <- matrix(as.double((seq_len(ntrain) * 3L) %% 23L + 1L),
                          ncol = 1L)
  eval_ordered <- matrix(as.double((seq_len(neval) * 5L) %% 23L + 1L),
                         ncol = 1L)
  selected <- c(1L, ntrain %/% 2L, ntrain)
  support <- as.double(seq_len(23L))
  lambda <- c(0.19, 0.28)

  for (start in seq.int(1L, neval, by = tile_width)) {
    count <- min(tile_width, neval - start + 1L)
    actual <- profile_tile_call(
      train_unordered, train_ordered,
      eval_unordered, eval_ordered,
      0L, 2L, c(0L, 0L), lambda, c(17L, 23L),
      list(NULL, support), eval_start = start, eval_count = count
    )
    evaluation_rows <- seq.int(start, length.out = count)
    expected <- vapply(evaluation_rows, function(row) {
      profile_unordered_kernel(
        train_unordered[selected, 1L], eval_unordered[row, 1L],
        lambda[[1L]], 17L, 0L, 0L
      ) *
        profile_ordered_kernel(
          train_ordered[selected, 1L], eval_ordered[row, 1L],
          lambda[[2L]], support, 2L, 0L
        )
    }, numeric(length(selected)))

    expect_identical(dim(actual), c(ntrain, count))
    expect_lt(as.numeric(object.size(actual)), 3 * 1024^2)
    expect_equal(actual[selected, , drop = FALSE], expected, tolerance = 1e-14)
  }
})

test_that("an explicit categorical result may cross a cache target", {
  skip_on_cran()
  n <- 8193L
  m <- 1024L
  train <- matrix(rep_len(c(1, 2), n), ncol = 1L)
  eval <- matrix(rep_len(c(1, 2), m), ncol = 1L)
  actual <- profile_tile_call(
    train, profile_empty_matrix(n), eval, profile_empty_matrix(m),
    0L, integer(), 0L, 0.2, 2L, list(NULL), eval_count = m
  )
  expect_identical(dim(actual), c(n, m))
  expect_equal(actual[, m], ifelse(train[, 1L] == 2, 0.8, 0.2))
})

test_that("categorical profile tile failures are explicit and bounded", {
  train <- matrix(as.double(rep(1:2, 5000L)), ncol = 1L)
  eval <- matrix(as.double(rep(1:2, 500L)), ncol = 1L)
  empty_train <- profile_empty_matrix(nrow(train))
  empty_eval <- profile_empty_matrix(nrow(eval))
  call <- function(...) {
    profile_tile_call(
      train, empty_train, eval, empty_eval,
      0L, integer(), 0L, 0.2, 2L, list(NULL), ...
    )
  }

  # Legal output depends on dimensions, not a private cache size.
  expect_identical(dim(call(eval_count = 2L)), c(nrow(train), 2L))
  expect_error(call(eval_start = 0L, eval_count = 1L), "start must be positive")
  expect_error(call(eval_start = 1001L, eval_count = 1L), "range is invalid")
  expect_error(
    profile_tile_call(
      train, empty_train, eval, empty_eval,
      NA_integer_, integer(), 0L, 0.2, 2L, list(NULL),
      eval_count = 1L
    ),
    "unsupported categorical-profile kernel code"
  )
  expect_error(
    profile_tile_call(
      train, empty_train, eval, empty_eval,
      0L, integer(), 0L, NA_real_, 2L, list(NULL),
      eval_count = 1L
    ),
    "must be finite"
  )
  train[1L, 1L] <- NA_real_
  expect_error(call(eval_count = 1L), "must be finite")
})

test_that("categorical profile implementation and native sink are bounded", {
  candidates <- c(
    test_path("..", ".."),
    test_path("..", "..", ".."),
    Sys.getenv("R_PACKAGE_SOURCE", unset = "")
  )
  source_root <- candidates[
    file.exists(file.path(candidates, "src", "categorical_profile_tile.c"))
  ][1L]
  skip_if(is.na(source_root), "package source unavailable")

  native <- paste(
    readLines(
      file.path(source_root, "src", "categorical_profile_tile.c"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  header <- paste(
    readLines(
      file.path(source_root, "src", "categorical_profile_tile.h"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  production_r <- list.files(
    file.path(source_root, "R"),
    pattern = "\\.[Rr]$",
    full.names = TRUE
  )
  production_r <- production_r[
    basename(production_r) != "np.categorical.profile.tile.R"
  ]
  # Plot factor corrections reuse the native kernel owner. Keep that exception
  # confined to its approved function, not to the whole plot source file.
  plot_file <- file.path(source_root, "R", "np.plot.density.asymptotic.R")
  plot_code <- parse(plot_file, keep.source = FALSE)
  plot_owner <- vapply(plot_code, function(expr) {
    is.call(expr) && length(expr) == 3L && identical(expr[[1L]], as.name("<-")) &&
      identical(expr[[2L]], as.name(".np_plot_density_factor_weights")) &&
      is.call(expr[[3L]]) && identical(expr[[3L]][[1L]], as.name("function"))
  }, logical(1))
  expect_identical(sum(plot_owner), 1L)
  owner_text <- paste(deparse(plot_code[plot_owner]), collapse = "\n")
  owner_uses <- gregexpr(".np_categorical_profile_kernel_tile", owner_text,
                        fixed = TRUE)[[1L]]
  expect_identical(sum(owner_uses > 0L), 2L)
  # Promoted mixed-density certificates also query this same native owner.
  # Admit only those two function bodies; retain the ban everywhere else.
  categorical_file <- file.path(source_root, "R", "np.udens.bias.categorical.R")
  categorical_code <- parse(categorical_file, keep.source = FALSE)
  certificate_names <- c(".np_udens_bc_effective_aa_constant",
                         ".np_udens_bc_literal_lr_certificate")
  categorical_owner <- rep(FALSE, length(categorical_code))
  for (name in certificate_names) {
    owner <- vapply(categorical_code, function(expr) {
      is.call(expr) && length(expr) == 3L && identical(expr[[1L]], as.name("<-")) &&
        identical(expr[[2L]], as.name(name)) && is.call(expr[[3L]]) &&
        identical(expr[[3L]][[1L]], as.name("function"))
    }, logical(1))
    expect_identical(sum(owner), 1L)
    uses <- gregexpr(".np_categorical_profile_kernel_tile",
                    paste(deparse(categorical_code[owner]), collapse = "\n"),
                    fixed = TRUE)[[1L]]
    expect_identical(sum(uses > 0L), 1L)
    categorical_owner <- categorical_owner | owner
  }
  production_text <- paste(
    c(unlist(lapply(production_r[!production_r %in% c(plot_file, categorical_file)],
                    readLines, warn = FALSE)), deparse(plot_code[!plot_owner]),
      deparse(categorical_code[!categorical_owner])),
    collapse = "\n"
  )

  expect_false(grepl("NP_CATEGORICAL_PROFILE_TILE_MAX_BYTES", header, fixed = TRUE))
  expect_match(header, "np_categorical_profile_spec_validate", fixed = TRUE)
  expect_match(
    header,
    "np_categorical_profile_tile_fill_prevalidated",
    fixed = TRUE
  )
  expect_match(native, "np_size_mul_checked", fixed = TRUE)
  expect_match(native, "np_size_array_bytes_checked", fixed = TRUE)
  expect_match(native, "double *output", fixed = TRUE)
  expect_false(grepl("malloc(", native, fixed = TRUE))
  expect_false(grepl(".np_categorical_profile_kernel_tile", production_text,
                     fixed = TRUE))

  jksum <- paste(
    readLines(file.path(source_root, "src", "jksum.c"), warn = FALSE),
    collapse = "\n"
  )
  # The incumbent and literal owners expand the same explicit fragment.
  # Inspect that definition rather than searching unrelated translation units.
  fragment <- "conditional_literal/jksum_kernel_weighted_sum_np_ctx_ex.inc"
  include <- paste0('#include "', fragment, '"')
  jksum_lines <- readLines(file.path(source_root, "src", "jksum.c"),
                          warn = FALSE)
  expect_identical(sum(trimws(jksum_lines) == include), 2L)
  weighted_sum <- paste(readLines(file.path(source_root, "src", fragment),
                                  warn = FALSE), collapse = "\n")
  expect_match(
    jksum,
    "kn_same = np_score_uaa(1, lambda, ncat);",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "kn_same = np_score_unli_racine(1, lambda, ncat);",
    fixed = TRUE
  )
  expect_false(grepl(
    "const int kernel = (KERNEL >= 0 && KERNEL < nk) ? KERNEL : 0",
    jksum,
    fixed = TRUE
  ))
  expect_match(
    weighted_sum,
    "Validate categorical operator dispatch once at the map-construction",
    fixed = TRUE
  )
  expect_match(
    weighted_sum,
    "unsupported unordered kernel/operator combination",
    fixed = TRUE
  )
  expect_match(
    weighted_sum,
    "unsupported ordered kernel/operator combination",
    fixed = TRUE
  )
  expect_match(jksum, "NP_KernelRowTileSink", fixed = TRUE)
  expect_match(
    jksum,
    "np_distribution_profile_cv_consume_tile",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "np_categorical_profile_tile_bytes((size_t)nprof_train",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "np_distribution_profile_cv_serial_tile_max_bytes",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "tile_capacity_rows = tile_max_bytes/row_bytes;",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "np_distribution_profile_cv_mpi_tile_max_bytes",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "(iNum_Processors > 1) && !np_mpi_local_regression_active()",
    fixed = TRUE
  )
  expect_match(weighted_sum, "kw_work != row_tile_sink->weights", fixed = TRUE)
  expect_match(weighted_sum, "np_ks_tree_use ||", fixed = TRUE)
  expect_match(
    jksum,
    "np_distribution_profile_cv_update",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "NP_DISTRIBUTION_PROFILE_CV_NOT_APPLICABLE",
    fixed = TRUE
  )
  expect_match(
    jksum,
    "if(profile_status == NP_DISTRIBUTION_PROFILE_CV_FAILURE)",
    fixed = TRUE
  )
  ordered_profile_start <- regexpr(
    paste0(
      "static NPDistributionProfileCvStatus\n",
      "np_distribution_cvls_ordered_profile_stream("
    ),
    jksum,
    fixed = TRUE
  )[[1L]]
  expect_gt(ordered_profile_start, 0L)
  ordered_profile_tail <- substring(jksum, ordered_profile_start, nchar(jksum))
  ordered_profile_end <- regexpr(
    "\n#ifdef MPI2\n#if NP_ACCEL_GAUSS_COMPILED",
    ordered_profile_tail,
    fixed = TRUE
  )[[1L]]
  expect_gt(ordered_profile_end, 0L)
  ordered_profile_impl <- substring(
    ordered_profile_tail,
    1L,
    ordered_profile_end - 1L
  )
  expect_match(
    ordered_profile_impl,
    "MPI_Allreduce(&local_preflight_status",
    fixed = TRUE
  )
  expect_length(
    gregexpr(
      "MPI_Allreduce(&local_preflight_status",
      ordered_profile_impl,
      fixed = TRUE
    )[[1L]],
    1L
  )
  expect_false(grepl(
    "alloc_vecd(nprof_eval*nprof_train)",
    jksum,
    fixed = TRUE
  ))
})
