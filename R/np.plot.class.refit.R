# Evaluate the corrected indicator on each case-frequency resample. The
# pilot has no ridge. Use weighted QR when the small moment system is delicate.
.np_class_refit_at <- function(X, y, g, h, main, rho, counts) {
  Z <- sweep(sweep(X, 2L, g), 2L, h, "/")
  log.weight <- -rowSums(Z^2) / 2
  L <- exp(log.weight - max(log.weight))
  design <- cbind(1, Z)
  p <- ncol(design)
  # Main-row means of the residual are linear in the fitted coefficients.
  main.moments <- crossprod(counts, main * cbind(design, y))
  mass <- main.moments[, 1L]
  if (any(!is.finite(mass) | mass <= 0))
    stop("Empty class-probability predictor neighborhood in a resample.", call. = FALSE)
  coeff <- matrix(NA_real_, ncol(counts), p)
  safe <- rep(FALSE, nrow(coeff))
  if (p == 2L || p == 3L) {
    # All products are around the evaluation coordinate, in pilot bandwidth units.
    x <- Z[, 1L]
    terms <- cbind(1, x, y, x*x, x*y)
    if (p == 3L) {
      z <- Z[, 2L]
      terms <- cbind(terms, z, z*z, x*z, z*y)
    }
    M <- crossprod(counts, L * terms)
    a <- M[, 1L]
    ex <- M[, 2L] / a
    ey <- M[, 3L] / a
    xx <- M[, 4L] / a - ex^2
    xy <- M[, 5L] / a - ex*ey
    tol <- 64 * sqrt(.Machine$double.eps)
    safe <- is.finite(xx) & xx > tol * (1 + M[, 4L] / a)
    if (p == 2L) {
      coeff[safe, 2L] <- xy[safe] / xx[safe]
      coeff[safe, 1L] <- ey[safe] - ex[safe] * coeff[safe, 2L]
    } else {
      ez <- M[, 6L] / a
      zz <- M[, 7L] / a - ez^2
      xz <- M[, 8L] / a - ex*ez
      zy <- M[, 9L] / a - ez*ey
      determinant <- xx * zz - xz^2
      bound <- 1 + (M[, 4L] + M[, 7L]) / a
      safe <- safe & is.finite(determinant) & determinant > tol * bound^2
      coeff[safe, 3L] <- (xx[safe]*zy[safe] - xz[safe]*xy[safe]) / determinant[safe]
      coeff[safe, 2L] <- (xy[safe] - xz[safe]*coeff[safe, 3L]) / xx[safe]
      coeff[safe, 1L] <- ey[safe] - ex[safe]*coeff[safe, 2L] - ez[safe]*coeff[safe, 3L]
    }
  }
  for (j in which(!safe)) {
    w <- sqrt(counts[, j] * L)
    q <- qr(w * design)
    if (q$rank < p)
      stop("Unidentified affine class pilot in a resample.", call. = FALSE)
    coeff[j, ] <- qr.coef(q, w * y)
  }
  result <- coeff[, 1L] + rho * (main.moments[, p + 1L] -
    rowSums(main.moments[, seq_len(p), drop = FALSE] * coeff)) / mass
  if (any(!is.finite(result)))
    stop("Nonfinite corrected class probability in a resample.", call. = FALSE)
  result
}

.np_class_refit_block <- function(task, plan) {
  matrix(vapply(seq_len(nrow(plan$main)), function(i)
    .np_class_refit_at(plan$X, plan$y, plan$grid[i, ], plan$h,
                      plan$main[i, ], plan$rho, task$value),
    numeric(ncol(task$value))), nrow = ncol(task$value), ncol = nrow(plan$main))
}

.np_class_refit_percentile <- function(grid, probability, X, y, h, kbw, lambda, K, rho,
                                      law, blocklen, B, alpha, band) {
  n <- nrow(X)
  m <- nrow(grid)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  joint <- "simultaneous" %in% scopes
  map <- data.frame(row = seq_len(m), target = "probability")
  state <- .np_band_rank_prepare(B, map, alpha)
  size <- max(1L, min(64L, floor(2^20 / max(n, B))))
  tiles <- split(seq_len(m), ceiling(seq_len(m) / size))
  budget <- max(1L, min(B, floor(2^21 / n)))
  parts <- split(seq_len(B), ceiling(seq_len(B) / budget))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check(law, blocklen, length(tiles) > 1L, seed = seed)
  se <- center <- numeric(m)
  end <- NULL
  replay <- joint && length(tiles) > 1L
  for (pass in seq_len(if (replay) 2L else 1L)) {
    for (rows in tiles) {
      g <- grid[rows, , drop = FALSE]
      A <- .np_conditional_literal_kernel_matrix(kbw = kbw, txdat = as.data.frame(X), exdat = g,
        operator = rep.int("normal", ncol(X)), train.is.eval = FALSE)
      mass <- rowSums(A)
      if (any(!is.finite(mass) | mass <= 0))
        stop("Undefined fitted class probability at a displayed coordinate.", call. = FALSE)
      A <- A / mass
      if (!isTRUE(all.equal(lambda/(K-1L) + rho * drop(A %*% y),
                            as.numeric(probability[rows]), tolerance=1e-8, check.attributes=FALSE)))
        stop("The fitted predictor row disagrees with the displayed class probability.", call. = FALSE)
      plan <- list(X = X, y = y, h = h, rho = rho, grid = as.matrix(g), main = A)
      if (pass == 1L)
        center[rows] <- as.numeric(.np_class_refit_block(list(value = matrix(1, n, 1L)), plan))
      # Reset at each target tile so every coordinate uses the same samples.
      assign(".Random.seed", seed, .GlobalEnv)
      curves <- matrix(NA_real_, length(rows), B)
      for (ii in parts) {
        subtasks <- split(ii, ceiling(seq_along(ii) / 64L))
        tasks <- lapply(subtasks, function(ids)
          list(start = ids[1L] - ii[1L] + 1L, bsz = length(ids),
               value = .np_plot_conmode_boot_counts(n, length(ids), law, blocklen)))
        attr(tasks, "rng_final_state") <- get(".Random.seed", .GlobalEnv, inherits=FALSE)
        curves[, ii] <- t(.np_class_refit_dispatch(tasks, plan))
      }
      after <- get(".Random.seed", .GlobalEnv, inherits=FALSE)
      if (!is.null(end) && !identical(after,end))
        stop("Class resampling streams disagree across target tiles.", call. = FALSE)
      end <- after
      if (pass == 1L) se[rows] <- apply(curves, 1L, stats::sd)
      state <- .np_band_rank_update(state, curves, map[rows,,drop=FALSE], seq_len(B), pass == 2L)
      .np_plot_progress_notify(stage="Refitting corrected class probabilities",
        done=(pass-1L)*m + max(rows), total=if(replay) 2L*m else m, unit="grid")
    }
    if (pass == 1L && joint) {
      state <- .np_band_rank_cutoff(state)
      if (!replay) state <- .np_band_rank_update(state, curves, map, seq_len(B), replay=TRUE)
    }
  }
  limits <- list(pointwise=state$point, simultaneous=state$sim, bonferroni=state$bonf)
  widths <- lapply(limits[scopes], function(v) cbind(lower=center-v[,1L,1L],upper=v[,2L,1L]-center))
  resolution <- .np_band_resolution(B, map$target, alpha, se > 0, scopes, signed=TRUE,
                                    simultaneous.index=if (joint) matrix(state$kS,1L))
  .np_band_resolution_warn(resolution)
  key <- if (band == "all") "simultaneous" else band
  list(err=cbind(widths[[key]],center=center), all.err=widths, se=se, draws=B, resolution=resolution)
}

.np_class_refit_dispatch <- function(tasks, plan) {
  .npRmpi_bootstrap_run_fanout(tasks, .np_class_refit_block, ncol.out=nrow(plan$main),
    what="corrected class probability", progress.label="Refitting corrected class probabilities",
    profile.where="mpi.applyLB:class-refits", required.bindings=list(.np_class_refit_at=.np_class_refit_at),
    plan=plan)
}
