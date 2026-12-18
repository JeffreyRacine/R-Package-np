## Kernel copula estimation.  The worker preserves the historical data-frame
## return columns while the public wrapper adds formula routing and S3 metadata.

npcopula <- function(bws, ...) {
  mc <- match.call(expand.dots = FALSE)
  .np_validate_public_dots(mc[["..."]], "npcopula")
  if (!missing(bws)) {
    UseMethod("npcopula", bws)
  } else {
    UseMethod("npcopula", NULL)
  }
}

.npcopula_validate_target <- function(target) {
  match.arg(target[1L], c("distribution", "density"))
}

.npcopula_validate_evaluation <- function(evaluation) {
  match.arg(evaluation[1L], c("grid", "sample"))
}

.npcopula_validate_neval <- function(neval) {
  if (!is.numeric(neval) || length(neval) != 1L || is.na(neval) ||
      !is.finite(neval) || neval != floor(neval) || neval < 2L)
    stop("'neval' must be a positive integer greater than one")
  as.integer(neval)
}

.npcopula_validate_n_quasi_inv <- function(n.quasi.inv) {
  if (!is.numeric(n.quasi.inv) || length(n.quasi.inv) != 1L ||
      is.na(n.quasi.inv) || !is.finite(n.quasi.inv) ||
      n.quasi.inv != floor(n.quasi.inv) || n.quasi.inv < 2L)
    stop("'n.quasi.inv' must be an integer greater than one")
  as.integer(n.quasi.inv)
}

.npcopula_validate_er_quasi_inv <- function(er.quasi.inv) {
  if (!is.numeric(er.quasi.inv) || length(er.quasi.inv) != 1L ||
      is.na(er.quasi.inv) || !is.finite(er.quasi.inv) ||
      er.quasi.inv < 0)
    stop("'er.quasi.inv' must be a non-negative finite numeric scalar")
  er.quasi.inv
}

.npcopula_validate_u <- function(u, num.var) {
  if (is.null(u))
    return(NULL)
  if (is.vector(u) && !is.list(u))
    u <- matrix(u, 1L, length(u))
  if (is.data.frame(u)) {
    if (!all(vapply(u, is.numeric, logical(1L))))
      stop("'u' must contain numeric probability values")
  } else if (!is.matrix(u)) {
    stop("'u' must be a numeric vector, matrix, or data frame")
  } else if (!is.numeric(u)) {
    stop("'u' must contain numeric probability values")
  }
  if (ncol(u) != num.var)
    stop("u and bws are incompatible")
  u.check <- as.matrix(u)
  if (anyNA(u.check))
    stop("u must not contain missing values")
  if (any(!is.finite(u.check)))
    stop("u must contain finite probability values")
  if (any(u.check > 1 | u.check < 0))
    stop("u must lie in [0,1]")
  u
}

.npcopula_make_auto_u <- function(xnames, neval) {
  out <- as.data.frame(
    replicate(length(xnames), seq(0, 1, length.out = neval), simplify = FALSE)
  )
  names(out) <- xnames
  out
}

.npcopula_grid_dim <- function(u, num.var) {
  if (is.null(u))
    return(NULL)
  rep.int(nrow(as.data.frame(u)), num.var)
}

.npcopula_progress_begin <- function(target, evaluation, total) {
  state <- .np_progress_begin(
    label = sprintf("Copula %s %s", target, evaluation),
    total = total,
    domain = "general",
    surface = "copula"
  )
  state$start_note_grace_sec <- 0
  .np_progress_show_now(state, done = if (!is.null(total)) 0L else NULL)
}

.npcopula_progress_step <- function(state, done, detail) {
  if (is.null(state))
    return(state)
  .np_progress_step_at(
    state = state,
    now = .np_progress_now(),
    done = done,
    detail = detail,
    force = TRUE
  )
}

.npcopula_progress_total <- function(density, u.provided, num.var) {
  if (!u.provided)
    return(1L + num.var)
  num.var + 2L
}

.npcopula_warn_zero_marginal_rows <- function(zero.marginal.rows) {
  rows <- which(zero.marginal.rows)
  if (!length(rows))
    return(invisible(NULL))

  shown <- utils::head(rows, 8L)
  omitted <- length(rows) - length(shown)
  row.text <- paste(shown, collapse = ", ")
  if (omitted > 0L)
    row.text <- sprintf("%s, and %d others", row.text, omitted)

  .np_warning(sprintf(
    paste0(
      "%d of %d external evaluation rows are undefined under the supplied ",
      "sample, kernel, and bandwidth. At least one estimated marginal ",
      "density is zero for rows %s, so the copula density ratio is ",
      "undefined. The corresponding copula density estimates were returned ",
      "as NA. This finite-sample result does not by itself imply that the ",
      "points lie outside the population support."
    ),
    length(rows), length(zero.marginal.rows), row.text
  ), call. = FALSE)
  invisible(NULL)
}

.npcopula_eval_expanded_grid <- function(bws, data, x.u, density) {
  if (!isTRUE(density))
    return(fitted(npudist(bws = bws, tdat = data, edat = x.u)))

  copula <- fitted(npudens(bws = bws, tdat = data, edat = x.u))
  zero.marginal.rows <- NULL
  for (j in seq_len(length(bws$xnames))) {
    bws.f.marginal <- .npcopula_marginal_bw(bws, data, j, target = "density")
    tdat <- .npcopula_marginal_data(bws, data, j)
    xeval <- .npcopula_marginal_eval_data(bws, x.u, j)
    marginal <- fitted(npudens(
      bws = bws.f.marginal,
      tdat = tdat,
      edat = xeval
    ))
    copula <- copula / NZD(marginal)
    zero.now <- !is.na(marginal) & marginal == 0
    if (any(zero.now)) {
      copula[zero.now] <- NA_real_
      zero.marginal.rows <- if (is.null(zero.marginal.rows))
        zero.now else zero.marginal.rows | zero.now
    }
  }
  if (!is.null(zero.marginal.rows))
    .npcopula_warn_zero_marginal_rows(zero.marginal.rows)
  copula
}

.npcopula_object <- function(result,
                             bws,
                             data,
                             target,
                             evaluation,
                             u.provided,
                             u.auto,
                             grid.dim,
                             u.input = NULL,
                             u.grid = NULL,
                             neval,
                             n.quasi.inv,
                             er.quasi.inv,
                             timing = NULL) {
  d <- as.list(result)
  d$bw <- bws$bw
  d$bws <- bws
  d$xnames <- bws$xnames
  d$nobs <- nrow(result)
  d$ndim <- bws$ndim
  d$nord <- bws$nord
  d$nuno <- bws$nuno
  d$ncon <- bws$ncon
  d$pscaling <- bws$pscaling
  d$ptype <- bws$ptype
  d$pckertype <- bws$pckertype
  d$pukertype <- bws$pukertype
  d$pokertype <- bws$pokertype
  d$eval <- result
  d$copulaerr <- NULL
  d$data <- data
  d$target <- target
  d$density <- identical(target, "density")
  d$ntrain <- nrow(data)
  d$trainiseval <- identical(evaluation, "sample")
  d$u.provided <- isTRUE(u.provided)
  d$u.auto <- isTRUE(u.auto)
  d$evaluation <- evaluation
  d$grid.dim <- grid.dim
  d$u.input <- u.input
  d$u.grid <- u.grid
  d$neval <- neval
  d$n.quasi.inv <- n.quasi.inv
  d$er.quasi.inv <- er.quasi.inv
  d$timing <- timing
  class(d) <- "npcopula"
  d
}

.npcopula_marginal_data <- function(bws, data, j) {
  data[, bws$xnames[j], drop = FALSE]
}

.npcopula_marginal_eval_data <- function(bws, data, j) {
  out <- data.frame(data[, j])
  names(out) <- bws$xnames[j]
  out
}

.npcopula_marginal_bw_args <- function(bws, data, j, target = c("distribution", "density")) {
  target <- match.arg(target)
  dat <- .npcopula_marginal_data(bws, data, j)
  continuous <- isTRUE(bws$icon[j])
  out <- list(
    dat = dat,
    bws = .np_physical_bandwidth(bws)[j],
    bandwidth.compute = FALSE,
    bwtype = bws$type,
    okertype = bws$okertype
  )
  # A categorical-only child has no continuous kernel to inherit. In
  # particular, a joint beta kernel must not impose bounds on that child.
  if (continuous) {
    out$ckerorder <- bws$ckerorder
    out$ckertype <- bws$ckertype
  }
  if (identical(target, "density"))
    out$ukertype <- bws$ukertype
  if (continuous && !is.null(bws$ckerbound))
    out$ckerbound <- bws$ckerbound
  # Bounds, like bandwidths, retain original-column indexing.
  if (continuous && !is.null(bws$ckerlb))
    out$ckerlb <- bws$ckerlb[j]
  if (continuous && !is.null(bws$ckerub))
    out$ckerub <- bws$ckerub[j]
  out
}

.npcopula_marginal_kbandwidth <- function(args) {
  marginal <- list(
    bw = args$bws,
    type = args$bwtype,
    # The kbandwidth adapter supplies these slots explicitly; use the
    # constructor defaults only for inactive (categorical-only) slots.
    ckerorder = if (is.null(args$ckerorder)) 2L else args$ckerorder,
    ckertype = if (is.null(args$ckertype)) "gaussian" else args$ckertype,
    ckerbound = args$ckerbound,
    ckerlb = args$ckerlb,
    ckerub = args$ckerub,
    ukertype = args$ukertype,
    okertype = args$okertype
  )
  .np_make_kbandwidth_unconditional(marginal, args$dat)
}

.npcopula_marginal_bw <- function(bws,
                                  data,
                                  j,
                                  target = c("distribution", "density"),
                                  kbandwidth = FALSE) {
  target <- match.arg(target)
  args <- .npcopula_marginal_bw_args(bws, data, j, target = target)
  if (isTRUE(kbandwidth))
    return(.npcopula_marginal_kbandwidth(args))
  .npRmpi_with_local_regression(
    do.call(if (identical(target, "density")) npudensbw else npudistbw, args)
  )
}

.npcopula_display_values <- function(values, grid, exact = FALSE, roundoff.scale = NULL) {
  if (!is.null(roundoff.scale)) {
    if (!is.numeric(roundoff.scale) || length(roundoff.scale) != length(values))
      stop("npcopula endpoint operand scale is invalid")
    nonfinite.scale <- !is.finite(roundoff.scale)
    # Missing/nonfinite endpoints need exact pattern agreement, not a rounding
    # certificate. Finite endpoints still require finite nonnegative operands.
    if (any(roundoff.scale < 0, na.rm = TRUE) ||
        (any(nonfinite.scale) && (!is.numeric(values) ||
          any(is.finite(values[nonfinite.scale])))))
      stop("npcopula endpoint operand scale is invalid")
  }
  if (length(values) != length(grid$row.order))
    stop("npcopula surface values are incompatible with the rendering grid")
  selected <- values[grid$display.rows]
  expanded <- selected[grid$display.cell]
  same <- identical(unname(values), unname(expanded))
  if (!same && !isTRUE(exact) && is.numeric(values)) {
    # Computed values at exactly identical coordinates may differ by rounding.
    # Bound the entire group's range (not adjacent pairs), with no absolute
    # floor and no scale borrowed from another cell. Keep the original owner.
    groups <- split(seq_along(values), grid$display.cell)
    same <- all(vapply(groups, function(ii) {
      v <- unname(values[ii])
      reference <- unname(expanded[ii])
      if (identical(v, reference)) return(TRUE)
      if (any(!is.finite(v)) || any(!is.finite(reference))) return(FALSE)
      limits <- range(v)
      # Subtracted endpoints can cancel: use their own operand magnitude,
      # while retaining the original budget and the same-cell comparison.
      scale <- max(abs(limits), roundoff.scale[ii])
      diff(limits) <= (32 * .Machine$double.eps) * scale
    }, logical(1L)))
  }
  if (!same)
    stop("npcopula duplicate grid coordinates have conflicting surface values or interval endpoints",
         call. = FALSE)
  selected
}

.npcopula_grid_matrix <- function(values, grid, roundoff.scale = NULL) {
  if (is.null(grid$display.rows)) {
    if (length(values) != length(grid$row.order))
      stop("npcopula surface values are incompatible with the rendering grid")
    values <- values[grid$row.order]
  } else {
    values <- .npcopula_display_values(values, grid, roundoff.scale = roundoff.scale)
  }
  matrix(values, nrow = length(grid$u1), ncol = length(grid$u2))
}

.npcopula_grid_eval <- function(x) {
  dat <- as.data.frame(x)
  xnames <- x$xnames
  if (length(xnames) != 2L)
    stop("plot.npcopula currently supports two-dimensional copula displays")
  grid.dim <- x$grid.dim
  if (is.null(grid.dim) || length(grid.dim) != 2L ||
      prod(grid.dim) != nrow(dat))
    stop("npcopula grid output cannot be reshaped into a two-dimensional surface")
  if (!is.null(x$u.grid)) {
    ugrid <- as.data.frame(x$u.grid)
    if (ncol(ugrid) != 2L || nrow(ugrid) != nrow(dat))
      stop("npcopula requested grid metadata is incompatible with the fitted surface")
  } else {
    ugrid <- dat[, c("u1", "u2"), drop = FALSE]
  }
  u1 <- sort(unique(ugrid[[1L]]))
  u2 <- sort(unique(ugrid[[2L]]))
  if (length(u1) > grid.dim[1L] || length(u2) > grid.dim[2L])
    stop("npcopula grid output is not rectangular")
  cell <- match(ugrid[[1L]], u1) + length(u1) * (match(ugrid[[2L]], u2) - 1L)
  duplicated.cells <- anyDuplicated(cell) > 0L
  if (length(unique(cell)) != length(u1) * length(u2))
    stop("npcopula grid output is not rectangular")
  xgrid <- .npcopula_eval_xgrid(x)
  grid <- list(
    u1 = u1,
    u2 = u2,
    xgrid = xgrid,
    # Only display matrices change order; estimation and returned rows do not.
    row.order = order(cell)
  )
  if (duplicated.cells) {
    # The statistical grid above retains every original row. Only the display
    # selects representatives, after exact within-cell payload agreement.
    grid$display.rows <- match(seq_len(length(u1) * length(u2)), cell)
    grid$display.cell <- cell
  }
  grid$z <- .npcopula_grid_matrix(dat$copula, grid)
  grid
}

.npcopula_empirical_eval <- function(x) {
  dat <- as.data.frame(x)
  if (identical(x$evaluation, "sample") &&
      all(c("u1", "u2") %in% names(dat))) {
    return(dat[, c("u1", "u2"), drop = FALSE])
  }
  data <- .npcopula_training_data(x)
  bws <- x$bws
  out <- vector("list", length(bws$xnames))
  for (j in seq_along(bws$xnames)) {
    mbw <- .npcopula_marginal_bw(bws, data, j, target = "distribution", kbandwidth = TRUE)
    xdat <- .npcopula_marginal_data(bws, data, j)
    out[[j]] <- .np_ksum_unconditional_eval_exact(
      xdat = xdat,
      exdat = xdat,
      bws = mbw,
      operator = "integral"
    )
  }
  out <- as.data.frame(out)
  names(out) <- paste0("u", seq_along(out))
  out
}

.npcopula_default_plot_main <- function(target.label, view) {
  switch(view,
         contour = paste(target.label, "Contour"),
         image = if (identical(target.label, "Copula")) {
           "Contour Heatmap"
         } else {
           paste(target.label, "Heatmap")
         },
         empirical = "Empirical Copula",
         target.label)
}

.npcopula_validate_zlim <- function(zlim) {
  if (is.null(zlim))
    return(NULL)
  if (!is.numeric(zlim) || length(zlim) != 2L ||
      anyNA(zlim) || any(!is.finite(zlim)) || zlim[1L] >= zlim[2L])
    stop("zlim must be a finite numeric vector of length two with zlim[1] < zlim[2]",
         call. = FALSE)
  zlim
}

.npcopula_clip_z_for_display <- function(z, zlim) {
  if (is.null(z))
    return(NULL)
  if (is.null(zlim))
    return(z)
  pmin(pmax(z, zlim[1L]), zlim[2L])
}

.npcopula_clip_z_list_for_display <- function(zlist, zlim) {
  if (is.null(zlist))
    return(NULL)
  lapply(zlist, .npcopula_clip_z_for_display, zlim = zlim)
}

.npcopula_density_companion <- function(x) {
  if (isTRUE(x$density))
    return(x)
  data <- .npcopula_training_data(x)
  bws <- x$bws
  bw.args <- list(
    dat = data,
    bws = .np_physical_bandwidth(bws),
    bandwidth.compute = FALSE,
    bwtype = bws$type,
    ckerorder = bws$ckerorder,
    ckertype = bws$ckertype,
    okertype = bws$okertype,
    ukertype = bws$ukertype
  )
  if (!is.null(bws$ckerbound))
    bw.args$ckerbound <- bws$ckerbound
  if (!is.null(bws$ckerlb))
    bw.args$ckerlb <- bws$ckerlb
  if (!is.null(bws$ckerub))
    bw.args$ckerub <- bws$ckerub
  dbw <- .npRmpi_with_local_regression(do.call(npudensbw, bw.args))
  .npRmpi_with_local_regression(.npcopula_eval(
    bws = dbw,
    data = data,
    u = x$u.input,
    target = "density",
    evaluation = x$evaluation,
    neval = x$neval,
    n.quasi.inv = x$n.quasi.inv,
    er.quasi.inv = x$er.quasi.inv,
    u.auto = isTRUE(x$u.auto)
  ))
}

.npcopula_draw_surface_base <- function(grid,
                                        zlab,
                                        main,
                                        theta,
                                        phi,
                                        col,
                                        border,
                                        zlim,
                                        xlab,
                                        ylab,
                                        dots) {
  persp.args <- .np_plot_apply_limits(
      .np_plot_user_args(dots, "persp"), dots$xlim, dots$ylim)
  z <- .npcopula_clip_z_for_display(grid$z, zlim)
  persp.col <- grDevices::adjustcolor(
    .np_plot_persp_surface_colors(z = z, col = col),
    alpha.f = .np_plot_surface_alpha("base")
  )
  persp.call <- list(x = grid$u1, y = grid$u2, z = z,
                     theta = theta, phi = phi,
                     ticktype = "detailed",
                     xlab = xlab, ylab = ylab, zlab = zlab,
                     main = main, col = persp.col, border = border)
  if (!is.null(zlim))
    persp.call$zlim <- zlim
  persp.call <- .np_plot_merge_user_args(persp.call, persp.args)
  .np_plot_render_surface_base_frame(
    persp.args = persp.call,
    xlim = range(grid$u1, finite = TRUE),
    ylim = range(grid$u2, finite = TRUE),
    zlim = if (is.null(zlim)) range(z, finite = TRUE) else zlim
  )
}

.npcopula_plot_all <- function(x,
                               xlab,
                               ylab,
                               theta,
                               phi,
                               col,
                               border,
                               zlim,
                               dots,
                               draw = TRUE) {
  if (!identical(x$evaluation, "grid"))
    stop("view='all' requires grid evaluation output", call. = FALSE)
  grid <- .npcopula_grid_eval(x)
  empirical <- .npcopula_empirical_eval(x)
  density.obj <- .npcopula_density_companion(x)
  density.grid <- .npcopula_grid_eval(density.obj)
  out <- list(
    copula = as.data.frame(x),
    empirical = empirical,
    density = as.data.frame(density.obj)
  )
  if (!isTRUE(draw))
    return(out)
  old.par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old.par), add = TRUE)
  graphics::par(mfrow = c(2L, 2L))
  do.call(graphics::contour, .np_plot_literal_labels(c(list(x = grid$u1, y = grid$u2, z = grid$z,
                                    xlab = xlab, ylab = ylab,
                                    main = "Copula Contour"),
                               dots)))
  .npcopula_draw_surface_base(
    grid = grid,
    zlab = "Copula",
    main = "Copula",
    theta = theta,
    phi = phi,
    col = col,
    border = border,
    zlim = if (is.null(zlim)) c(0, 1) else zlim,
    xlab = xlab,
    ylab = ylab,
    dots = dots
  )
  do.call(graphics::plot, .np_plot_literal_labels(c(list(x = empirical$u1, y = empirical$u2,
                                 xlab = xlab, ylab = ylab, cex = .np_plot_cex("copula_pair"),
                                 main = "Empirical Copula"),
                            dots)))
  .npcopula_draw_surface_base(
    grid = density.grid,
    zlab = "Copula Density",
    main = "Copula Density",
    theta = theta,
    phi = phi,
    col = col,
    border = border,
    zlim = NULL,
    xlab = xlab,
    ylab = ylab,
    dots = dots
  )
  invisible(out)
}

.npcopula_training_data <- function(x) {
  data <- x$data
  if (is.null(data))
    stop("npcopula object does not retain the training data needed for intervals; refit with npcopula()")
  as.data.frame(data)
}

.npcopula_marginal_density_product <- function(bws, data, xgrid) {
  out <- rep.int(1.0, nrow(xgrid))
  for (j in seq_along(bws$xnames)) {
    mbw <- .npcopula_marginal_bw(bws, data, j, target = "density", kbandwidth = TRUE)
    xdat <- .npcopula_marginal_data(bws, data, j)
    xeval <- .npcopula_marginal_eval_data(bws, xgrid, j)
    out <- out * .np_ksum_unconditional_eval_exact(
      xdat = xdat,
      exdat = xeval,
      bws = mbw,
      operator = "normal"
    )
  }
  NZD(out)
}

.npcopula_asymptotic_se <- function(x, data, xgrid, progress.context = NULL) {
  bws <- x$bws
  target <- x$target
  density <- identical(target, "density")
  if (density) {
    if (identical(bws[["type", exact = TRUE]], "fixed"))
      return(.npcopula_density_se_fixed(bws, data, xgrid, progress.context))
    return(.npcopula_density_se_nn(bws, data, xgrid, progress.context))
  }
  joint <- npudist(tdat = data, edat = xgrid, bws = bws, se = TRUE)
  se(joint)
}

.npcopula_eval_xgrid <- function(x) {
  dat <- as.data.frame(x)
  xnames <- x[["xnames", exact = TRUE]]
  p <- length(xnames)
  invalid <- function() stop(
    "npcopula object does not retain valid evaluation coordinates; refit with npcopula()",
    call. = FALSE)
  if (!p || !is.character(xnames) || anyNA(xnames) ||
      nrow(dat) != length(x[["copula", exact = TRUE]]))
    invalid()
  evaluation <- x[["evaluation", exact = TRUE]]
  if (identical(evaluation, "sample")) {
    data <- .npcopula_training_data(x)
    if (nrow(data) != nrow(dat) || !all(xnames %in% names(data)))
      invalid()
    return(data[, xnames, drop = FALSE])
  }
  if (!identical(evaluation, "grid"))
    invalid()
  grid.dim <- x[["grid.dim", exact = TRUE]]
  prefix <- c("copula", paste0("u", seq_len(p)))
  if (!is.numeric(grid.dim) || length(grid.dim) != p ||
      anyNA(grid.dim) || any(!is.finite(grid.dim)) ||
      any(grid.dim < 1 | grid.dim != floor(grid.dim)) ||
      prod(grid.dim) != nrow(dat) || ncol(dat) != 1L + 2L * p ||
      !identical(names(dat)[seq_along(prefix)], prefix))
    invalid()
  # .npcopula_eval publishes (copula, probability coordinates, physical
  # coordinates). Public names may be sanitized or collide with the prefix;
  # recover the physical block without confusing it with training geometry.
  out <- dat[, 1L + p + seq_len(p), drop = FALSE]
  names(out) <- xnames
  out
}

.npcopula_boot_counts <- function(n, B, method, blocklen) {
  if (identical(method, "inid"))
    return(.np_inid_counts_matrix(n = n, B = B))
  drawer <- .np_block_counts_drawer(
    n = n,
    B = B,
    blocklen = blocklen,
    sim = method
  )
  .np_inid_counts_matrix(n = n, B = B, counts = drawer(1L, B))
}

.npcopula_boot_eval_weighted <- function(xdat, exdat, bws, operator, counts.col) {
  active <- .np_active_boot_sample(xdat = xdat, counts.col = counts.col)
  .np_ksum_unconditional_eval_exact(
    xdat = active$xdat,
    exdat = exdat,
    bws = bws,
    operator = operator,
    weights = active$weights,
    n.total = active$n.total
  )
}

.npcopula_bootstrap_chunk_values <- function(task,
                                             data,
                                             xgrid,
                                             bws,
                                             density,
                                             method,
                                             blocklen,
                                             marginal.bws,
                                             nout) {
  bsz <- as.integer(task$bsz)
  counts <- if (!is.null(task$counts)) {
    .np_inid_counts_matrix(n = nrow(data), B = bsz, counts = task$counts)
  } else {
    set.seed(as.integer(task$seed))
    .npcopula_boot_counts(
      n = nrow(data),
      B = bsz,
      method = method,
      blocklen = blocklen
    )
  }
  out <- matrix(NA_real_, nrow = bsz, ncol = nout)
  operator <- if (isTRUE(density)) "normal" else "integral"

  for (bb in seq_len(bsz)) {
    joint <- .npcopula_boot_eval_weighted(
      xdat = data,
      exdat = xgrid,
      bws = bws,
      operator = operator,
      counts.col = counts[, bb]
    )
    if (isTRUE(density)) {
      denom <- rep.int(1.0, nrow(xgrid))
      for (j in seq_along(bws$xnames)) {
        xdat <- .npcopula_marginal_data(bws, data, j)
        xeval <- .npcopula_marginal_eval_data(bws, xgrid, j)
        denom <- denom * .npcopula_boot_eval_weighted(
          xdat = xdat,
          exdat = xeval,
          bws = marginal.bws[[j]],
          operator = "normal",
          counts.col = counts[, bb]
        )
      }
      joint <- joint / NZD(denom)
    }
    out[bb, ] <- joint
  }

  out
}

.npcopula_bootstrap_count_tasks <- function(counts, chunk.size) {
  B <- ncol(counts)
  starts <- seq.int(1L, B, by = as.integer(chunk.size))
  lapply(starts, function(start) {
    stopi <- min(B, start + as.integer(chunk.size) - 1L)
    list(
      start = as.integer(start),
      bsz = as.integer(stopi - start + 1L),
      counts = counts[, start:stopi, drop = FALSE]
    )
  })
}

.npcopula_bootstrap_values <- function(x,
                                       data,
                                       xgrid,
                                       B,
                                       method,
                                       blocklen) {
  bws <- x$bws
  target <- x$target
  density <- identical(target, "density")
  method <- match.arg(method, c("inid", "fixed", "geom"))
  B <- as.integer(B)
  if (B < 1L)
    stop("B must be a positive integer")
  if (!identical(method, "inid") &&
      (is.null(blocklen) || length(blocklen) != 1L || is.na(blocklen)))
    blocklen <- max(1L, floor(nrow(data)^(1/3)))
  marginal.bws <- if (density) {
    lapply(seq_along(bws$xnames), function(j) {
      .npcopula_marginal_bw(bws, data, j, target = "density", kbandwidth = TRUE)
    })
  } else {
    NULL
  }

  counts <- .npcopula_boot_counts(
    n = nrow(data),
    B = B,
    method = method,
    blocklen = blocklen
  )
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = nrow(data), B = B, progress_cap = TRUE),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = nrow(data),
    B = B,
    chunk.size = chunk.size,
    what = "npcopula-bootstrap"
  )
  tasks <- .npcopula_bootstrap_count_tasks(counts = counts,
                                           chunk.size = chunk.size)
  worker <- function(task,
                     data,
                     xgrid,
                     bws,
                     density,
                     method,
                     blocklen,
                     marginal.bws,
                     nout) {
    .npcopula_bootstrap_chunk_values(
      task = task,
      data = data,
      xgrid = xgrid,
      bws = bws,
      density = density,
      method = method,
      blocklen = blocklen,
      marginal.bws = marginal.bws,
      nout = nout
    )
  }
  progress.label <- if (identical(method, "inid")) {
    "Plot bootstrap inid"
  } else {
    "Plot bootstrap block"
  }
  tmat <- .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = nrow(xgrid),
    what = "npcopula-bootstrap",
    progress.label = progress.label,
    profile.where = "mpi.applyLB:npcopula-bootstrap",
    comm = 1L,
    master_local_chunk = TRUE,
    required.bindings = list(
      .npcopula_bootstrap_chunk_values = .npcopula_bootstrap_chunk_values,
      .npcopula_boot_counts = .npcopula_boot_counts,
      .npcopula_boot_eval_weighted = .npcopula_boot_eval_weighted,
      .np_active_boot_sample = .np_active_boot_sample,
      .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact,
      .np_inid_counts_matrix = .np_inid_counts_matrix,
      .np_block_counts_drawer = .np_block_counts_drawer
    ),
    data = data,
    xgrid = xgrid,
    bws = bws,
    density = density,
    method = method,
    blocklen = blocklen,
    marginal.bws = marginal.bws,
    nout = nrow(xgrid)
  )
  if (anyNA(tmat))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "fan-out returned incomplete results",
      what = "npcopula-bootstrap"
    )

  list(t = tmat, t0 = x$copula)
}

.npcopula_interval_payload <- function(x,
                                       plot.errors.method,
                                       plot.errors.alpha,
                                       plot.errors.type,
                                       plot.errors.center,
                                       plot.errors.boot.method,
                                       plot.errors.boot.num,
                                       plot.errors.boot.blocklen,
                                       gaussian.draws = 9999L) {
  .np_plot_progress_plan(1L)
  progress.target <- .np_plot_progress_target_begin()
  on.exit(.np_plot_progress_target_end(progress.target), add = TRUE)
  if (identical(plot.errors.method, "none"))
    return(NULL)
  if (!identical(x$evaluation, "grid"))
    stop("npcopula intervals are available only for grid evaluation output")
  if (identical(plot.errors.method, "bootstrap") &&
      .np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
    .np_plot_reject_oversmoothed_center(
      plot.errors.center,
      "copula plots",
      plot.errors.boot.method
    )
  }

  data <- .npcopula_training_data(x)
  grid <- .npcopula_grid_eval(x)
  se <- if (identical(plot.errors.method, "asymptotic")) {
    .npcopula_asymptotic_se(x, data = data, xgrid = grid$xgrid)
  } else {
    rep(NA_real_, nrow(grid$xgrid))
  }
  boot.raw <- if (identical(plot.errors.method, "bootstrap")) {
    boot.out <- .npcopula_bootstrap_values(
      x = x,
      data = data,
      xgrid = grid$xgrid,
      B = plot.errors.boot.num,
      method = plot.errors.boot.method,
      blocklen = plot.errors.boot.blocklen
    )
    if (identical(plot.errors.type, "pmzsd")) {
      boot.err <- matrix(NA_real_, nrow = nrow(grid$xgrid), ncol = 3L)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      boot.err[, 1:2] <- qnorm(plot.errors.alpha / 2, lower.tail = FALSE) * boot.sd
      boot.all.err <- NULL
    } else {
      interval.summary <- .np_plot_bootstrap_interval_summary(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type
      )
      boot.err <- matrix(NA_real_, nrow = nrow(grid$xgrid), ncol = 3L)
      boot.err[, 1:2] <- interval.summary$err
      boot.all.err <- interval.summary$all.err
    }
    if (identical(plot.errors.center, "bias-corrected"))
      boot.err[, 3L] <- 2 * boot.out$t0 - colMeans(boot.out$t)
    list(boot.err = boot.err, boot.all.err = boot.all.err, bxp = list())
  } else {
    NULL
  }
  interval <- .np_plot_interval_payload(
    estimate = x$copula,
    se = se,
    plot.errors.method = plot.errors.method,
    plot.errors.alpha = plot.errors.alpha,
    plot.errors.type = plot.errors.type,
    plot.errors.center = plot.errors.center,
    bootstrap_raw = boot.raw
  )
  if (identical(plot.errors.method, "asymptotic") &&
      plot.errors.type %in% c("simultaneous", "all"))
    interval <- .np_plot_copula_interval(interval, x, data, grid$xgrid, se,
      plot.errors.alpha, plot.errors.type, gaussian.draws, grid = grid)
  interval
}

.npcopula_add_interval_columns <- function(x, payload) {
  x <- as.data.frame(x)
  if (is.null(payload))
    return(x)
  x$center <- payload$center
  x$lower <- payload$center - payload$err[, 1L]
  x$upper <- payload$center + payload$err[, 2L]
  if (!is.null(payload$all.err)) {
    for (nm in names(payload$all.err)) {
      x[[paste0(nm, ".lower")]] <- payload$center - payload$all.err[[nm]][, 1L]
      x[[paste0(nm, ".upper")]] <- payload$center + payload$all.err[[nm]][, 2L]
    }
  }
  if (!is.null(payload$calibration)) attr(x, "band.calibration") <- payload$calibration
  x
}

print.npcopula <- function(x, ...) {
  dots <- list(...)
  n <- 6L
  if ("n" %in% names(dots)) {
    n <- dots[["n"]]
    dots[["n"]] <- NULL
  }

  target <- x$target
  evaluation <- x$evaluation
  ntrain <- x$ntrain
  xnames <- x$xnames
  grid.dim <- x$grid.dim

  cat("\nKernel Copula ", if (identical(target, "density")) "Density" else "Distribution",
      ": ", ntrain, " training points, in ", length(xnames),
      " variable(s)\n", sep = "")
  cat("Evaluation: ", evaluation, sep = "")
  if (!is.null(grid.dim))
    cat(" (grid ", paste(grid.dim, collapse = " x "), ")", sep = "")
  cat("\n\n")
  do.call(print, c(list(x = utils::head(as.data.frame(x), n = n)), dots))
  invisible(x)
}

summary.npcopula <- function(object, ...) {
  print(object, ...)
  .np_profile_print(object)
  cat("\nBandwidth summary:\n")
  summary(object$bws)
  cat("\nCopula value summary:\n")
  dots <- list(...)
  dots[["n"]] <- NULL
  do.call(print, c(list(x = summary(object$copula)), dots))
  invisible(object)
}

fitted.npcopula <- function(object, ...) {
  object$copula
}

.npcopula_predict_newdata_to_u <- function(object, newdata, allow.xnames = TRUE) {
  if (is.null(newdata))
    return(NULL)
  if (is.vector(newdata) && !is.list(newdata))
    return(matrix(newdata, nrow = 1L))

  nd <- as.data.frame(newdata)
  xnames <- object$xnames
  unames <- paste0("u", seq_along(xnames))
  if (!isTRUE(allow.xnames) &&
      (is.data.frame(newdata) || !is.null(colnames(newdata)))) {
    if (length(xnames) && all(xnames %in% names(nd)) &&
        !all(unames %in% names(nd)))
      stop("newdata with original variable names is ambiguous for npcopula; supply probability coordinates via 'u' or use newdata columns named u1, u2, ...",
           call. = FALSE)
    out <- .np_native_newdata_parts(
      newdata, list(u = unames), "predict.npcopula")$u
    names(out) <- xnames
    return(out)
  }
  if (length(unames) && all(unames %in% names(nd))) {
    out <- nd[, unames, drop = FALSE]
    names(out) <- xnames
    return(out)
  }
  if (length(xnames) && all(xnames %in% names(nd))) {
    if (!isTRUE(allow.xnames)) {
      stop("newdata with original variable names is ambiguous for npcopula; supply probability coordinates via 'u' or use newdata columns named u1, u2, ...",
           call. = FALSE)
    }
    return(nd[, xnames, drop = FALSE])
  }
  nd
}

predict.npcopula <- function(object,
                             newdata = NULL,
                             u = NULL,
                             se.fit = FALSE,
                             output = c("vector", "object", "data"),
                             ...) {
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  output <- match.arg(output)
  dots <- list(...)
  if ("se" %in% names(dots)) {
    requested.se <- npValidateScalarLogical(dots[["se"]], "se")
    if (!identical(requested.se, se.fit))
      stop("conflicting 'se' and 'se.fit' requests; use se.fit to request prediction standard errors",
           call. = FALSE)
    dots[["se"]] <- NULL
  }

  if (is.null(u) && !is.null(newdata)) {
    u <- .npcopula_predict_newdata_to_u(object, newdata, allow.xnames = FALSE)
  } else if (!is.null(u)) {
    u <- .npcopula_predict_newdata_to_u(object, u, allow.xnames = TRUE)
  }

  if (is.null(u) && !length(dots)) {
    ev <- object
  } else {
    data <- dots$data
    dots$data <- NULL
    if (is.null(data))
      data <- object$data
    if (is.null(data))
      stop("npcopula object does not retain the training data needed for prediction; refit with npcopula()")
    for (control in c("n.quasi.inv", "er.quasi.inv")) {
      if (!control %in% names(dots) && !is.null(object[[control, exact = TRUE]]))
        dots[control] <- list(object[[control, exact = TRUE]])
    }
    args <- c(list(bws = object$bws, data = data, se = se.fit),
              if (is.null(u)) list() else list(u = u),
              dots)
    ev <- do.call(npcopula, args)
  }

  prediction.se <- if (se.fit) se(ev) else NULL
  if (identical(output, "object"))
    return(ev)
  if (identical(output, "data"))
    return(as.data.frame(ev))
  if (se.fit)
    return(list(fit = fitted(ev), se.fit = prediction.se, df = ev$ntrain))
  fitted(ev)
}

se.npcopula <- function(x) {
  value <- x[["copulaerr", exact = TRUE]]
  if (length(value) != length(x[["copula", exact = TRUE]]))
    value <- NULL
  .np_require_stored_se(
    x, value, "npcopula", what = "copula standard errors",
    expr = substitute(x),
    data.hint = "data = training.data, u = evaluation.grid"
  )
}

as.data.frame.npcopula <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- x$eval
  if (is.null(row.names)) {
    row.names <- .set_row_names(nrow(out))
  }
  attr(out, "row.names") <- row.names
  out
}

plot.npcopula <- function(x,
                          perspective = TRUE,
                          view = c("rotate", "fixed", "surface", "contour", "image",
                                   "empirical", "all"),
                          renderer = c("base", "rgl"),
                          errors = c("none", "bootstrap", "asymptotic"),
                          band = c("pointwise", "bonferroni",
                                   "simultaneous", "all"),
                          alpha = 0.05,
                          bootstrap = c("inid", "fixed", "geom"),
                          B = 9999,
                          center = c("estimate", "bias-corrected"),
                          boot.control = np_boot_control(),
                          output = c("plot", "data", "plot-data"),
                          legend = TRUE,
                          theta = 0.0,
                          phi = 20.0,
                          xlab = "u1",
                          ylab = "u2",
                          zlab = NULL,
                          main = NULL,
                          col = NULL,
                          border = .np_plot_color("surface_border"),
                          zlim = NULL,
                          gaussian.draws = 9999L,
                          random.seed = 42L,
                          ..., interval = NULL) {
  .np_plot_check_public_names(.np_plot_dot_names(substitute(list(...))[-1L]))
  .np_plot_stop_unused_args(
    intersect(.np_plot_dot_names(substitute(list(...))[-1L]), "neval"),
    character()
  )
  bootstrap.supplied <- !missing(bootstrap) || !missing(B)
  supplied <- list()
  if (!missing(band)) supplied["band"] <- list(band)
  if (!missing(interval)) supplied["interval"] <- list(interval)
  if (!missing(boot.control)) supplied["boot.control"] <- list(boot.control)
  if (!missing(errors)) supplied$errors <- errors
  if (!missing(center)) supplied$center <- center
  if (!missing(random.seed)) supplied["random.seed"] <- list(NULL)
  translated <- .np_plot_family_interval_request(supplied, "npcopula")
  interval.supplied <- !missing(band) || !missing(alpha) || !is.null(interval)
  center.argument.supplied <- !missing(center)
  view <- match.arg(view)
  surface.view <- view %in% c("rotate", "fixed", "surface")
  rotate.surface <- identical(view, "rotate")
  renderer <- .np_plot_match_renderer(renderer)
  errors <- match.arg(errors)
  band <- if (is.null(interval)) match.arg(band) else translated$band
  joint.request <- identical(errors, "asymptotic") && band %in% c("simultaneous", "all")
  seeded <- joint.request || identical(errors, "bootstrap")
  if (!missing(gaussian.draws) && !joint.request)
    stop("Gaussian controls require asymptotic simultaneous or all bands", call. = FALSE)
  if (!missing(random.seed) && !seeded)
    stop("random.seed requires bootstrap or asymptotic simultaneous or all bands", call. = FALSE)
  if (joint.request)
    gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
  if (seeded)
    npValidateNonNegativeInteger(random.seed, "random.seed")
  bootstrap <- match.arg(bootstrap)
  center <- match.arg(center)
  finish.data <- function(value, selected.view = view) {
    if (!isTRUE(perspective) && selected.view %in% c("rotate", "surface", "fixed") &&
        identical(errors, "none") && !identical(x$evaluation, "sample"))
      selected.view <- "image"
    style <- plot.limit.style
    style$xlab <- xlab
    style$ylab <- ylab
    style$sub <- dots$sub
    if (selected.view != "all") style$main <- main
    if (selected.view %in% c("rotate", "fixed", "surface", "all")) {
      style$theta <- theta
      style$phi <- phi
      style$border <- border
      if (selected.view != "all") style$zlab <- zlab
      if (selected.view == "all") style$copula_zlim <- if (is.null(zlim)) c(0, 1) else zlim
    }
    style$col <- col
    style["legend"] <- list(legend)
    .np_plot_data_from_copula(
    value, list(errors = errors, band = band, alpha = alpha, center = center,
                bootstrap = bootstrap, B = B, gaussian_draws = gaussian.draws,
                random_seed = random.seed, seed_scope = if (seeded) "plot",
                argument_origin = argument.origin), density = isTRUE(x$density), view = selected.view,
    style = style, interval.request = translated$.np.interval.request)
  }
  output <- match.arg(output)
  if (output != "plot")
    argument.origin <- list(version = 1L, supplied = setdiff(names(match.call())[-1L], "x"))
  if (!is.numeric(alpha) || length(alpha) != 1L ||
      is.na(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 1L)
    stop("B must be a positive numeric scalar", call. = FALSE)
  zlim <- .npcopula_validate_zlim(zlim)
  if (!inherits(boot.control, "np_boot_control"))
    stop("boot.control must be created by np_boot_control()", call. = FALSE)
  if (isTRUE(boot.control[["calibration", exact = TRUE]] %in%
      c("percentile-tails", "symmetric-sd", "asymmetric-sd", "smoothed-percentile")))
    stop("this calibration requires supported bias-corrected density, distribution or regression inference", call. = FALSE)
  center.supplied <- center.argument.supplied &&
    .np_plot_center_needs_bootstrap(center, errors)
  if (identical(errors, "asymptotic") && center.supplied && !bootstrap.supplied)
    stop("asymptotic bias correction is unavailable for copula plots", call. = FALSE)
  if (!identical(errors, "bootstrap") && (bootstrap.supplied || center.supplied))
    stop("bootstrap controls require errors = \"bootstrap\"", call. = FALSE)
  if (identical(errors, "none") && interval.supplied)
    stop("band and alpha require errors != \"none\"", call. = FALSE)
  if (identical(errors, "bootstrap"))
    .np_plot_reject_wild_unsupervised(bootstrap, "copula estimators")
  dots <- .np_plot_unique_args(list(...))
  .np_plot_reject_unconstructed_grid(dots, "plot.npcopula",
                                    "set probability coordinates with u in npcopula()")
  plot.limit.style <- dots[intersect(names(dots), c("xlim", "ylim"))]
  # Height limits belong only to the fresh perspective surface. In view="all"
  # the saved panels are contour, empirical pairs and an automatic-range density.
  if (isTRUE(perspective) && surface.view && !identical(x$evaluation, "sample"))
    plot.limit.style <- .np_plot_apply_limits(plot.limit.style, zlim = zlim)
  if (!is.null(dots[["bias.control", exact = TRUE]]))
    .np_udist_score_scope(dots[["bias.control", exact = TRUE]], FALSE)
  sub.supplied <- "sub" %in% names(dots)
  target <- x$target
  target.label <- if (identical(target, "density")) "Copula Density" else "Copula"
  main.supplied <- !missing(main) && !is.null(main)
  if (is.null(zlab))
    zlab <- target.label
  if (is.null(main))
    main <- .npcopula_default_plot_main(target.label, view)

  xnames <- x$xnames
  if (length(xnames) != 2L)
    stop("plot.npcopula currently supports two-dimensional copula displays")

  if (identical(view, "all")) {
    if (isTRUE(x$density))
      stop("view='all' requires a copula distribution object",
           call. = FALSE)
    if (!identical(errors, "none"))
      stop("view='all' does not currently support interval overlays",
           call. = FALSE)
    if (identical(renderer, "rgl"))
      stop("view='all' is currently supported only with renderer='base'",
           call. = FALSE)
    all.data <- .npcopula_plot_all(
      x = x,
      xlab = xlab,
      ylab = ylab,
      theta = theta,
      phi = phi,
      col = col,
      border = border,
      zlim = zlim,
      dots = dots,
      draw = !identical(output, "data")
    )
    if (identical(output, "data") || identical(output, "plot-data"))
      return(finish.data(all.data))
    return(invisible(NULL))
  }

  if (identical(view, "empirical")) {
    if (!identical(errors, "none"))
      stop("view='empirical' does not support interval overlays",
           call. = FALSE)
    if (identical(renderer, "rgl"))
      stop("renderer='rgl' is supported only for grid surface displays in plot.npcopula",
           call. = FALSE)
    empirical <- .npcopula_empirical_eval(x)
    if (identical(output, "data"))
      return(finish.data(empirical, "empirical"))
    do.call(graphics::plot, .np_plot_literal_labels(c(list(x = empirical$u1, y = empirical$u2,
                                   xlab = xlab, ylab = ylab, cex = .np_plot_cex("copula_pair"),
                                   main = main),
                              dots)))
    if (identical(output, "plot-data"))
      return(finish.data(empirical, "empirical"))
    return(invisible(NULL))
  }

  evaluation <- x$evaluation
  if (identical(evaluation, "sample")) {
    if (!identical(errors, "none"))
      stop("npcopula intervals are available only for grid evaluation output",
           call. = FALSE)
    if (identical(renderer, "rgl"))
      stop("renderer='rgl' is supported only for grid surface displays in plot.npcopula",
           call. = FALSE)
    if (identical(output, "data"))
      return(finish.data(as.data.frame(x), "sample"))
    do.call(graphics::plot, .np_plot_literal_labels(c(list(x = x$u1, y = x$u2,
                                   xlab = xlab, ylab = ylab, main = main),
                              dots)))
    if (identical(output, "plot-data"))
      return(finish.data(as.data.frame(x), "sample"))
    return(invisible(NULL))
  }

  if (!identical(errors, "none") &&
      !(isTRUE(perspective) && surface.view) &&
      !identical(output, "data"))
    stop("npcopula interval plotting requires a surface view and perspective=TRUE",
         call. = FALSE)

  grid <- .npcopula_grid_eval(x)
  u1 <- grid$u1
  u2 <- grid$u2
  if (!identical(output, "data") && (length(u1) < 2L || length(u2) < 2L))
    stop("npcopula surface displays require at least two distinct values on each probability axis; use output=\"data\" for a singleton axis",
         call. = FALSE)
  z <- grid$z
  z.display <- .npcopula_clip_z_for_display(z, zlim)
  interval.compute <- function() .np_plot_progress_run(.npcopula_interval_payload(
    x = x,
    plot.errors.method = errors,
    plot.errors.alpha = alpha,
    plot.errors.type = band,
    plot.errors.center = center,
    plot.errors.boot.method = bootstrap,
    plot.errors.boot.num = as.integer(B),
    plot.errors.boot.blocklen = boot.control$blocklen,
    gaussian.draws = gaussian.draws
  ), enabled = identical(errors, "bootstrap"))
  payload <- if (seeded) .np_with_seed(random.seed, interval.compute()) else interval.compute()
  plot.data <- .npcopula_add_interval_columns(x, payload)
  if (identical(output, "data"))
    return(finish.data(plot.data))

  lerr <- herr <- lerr.all <- herr.all <- NULL
  if (!is.null(payload)) {
    if (!is.null(grid$display.rows))
      .npcopula_display_values(payload$center, grid)
    lerr <- .npcopula_grid_matrix(payload$center - payload$err[, 1L], grid,
      abs(payload$center) + abs(payload$err[, 1L]))
    herr <- .npcopula_grid_matrix(payload$center + payload$err[, 2L], grid,
      abs(payload$center) + abs(payload$err[, 2L]))
    if (identical(band, "all") && !is.null(payload$all.err)) {
      lerr.all <- lapply(payload$all.err, function(te)
        .npcopula_grid_matrix(payload$center - te[, 1L], grid,
          abs(payload$center) + abs(te[, 1L])))
      herr.all <- lapply(payload$all.err, function(te)
        .npcopula_grid_matrix(payload$center + te[, 2L], grid,
          abs(payload$center) + abs(te[, 2L])))
    }
  }
  if (is.null(zlim)) {
    zlim.values <- c(z, lerr, herr, unlist(lerr.all, use.names = FALSE),
                     unlist(herr.all, use.names = FALSE))
    zlim <- range(zlim.values, finite = TRUE)
    z.display <- z
  } else {
    lerr <- .npcopula_clip_z_for_display(lerr, zlim)
    herr <- .npcopula_clip_z_for_display(herr, zlim)
    lerr.all <- .npcopula_clip_z_list_for_display(lerr.all, zlim)
    herr.all <- .npcopula_clip_z_list_for_display(herr.all, zlim)
  }

  if (isTRUE(perspective) && surface.view) {
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.npcopula",
      perspective = perspective,
      supported.route = TRUE,
      view = if (identical(renderer, "rgl")) {
        "fixed"
      } else if (rotate.surface) {
        "rotate"
      } else {
        "fixed"
      }
    )
    if (identical(renderer, "rgl")) {
      rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
      rgl.controls <- .np_plot_rgl_controls(dots, legend = legend)
      rgl.out <- .np_plot_render_surface_rgl(
        automatic.limits = .np_plot_rgl_automatic_limits(list(
          xlim = dots$xlim, ylim = dots$ylim,
          zlim = plot.limit.style[["zlim", exact = TRUE]])),
        xlim = dots$xlim, ylim = dots$ylim,
        x = u1,
        y = u2,
        z = z.display,
        xlab = xlab,
        ylab = ylab,
        zlab = zlab,
        main = main,
        theta = rgl.view$theta,
        phi = rgl.view$phi,
        col = col,
        border = border,
        zlim = zlim,
        par3d.args = rgl.controls$par3d,
        view3d.args = rgl.controls$view3d,
        persp3d.args = rgl.controls$persp3d,
        grid3d.args = rgl.controls$grid3d,
        widget.args = rgl.controls$widget,
        draw.extras = function() {
          if (!is.null(payload)) {
            .np_plot_error_surfaces_rgl(
              x = u1,
              y = u2,
              plot.errors.type = band,
              plot.errors.method = errors,
              lerr = lerr,
              herr = herr,
              lerr.all = lerr.all,
              herr.all = herr.all,
              surface3d.args = rgl.controls$persp3d,
              legend3d.args = rgl.controls$legend3d
            )
          }
        }
      )
      return(.np_plot_rgl_finalize(
        rgl.out = rgl.out,
        plot.behavior = output,
        plot.data = if (identical(output, "plot-data")) finish.data(plot.data) else NULL
      ))
    }
    persp.args <- .np_plot_apply_limits(
      .np_plot_user_args(dots, "persp"), dots$xlim, dots$ylim)
    persp.col <- grDevices::adjustcolor(
      .np_plot_persp_surface_colors(z = z.display, col = col),
      alpha.f = .np_plot_surface_alpha("base")
    )
    grid.zlim <- if (is.null(zlim)) range(z.display, finite = TRUE) else zlim
    rotate.defaults <- .np_plot_rotate_defaults()
    dtheta <- rotate.defaults$dtheta
    frame.theta <- if (rotate.surface) {
      (0:((360 %/% dtheta - 1L))) * dtheta + theta
    } else {
      theta
    }
    rotation.progress <- .np_plot_rotation_progress_begin(length(frame.theta))
    on.exit(.np_plot_rotation_progress_end(rotation.progress), add = TRUE)

    for (frame.idx in seq_along(frame.theta)) {
      i <- frame.theta[[frame.idx]]
      persp.call <- list(x = u1, y = u2, z = z.display,
                         theta = i, phi = phi,
                         ticktype = "detailed",
                         xlab = xlab, ylab = ylab, zlab = zlab,
                         main = main, col = persp.col, border = border)
      if (!is.null(zlim))
        persp.call$zlim <- zlim
      persp.call <- .np_plot_merge_user_args(persp.call, persp.args)
      persp.mat <- .np_plot_render_surface_base_frame(
        persp.args = persp.call,
        xlim = range(u1, finite = TRUE),
        ylim = range(u2, finite = TRUE),
        zlim = grid.zlim
      )
      if (!is.null(payload)) {
        .np_plot_draw_error_wireframes_persp(
          x = u1,
          y = u2,
          persp.mat = persp.mat,
          plot.errors.type = band,
          lerr = lerr,
          herr = herr,
          lerr.all = lerr.all,
          herr.all = herr.all,
          border = .np_plot_color("context_wire"),
          lwd = .np_plot_scalar_default(dots$lwd, par()$lwd),
          annotation = .np_plot_variability_annotation_spec(
            plot.errors.method = errors,
            plot.errors.type = band,
            plot.errors.alpha = alpha,
            plot.errors.center = center,
            sub.supplied = sub.supplied,
            plot.args = persp.call,
            continuous = TRUE,
            fixed = !rotate.surface
          )
        )
        if (identical(band, "all") && !is.null(lerr.all) && !is.null(herr.all) &&
            isTRUE(legend)) {
          .np_plot_draw_all_band_legend(
            legend = TRUE,
            x = "topright",
            plot.errors.method = errors,
            lerr.all = lerr.all,
            herr.all = herr.all
          )
        }
      }
      rotation.progress <- .np_plot_rotation_progress_tick(rotation.progress, done = frame.idx)
      Sys.sleep(if (rotate.surface) rotate.defaults$sleep else 0.5)
    }
  } else if (identical(view, "contour")) {
    if (identical(renderer, "rgl"))
      stop("renderer='rgl' is supported only for surface views in plot.npcopula",
           call. = FALSE)
    do.call(graphics::contour, .np_plot_literal_labels(c(list(x = u1, y = u2, z = z,
                                      xlab = xlab, ylab = ylab, main = main),
                                 dots)))
  } else {
    if (identical(renderer, "rgl"))
      stop("renderer='rgl' is supported only for surface views in plot.npcopula",
           call. = FALSE)
    image.col <- if (is.null(col)) {
      grDevices::hcl.colors(100L, palette = "viridis")
    } else {
      col
    }
    do.call(graphics::image, .np_plot_literal_labels(c(list(x = u1, y = u2, z = z,
                                    xlab = xlab, ylab = ylab, main = main,
                                    col = image.col),
                               dots)))
  }
  if (identical(output, "plot-data"))
    return(finish.data(plot.data))
  invisible(NULL)
}

.npcopula_formula_bandwidth <- function(bw.args, target, u, evaluation, neval,
                                       expressions, envir) {
  frame.state <- new.env(parent = emptyenv())
  on.exit(rm(list = ls(frame.state, all.names = TRUE), envir = frame.state),
          add = TRUE)
  u.auto <- is.null(u) && identical(evaluation, "grid")
  frame.state$validate.training <- function(frame) {
    dat <- frame[, .np_formula_term_names(attr(attr(frame, "terms"), "term.labels")), drop = FALSE]
    if (u.auto && ncol(dat) != 2L)
      stop("automatic copula probability grids are supported only for two variables; supply 'u' or use evaluation='sample'")
  }
  bw.args$.np.formula.state <- frame.state
  bw.fun <- if (identical(target, "density")) npudensbw else npudistbw
  bw <- .np_progress_select_bandwidth_enhanced(
    if (identical(target, "density")) "Selecting copula density bandwidth" else "Selecting copula distribution bandwidth",
    .np_formula_dispatch_call(bw.fun, bw.args, expressions, envir)
  )
  mf <- .np_formula_frame_take(frame.state)
  dat <- mf[, .np_formula_term_names(attr(attr(mf, "terms"), "term.labels")), drop = FALSE]
  if (u.auto) u <- .npcopula_make_auto_u(names(dat), neval)
  list(bws = bw, data = dat, u = u, u.auto = u.auto)
}

npcopula.formula <- function(bws,
                             data = NULL,
                             u = NULL,
                             target = c("distribution", "density"),
                             evaluation = c("grid", "sample"),
                             neval = 30,
                             n.quasi.inv = 1000,
                             er.quasi.inv = 1,
                             ..., se = FALSE) {
  se <- npValidateScalarLogical(se, "se")
  .npRmpi_require_active_slave_pool(where = "npcopula()")
  target <- .npcopula_validate_target(target)
  evaluation <- .npcopula_validate_evaluation(evaluation)
  neval <- .npcopula_validate_neval(neval)

  bw.args <- c(
    list(formula = bws),
    if (is.null(data)) list() else list(data = data),
    .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment())
  )
  prepared <- .npcopula_formula_bandwidth(bw.args, target, u, evaluation, neval,
    substitute(list(...))[-1L], environment())

  npcopula.default(
    bws = prepared$bws,
    data = prepared$data,
    u = prepared$u,
    target = target,
    evaluation = if (is.null(prepared$u)) "sample" else "grid",
    neval = neval,
    n.quasi.inv = n.quasi.inv,
    er.quasi.inv = er.quasi.inv,
    u.auto = prepared$u.auto,
    se = se
  )
}

npcopula.default <- function(bws,
                             data,
                             u = NULL,
                             target = NULL,
                             evaluation = c("sample", "grid"),
                             neval = 30,
                             n.quasi.inv = 1000,
                             er.quasi.inv = 1,
                             ..., se = FALSE) {
  if (!missing(bws) && inherits(bws, c("bandwidth", "dbandwidth")))
    .np_reject_fit_subset(substitute(list(...))[-1L])

  se <- npValidateScalarLogical(se, "se")
  dots <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())
  u.auto <- isTRUE(dots$u.auto)
  dots$u.auto <- NULL
  formula.from.target <- !missing(target) && inherits(target, "formula")
  formula.from.u <- !missing(u) && inherits(u, "formula")
  formula.from.evaluation <- !missing(evaluation) && inherits(evaluation, "formula")
  formula.arg <- if (formula.from.target) {
    target
  } else if (formula.from.u) {
    u
  } else if (formula.from.evaluation) {
    evaluation
  } else if (length(dots) && inherits(dots[[1L]], "formula")) {
    dots[[1L]]
  } else {
    NULL
  }
  if (!is.null(formula.arg) &&
      !isa(bws, "dbandwidth") && !isa(bws, "bandwidth")) {
    if (length(dots) && inherits(dots[[1L]], "formula"))
      dots[[1L]] <- NULL
    .npRmpi_require_active_slave_pool(where = "npcopula()")
    target.formula <- .npcopula_validate_target(
      if (!missing(target) && !is.null(target) && !formula.from.target)
        target
      else
        c("distribution", "density")
    )
    evaluation.formula <- .npcopula_validate_evaluation(
      if (!missing(evaluation) && !formula.from.evaluation)
        evaluation
      else
        c("grid", "sample")
    )
    neval.formula <- .npcopula_validate_neval(if (!missing(neval)) neval else 30)
    u.formula <- if (formula.from.u || missing(u)) NULL else u
    bw.args <- c(
      list(formula = formula.arg),
      if (missing(data)) list() else list(data = data),
      list(bws = bws),
      dots
    )
    prepared <- .npcopula_formula_bandwidth(bw.args, target.formula,
      u.formula, evaluation.formula, neval.formula,
      substitute(list(...))[-1L], environment())
    args <- c(
      list(bws = prepared$bws,
           data = prepared$data,
           u = prepared$u,
           target = target.formula,
           evaluation = if (is.null(prepared$u)) "sample" else "grid",
           neval = neval.formula,
           n.quasi.inv = n.quasi.inv,
           er.quasi.inv = er.quasi.inv,
           u.auto = prepared$u.auto,
           se = se)
    )
    return(do.call(npcopula.default, .np_formula_options(args, "npcopula.default")))
  }

  .npRmpi_require_active_slave_pool(where = "npcopula()")
  # Preserve ordinary native-dot forcing when no formula owns subset.
  .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  evaluation <- .npcopula_validate_evaluation(evaluation)
  neval <- .npcopula_validate_neval(neval)
  start.time <- proc.time()[3]

  if(missing(data)) stop("You must provide a data frame")
  if(!is.data.frame(data)) stop("Object `data' must be a data frame")
  if(missing(bws)) stop("You must provide a bandwidth object")
  if(!isa(bws,"dbandwidth") && !isa(bws,"bandwidth"))
    stop("you must provide a density (npudensbw) or distribution (npudistbw) object")

  density <- isa(bws, "bandwidth")
  inferred.target <- if (density) "density" else "distribution"
  if (!is.null(target)) {
    target <- .npcopula_validate_target(target)
    if (!identical(target, inferred.target))
      stop("'target' conflicts with the supplied bandwidth object")
  } else {
    target <- inferred.target
  }

  result <- .npcopula_eval(
    bws = bws,
    data = data,
    u = u,
    target = target,
    evaluation = evaluation,
    neval = neval,
    n.quasi.inv = n.quasi.inv,
    er.quasi.inv = er.quasi.inv,
    u.auto = u.auto,
    se = se
  )
  result$timing <- proc.time()[3] - start.time
  result
}

.npcopula_eval <- function(bws,
                           data,
                           u = NULL,
                           target,
                           evaluation,
                           neval,
                           n.quasi.inv,
                           er.quasi.inv,
                           u.auto = FALSE,
                           se = FALSE) {
  # Keep npcopula as a local orchestrator in session mode.
  # Dispatching the full routine can deadlock because it nests many estimator
  # calls; those inner calls are already MPI-aware and dispatch independently.
  density <- identical(target, "density")
  num.var <- length(bws$xnames)
  data <- toFrame(data)
  if (anyDuplicated(names(data)) || anyDuplicated(bws$xnames) ||
      !all(bws$xnames %in% names(data)) || ncol(data) != num.var)
    stop("copula data columns must uniquely match the bandwidth variable names",
         call. = FALSE)
  data <- data[, bws$xnames, drop = FALSE]
  u <- .npcopula_validate_u(u, num.var)
  n.quasi.inv <- .npcopula_validate_n_quasi_inv(n.quasi.inv)
  er.quasi.inv <- .npcopula_validate_er_quasi_inv(er.quasi.inv)
  if(any(is.na(data))) stop("NA values present in data - recompute bw object with na.omit on data")
  if(bws$nuno>0) stop("unordered factors not suitable for copula estimation")

  u.provided <- !is.null(u)
  grid.dim <- .npcopula_grid_dim(u, num.var)
  u.input <- if (u.provided) as.data.frame(u) else NULL
  u.requested <- u

  progress.total <- .npcopula_progress_total(density = density,
                                             u.provided = u.provided,
                                             num.var = num.var) + as.integer(se)
  progress <- .npcopula_progress_begin(target = target,
                                       evaluation = if (u.provided) "grid" else "sample",
                                       total = progress.total)
  se.progress <- NULL
  on.exit(.np_progress_end(if (is.null(se.progress)) progress else se.progress$state),
          add = TRUE)
  stage <- 0L

  if(is.null(u)) {
    stage <- stage + 1L
    progress <- .npcopula_progress_step(
      progress, stage,
      if(!density) "joint distribution at sample realizations" else "joint density at sample realizations"
    )
    if(!density) {
      copula <- fitted(npudist(bws=bws,tdat=data))
    } else {
      copula <- fitted(npudens(bws=bws,tdat=data))
    }

    u <- matrix(NA,nrow(data),num.var)
    for (j in seq_len(num.var)) {
      stage <- stage + 1L
      progress <- .npcopula_progress_step(
        progress, stage,
        sprintf("marginal %s at sample realizations", bws$xnames[j])
      )
      tdat <- .npcopula_marginal_data(bws, data, j)
      bws.F.marginal <- .npcopula_marginal_bw(bws, data, j, target = "distribution")

      u[,j] <- fitted(.npRmpi_with_local_regression(npudist(bws = bws.F.marginal, tdat = tdat)))
      if(density) {
        bws.f.marginal <- .npcopula_marginal_bw(bws, data, j, target = "density")
        copula <- copula/NZD(fitted(.npRmpi_with_local_regression(npudens(bws = bws.f.marginal, tdat = tdat))))

      }
    }
  } else {
    n.u <- nrow(u)
    x.u <- data.frame(matrix(NA,n.u,num.var))
    names(x.u) <- bws$xnames
    for (j in seq_len(num.var)) {
      stage <- stage + 1L
      progress <- .npcopula_progress_step(
        progress, stage,
        sprintf("quasi-inverse marginal %s", bws$xnames[j])
      )
      x.marginal <- data[[bws$xnames[j]]]
      quantile.seq <- seq(0,1,length=round(n.quasi.inv/2))
      if(is.numeric(x.marginal)) {
        x.er <- extendrange(x.marginal,f=er.quasi.inv)
        # Keep the inverse grid within the fitted marginal kernel domain.
        if (!is.null(bws$ckerlb)) x.er[1L] <- max(x.er[1L], bws$ckerlb[j])
        if (!is.null(bws$ckerub)) x.er[2L] <- min(x.er[2L], bws$ckerub[j])
        x.q <- quantile(x.marginal,quantile.seq)
        x.eval <- sort(c(seq(x.er[1],x.er[2],length=round(n.quasi.inv/2)),x.q))
      } else {
        x.u[,j] <- .np_factor_with_levels(x.u[,j],levels=levels(x.marginal),ordered=TRUE)
        x.q <- uocquantile(x.marginal, quantile.seq)
        x.eval <- sort(.np_factor_with_levels(c(as.character(x.q),as.character(x.q)),levels=levels(x.marginal),ordered=TRUE))
      }
      tdat <- .npcopula_marginal_data(bws, data, j)
      edat <- .npcopula_marginal_eval_data(bws, data.frame(x.eval), 1L)
      names(edat) <- bws$xnames[j]
      bws.F.marginal <- .npcopula_marginal_bw(bws, data, j, target = "distribution")
      F <- fitted(.npRmpi_with_local_regression(npudist(tdat = tdat,
                          edat = edat,
                          bws = bws.F.marginal)))
      u[u[,j] < min(F), j] <- min(F)
      u[u[,j] > max(F), j] <- max(F)
      for (i in seq_len(n.u)) {
        x.u[i,j] <-  min(x.eval[F>=u[i,j]])
      }
    }

    stage <- stage + 1L
    progress <- .npcopula_progress_step(progress, stage, "expand u grid")
    x.u <- expand.grid(data.frame(x.u))
    for (k in seq_len(ncol(x.u))) {
      if(is.ordered(data[,k])) x.u[,k] <- .np_factor_with_levels(x.u[,k],levels=levels(data[,k]),ordered=TRUE)
    }
    if(!density) {
      stage <- stage + 1L
      detail <- "joint distribution on expanded grid"
      progress <- .npcopula_progress_step(progress, stage, detail)
      copula <- .npcopula_eval_expanded_grid(
        bws = bws,
        data = data,
        x.u = x.u,
        density = density
      )
    } else {
      stage <- stage + 1L
      detail <- "copula density on expanded grid"
      progress <- .npcopula_progress_step(progress, stage, detail)
      copula <- .npcopula_eval_expanded_grid(
        bws = bws,
        data = data,
        x.u = x.u,
        density = density
      )
    }
  }

  if(!u.provided) {
    u <- data.frame(u)
    names(u) <- paste("u", seq_len(num.var), sep = "")
    out <- data.frame(copula,u)
  } else {
    u.grid <- expand.grid(data.frame(u.requested))
    names(u.grid) <- paste("u", seq_len(num.var), sep = "")
    u <- expand.grid(data.frame(u))
    names(u) <- paste("u", seq_len(num.var), sep = "")
    out <- data.frame(copula,u,x.u)
  }

  result <- .npcopula_object(
    result = out,
    bws = bws,
    data = data,
    target = target,
    evaluation = if (u.provided) "grid" else "sample",
    u.provided = u.provided,
    u.auto = u.auto,
    grid.dim = grid.dim,
    u.input = u.input,
    u.grid = if (u.provided) u.grid else NULL,
    neval = neval,
    n.quasi.inv = n.quasi.inv,
    er.quasi.inv = er.quasi.inv
  )
  result <- .np_profile_describe(result, if (u.provided) "Evaluation grid" else "Training",
                                if (u.provided) x.u else data)
  result[["se"]] <- se
  if (se) {
    progress <- .npcopula_progress_step(
      progress, stage + 1L, "asymptotic standard errors"
    )
    # Preserve the established external-query uncertainty geometry, which
    # need not match the sample point fit's training-identity NN geometry.
    se.progress <- new.env(parent = emptyenv())
    se.progress$state <- progress
    se.progress$done <- stage + 1L
    result[["copulaerr"]] <- .npcopula_asymptotic_se(
      result, data = data, xgrid = .npcopula_eval_xgrid(result),
      progress.context = se.progress
    )
  }
  result
}
