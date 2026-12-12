# A display-only fallback permits replay of an entirely unavailable target.
# It does not change retained values, intervals or their statuses.
.np_plot_data_limits <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) range(x) else c(0, 1)
}

# Only complete categorical bands have a known cap width before plot.window.
# The positions here are consecutive category codes. For four or more codes
# the regular axis expansion already covers the caps drawn by draw.error.bars.
.np_plot_factor_caps <- function(frame, ids, intervals) {
  # A saved wrapper may have supplied a partial name to plot.default.
  if (any(names(frame) %in% c("xlim", "xli", "xl", "asp", "as", "log", "lo",
                             "xlog", "xpd", "new", "usr", "panel.first", "panel.last")))
    return(NULL)
  axis <- frame[["xaxs"]]
  if (is.null(axis)) axis <- graphics::par("xaxs")
  if (!identical(axis, "r") || !identical(graphics::par("xpd"), FALSE) ||
      isTRUE(graphics::par("new")))
    return(NULL)

  x <- frame$x
  limits <- range(x)
  half <- 0.15 * diff(limits) / length(x)
  ends <- c(1L, length(x))
  extend <- c(FALSE, FALSE)
  complete <- TRUE
  rows <- list()
  for (scope in unique(intervals$band)) {
    group <- which(intervals$band == scope)
    i <- group[match(ids, intervals$row_id[group])]
    lower <- intervals$lower[i]
    upper <- intervals$upper[i]
    keep <- which(is.finite(lower) & is.finite(upper))
    complete <- complete && length(keep) == length(x)
    if (complete) extend <- extend | (lower[ends] != upper[ends])
    rows[[scope]] <- list(ord = i, keep = keep)
  }
  list(rows = rows, xlim = if (complete && any(extend))
    limits + c(-half, half) * extend)
}

.np_plot_coefficient_ylim <- function(ylim, estimates, lower, upper) {
  if (!is.null(ylim) || !length(lower)) return(ylim)
  .np_plot_data_limits(c(0, estimates, lower, upper))
}

.np_plot_data_surface_map <- function(grid, columns) {
  x <- grid[[columns[1L]]]
  y <- grid[[columns[2L]]]
  ux <- sort(unique(x))
  uy <- sort(unique(y))
  index <- match(x, ux) + (match(y, uy) - 1L) * length(ux)
  duplicate <- which(duplicated(index))
  if (anyNA(index) || length(index) - length(duplicate) != as.double(length(ux)) * length(uy))
    stop("plot surface grid is not rectangular", call. = FALSE)
  list(x = ux, y = uy, index = index, duplicate = duplicate,
       first = if (length(duplicate)) match(index[duplicate], index))
}

.np_plot_data_surface_check <- function(map, values) {
  if (length(map$duplicate) && !identical(unname(values[map$duplicate]), unname(values[map$first])))
    stop("duplicate surface coordinates have conflicting values", call. = FALSE)
}

.np_plot_data_surface <- function(grid, values, columns, map = .np_plot_data_surface_map(grid, columns)) {
  .np_plot_data_surface_check(map, values)
  z <- matrix(NA_real_, length(map$x), length(map$y))
  z[map$index] <- values
  list(x = map$x, y = map$y, z = z)
}

# Pure replay: no estimator, bandwidth-selection, bootstrap or RNG operation is
# reachable from this method. Every endpoint comes from the interval table.
plot.np_plot_data <- function(x, y = NULL, ..., panel = NULL, target = NULL,
                               band = NULL, renderer = c("base", "rgl"), layout = "auto", view = "fixed") {
  dot.names <- .np_plot_dot_names(substitute(list(...))[-1L])
  .np_plot_check_public_names(dot.names, replay = TRUE)
  raw.dots <- as.list(substitute(list(...)))[-1L]
  computation <- c("interval", "B", "alpha", "center", "errors", "bootstrap", "boot.control",
    "bias.control", "random.seed", "gaussian.draws", "gradients", "gradient.order",
    "tau", "coef", "coef.index", "output", "perspective")
  control <- which(dot.names %in% computation | grepl("^plot[.]errors([.]|$)", dot.names))
  grid.names <- c("neval", "xq", "xtrim", "yq", "ytrim", "zq", "ztrim", "grid.control")
  overrides <- dot.names[setdiff(seq_along(dot.names), control)]
  if (length(overrides)) {
    display <- unique(c(.np_plot_graphics_arg_names(), .np_plot_rgl_prefixed_arg_names(),
      unlist(lapply(c("plot","points","lines","persp","bxp"), .np_plot_user_arg_names),
             use.names=FALSE), grid.names, "legend",
      setdiff(names(formals(graphics::contour.default)), c("x","y","z","...")),
      setdiff(names(formals(graphics::image.default)), c("x","y","z","..."))))
    .np_plot_stop_unused_args(setdiff(overrides, display), display)
  }
  # Only a symbol can forward a caller's NULL default. A call such as
  # B = refit() is an invalid request and must never run during redraw.
  reject <- function(nm) {
    if (nm == "interval")
      stop("replay uses stored intervals; select a stored scope with band", call. = FALSE)
    stop("create new plot data to change ", nm, call. = FALSE)
  }
  for (i in control) {
    value <- raw.dots[[i]]
    if (!is.null(value) && !is.symbol(value)) reject(dot.names[i])
  }
  for (i in control) if (!is.null(...elt(i))) reject(dot.names[i])
  if (!is.null(y)) stop("y is not used when replaying plot data", call. = FALSE)
  .np_plot_data_validate(x)
  renderer <- match.arg(renderer)
  view <- match.arg(view, c("fixed", "rotate"))
  layout <- .np_plot_match_layout(layout)
  auto.layout <- .np_plot_resolve_mfrow(layout)
  dots <- list(...)
  if (length(control)) dots[control] <- NULL
  if (x$family %in% c("npcopula", "npconmode"))
    .np_plot_reject_unconstructed_grid(dots, "saved copula/conditional-mode replay",
                                      "create new plot data to change the grid")
  # Other families historically accept grid controls on replay. Explain the retained
  # grid and remove the option before it can reach the graphics device.
  grid.controls <- intersect(names(dots), grid.names)
  changed.grid <- grid.controls[!vapply(dots[grid.controls], is.null, logical(1L))]
  if (length(changed.grid))
    warning("replaying the stored grid; create new plot data to change ",
            paste(changed.grid, collapse = ", "), call. = FALSE)
  dots[grid.controls] <- NULL
  for (key in intersect(names(dots), c("xlim", "ylim", "zlim"))) {
    limits <- dots[[key]]
    if (!is.null(limits) && (length(limits) != 2L || !is.numeric(limits) || any(!is.finite(limits))))
      stop("invalid ", key, ": expected two finite values", call. = FALSE)
  }
  panels <- if (is.null(panel)) names(x$panels) else .np_plot_data_select(panel, names(x$panels), "panel")
  jobs <- list()
  for (pid in panels) {
    p <- x$panels[[pid]]
    ids <- unique(p$values$target_id)
    if (renderer == "rgl" && (!identical(p$display$kind, "surface") ||
        isTRUE(p$display$view %in% c("contour", "image"))))
      stop("this display uses the base renderer", call. = FALSE)
    if (identical(x$family, "npcopula") && identical(p$display$kind, "surface") &&
        !is.null(dots$zlim)) .npcopula_validate_zlim(dots$zlim)
    if (!is.null(target)) ids <- .np_plot_data_select(target, ids, "target")
    for (tid in ids) {
      scope <- if (!is.null(band))
        {
          choices <- unique(p$intervals$band[p$intervals$target_id == tid])
          if (!length(choices)) stop("invalid band selection: this target has no stored intervals", call. = FALSE)
          .np_plot_data_select(band, choices, "band")
        }
      job <- list(panel = pid, target = tid, scope = scope)
      if (identical(p$display$kind, "surface")) {
        selected <- p$values$target_id == tid
        rows <- p$values$row_id[selected]
        grid <- p$grid[rows, , drop = FALSE]
        columns <- if (!is.null(p$display$coordinates)) match(p$display$coordinates, names(grid)) else
          which(vapply(grid, function(g) length(unique(g)) > 1L, logical(1L)))
        if (length(columns) == 2L) {
          if (anyNA(columns)) stop("unknown plot surface coordinate", call. = FALSE)
          map <- .np_plot_data_surface_map(grid, columns)
          if (length(map$duplicate)) {
            .np_plot_data_surface_check(map, p$values$estimate[selected])
            .np_plot_data_surface_check(map, p$values$bias_corrected[selected])
            for (curve in p$display$shape[c("estimate", "corrected")])
              if (!is.null(curve)) .np_plot_data_surface_check(map, curve[selected])
            intervals <- p$intervals[p$intervals$target_id == tid, , drop = FALSE]
            for (bn in if (is.null(scope)) unique(intervals$band) else scope) {
              d <- intervals[intervals$band == bn, , drop = FALSE]
              ord <- match(rows, d$row_id)
              .np_plot_data_surface_check(map, d$lower[ord])
              .np_plot_data_surface_check(map, d$upper[ord])
            }
          }
          job$map <- map
        }
      }
      jobs[[length(jobs) + 1L]] <- job
      if (is.null(panel) && is.null(target) && length(p$display$companion_surface)) {
        job$companion <- TRUE
        jobs[[length(jobs) + 1L]] <- job
      }
    }
  }
  if (!length(jobs)) stop("plot data contains no targets to draw", call. = FALSE)
  if (view == "rotate" && (length(jobs) != 1L || renderer != "base" ||
      !identical(x$panels[[jobs[[1L]]$panel]]$display$kind, "surface") ||
      isTRUE(x$panels[[jobs[[1L]]$panel]]$display$view %in% c("contour", "image"))))
    stop("select one stored perspective surface for base rotation", call. = FALSE)
  if (length(jobs) > 1L && renderer == "base" && isTRUE(auto.layout)) {
    old <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(old), add = TRUE)
    graphics::par(mfrow = grDevices::n2mfrow(length(jobs)))
  }
  annotation <- .np_plot_variability_context(renderer == "base" && length(jobs) > 1L && isTRUE(auto.layout))
  widget <- NULL
  for (job in jobs) {
    p <- x$panels[[job$panel]]
    values <- p$values[p$values$target_id == job$target, , drop = FALSE]
    intervals <- p$intervals[p$intervals$target_id == job$target, , drop = FALSE]
    if (!is.null(band)) {
      selected <- job$scope
      intervals <- intervals[intervals$band == selected, , drop = FALSE]
    }
    grid <- p$grid[values$row_id, , drop = FALSE]
    label <- x$targets$label[match(job$target, x$targets$target_id)]
    display <- p$display
    style <- .np_plot_data_field(display, "style", list())
    native <- display[["graphics"]]
    defaults <- display[["graphics_defaults"]]
    if (isTRUE(job$companion)) {
      display$view <- "surface"
      native <- utils::modifyList(native, display$companion_surface)
      defaults$main <- defaults$zlab <- "Copula"
    }
    if (!is.null(native)) {
      # Replace the shared X-role limits even if this Z panel has automatic limits.
      if (identical(display$kind, "curve") && length(display$columns) &&
          identical(p$variables$role[display$columns[1L]], "Z")) style$xlim <- NULL
      style[names(native)] <- native
      ylab <- display[["target_ylab"]][[job$target]]
      if (!is.null(ylab)) {
        defaults$ylab <- ylab
        if (is.null(display$style$ylab)) style$ylab <- ylab
      }
    }
    style[names(dots)] <- dots
    # Base graphics deparses x/y when a label is removed. Restore the
    # semantic default before assembling the graphics call.
    for (key in intersect(names(dots), c("main", "sub", "xlab", "ylab", "zlab"))) {
      if (is.null(dots[[key]])) style[[key]] <- defaults[[key]]
    }
    if ("xlim" %in% names(dots) && is.null(dots$xlim)) style$xlim <- NULL
    if ("ylim" %in% names(dots) && is.null(dots$ylim)) style$ylim <- defaults$ylim
    if (renderer == "base") .np_plot_variability_panel_begin(annotation)
    shape <- display$shape
    restricted <- if (!is.null(shape)) shape$estimate[p$values$target_id == job$target]
    corrected.shape <- if (!is.null(shape$corrected)) shape$corrected[p$values$target_id == job$target]
    shape.legend <- if ("legend" %in% names(dots)) dots$legend else shape$legend
    ordinary.legend <- if ("legend" %in% names(dots)) dots$legend else display[["legend"]]
    style$legend <- NULL
    caption <- display[["caption"]]
    band.scope <- if (is.null(band)) caption$band else if (identical(caption$band, "pmzsd")) "pmzsd" else job$scope
    constrained <- identical(shape$interval_owner, "constrained")
    # Earlier saved plots already identify ordinary spread on the target.
    # Never infer it from a missing construction or the endpoint geometry.
    if (!constrained && (!is.null(caption) || identical(view, "rotate")) &&
        identical(x$request$errors, "bootstrap") &&
        identical(x$request$center, "bias-corrected")) {
      owner <- x$targets$inference_id[match(job$target, x$targets$target_id)]
      if (length(owner) == 1L && !is.na(owner)) {
        note <- x$inference[[owner]][["correction_uncertainty"]]
        if (is.character(note) && identical(note, .np_plot_ordinary_note(x[["family"]]))) {
          # Older surfaces can retain the target qualification with the
          # subtitle suppressed. Use it for the rotating legend only.
          if (is.null(caption)) caption <- list(suppressed = TRUE)
          caption$construction <- "ordinary-spread"
        }
      }
    }
    method <- if (constrained) .np_plot_data_shape_method(x, job$target)
    band.errors <- if (constrained && !is.null(method)) {
      owner <- x$targets$inference_id[match(job$target, x$targets$target_id)]
      if (!is.na(owner)) x$inference[[owner]][["errors"]]
    }
    band.label <- if (!is.null(band) && length(shape$band_labels))
      unname(shape$band_labels[job$scope]) else shape$band_label
    if (constrained && length(band.errors) && length(band.label))
      band.label <- paste(band.label, paste0("(", band.errors, ")"))
    count.exact <- x$family %in% c("npcdist", "npudens", "npcdens", "npudist") && identical(x$request$errors, "exact-binomial")
    caption.spec <- function(args, continuous, fixed = TRUE) {
      # A supplied subtitle can suppress the caption while the legend
      # still needs its construction, including on replay of explicit NULL.
      if (!constrained && (is.null(caption) || isTRUE(caption[["suppressed"]]))) return(NULL)
      spec <- .np_plot_variability_annotation_spec(x$request$errors, band.scope, x$request$alpha,
        x$request$center, !is.null(style$sub), args,
        context = annotation, continuous = continuous, construction = caption$construction, fixed = fixed,
        per.quantile = isTRUE(caption[["per_quantile"]]))
      if ((count.exact || (identical(x$request$errors, "score") && identical(x$family, "npconmode"))) && !is.null(spec)) {
        scope <- if (identical(band.scope, "all")) "pointwise, simultaneous and Bonferroni" else band.scope
        spec$labels <- paste(.np_plot_variability_level(x$request$alpha), scope, caption$construction, "intervals")
      }
      if (constrained && !is.null(spec)) {
        if (!length(method)) return(NULL)
        spec$labels <- c(if (length(band.label)) paste(band.label, method, sep = " / "), method)
      }
      spec
    }
    draw.legend <- function(points = FALSE, surface = FALSE) .np_shape_plot_legend(style, shape.legend,
      any(is.finite(values$bias_corrected)), nrow(intervals) > 0L, isTRUE(x$request$gradients),
      shape$gradient.label, points, renderer, surface, band.label = if (constrained && length(method) &&
          (!is.null(style$sub))) paste(band.label, method, sep = "\n") else band.label,
      corrected.label = if (!is.null(shape$corrected_label)) shape$corrected_label else
        if (!is.null(shape$corrected)) "Bias-corrected concave fit")
    if (identical(display$kind, "iv")) {
      spec <- list(curve.args = c(list(x = grid[[1L]], y = values$estimate), display$curve_args),
        frame.args = display$frame_args,
        continuous = display$continuous, overlay = !is.null(display$overlay),
        overlay.x = display$overlay$x, overlay.y = display$overlay$y,
        overlay.args = display$overlay_args, rug = !is.null(display$rug), rug.x = display$rug)
      .np_iv_plot_render(.np_iv_plot_replay_spec(spec, dots))
      next
    }
    varying <- if (!is.null(display$coordinates)) match(display$coordinates, names(grid)) else
      which(vapply(grid, function(g) length(unique(g)) > 1L, logical(1L)))
    if (identical(display$kind, "coefficients")) {
      if (renderer != "base") stop("coefficient displays use the base renderer", call. = FALSE)
      heights <- if (isTRUE(display$corrected_bars)) values$bias_corrected else values$estimate
      style$ylim <- .np_plot_coefficient_ylim(style$ylim, heights, intervals$lower, intervals$upper)
      if (!is.null(shape) && is.null(p$display$style$ylim) && is.null(dots$ylim))
        style$ylim <- .np_plot_data_limits(c(0, values$estimate, restricted, intervals$lower, intervals$upper))
      positions <- do.call(graphics::barplot, .np_plot_literal_labels(utils::modifyList(list(height = heights,
        names.arg = grid[[1L]], ylab = label, xlab = "Regressor"),
        style[intersect(names(style), c("col", "border", "main", "sub", "xlab", "ylab", "ylim", "xlim"))])))
      if (!is.null(shape)) {
        graphics::points(positions, restricted, col = "#0072B2", pch = 4L, lwd = 2)
        draw.legend(points = TRUE)
      }
      if (isTRUE(display$corrected_bars) && nrow(intervals)) {
        colors <- .np_plot_all_band_colors()
        scopes <- unique(intervals$band)
        for (scope in scopes) {
          tab <- intervals[intervals$band == scope, , drop = FALSE]
          col <- if (length(scopes) > 1L && scope %in% names(colors)) colors[[scope]] else par("fg")
          draw.error.bars(as.vector(positions)[tab$row_id], tab$lower, tab$upper, col = col)
        }
      } else if (nrow(intervals)) draw.error.bars(as.vector(positions), intervals$lower, intervals$upper)
      next
    }
    if (identical(display$kind, "scatter")) {
      if (renderer != "base") stop("probability-pair replay uses the base renderer", call. = FALSE)
      do.call(graphics::plot, .np_plot_literal_labels(utils::modifyList(list(x = grid[[1L]], y = grid[[2L]],
        xlab = p$variables$label[1L], ylab = p$variables$label[2L], main = label), style)))
      next
    }
    if (identical(display$kind, "surface") && length(varying) == 2L) {
      g <- .np_plot_data_surface(grid, values$estimate, varying, job$map)
      surface <- if (!is.null(shape)) .np_plot_data_surface(grid, restricted, varying, job$map)
      corrected <- if (!is.null(shape) && any(is.finite(values$bias_corrected)))
        .np_plot_data_surface(grid, values$bias_corrected, varying, job$map)
      restricted.corrected <- if (!is.null(corrected.shape)) .np_plot_data_surface(grid, corrected.shape, varying, job$map)
      if (isTRUE(display$view %in% c("contour", "image"))) {
        if (renderer != "base") stop("contour/image replay uses the base renderer", call. = FALSE)
        fun <- if (display$view == "contour") graphics::contour else graphics::image
        do.call(fun, .np_plot_literal_labels(utils::modifyList(list(x = g$x, y = g$y, z = g$z,
          xlab = p$variables$label[varying[1L]], ylab = p$variables$label[varying[2L]], main = label), style)))
        if (!is.null(corrected))
          graphics::contour(corrected$x, corrected$y, corrected$z, add = TRUE, col = "#555555", lty = 3L)
        if (!is.null(surface)) {
          graphics::contour(surface$x, surface$y, surface$z, add = TRUE, col = "#0072B2")
          if (!is.null(restricted.corrected))
            graphics::contour(restricted.corrected$x, restricted.corrected$y, restricted.corrected$z, add=TRUE, col="#A34300")
          draw.legend(surface = TRUE)
        }
        next
      }
      lower <- upper <- list()
      for (bn in unique(intervals$band)) {
        d <- intervals[intervals$band == bn, , drop = FALSE]
        order <- match(values$row_id, d$row_id)
        lower[[bn]] <- .np_plot_data_surface(grid, d$lower[order], varying, job$map)$z
        upper[[bn]] <- .np_plot_data_surface(grid, d$upper[order], varying, job$map)$z
      }
      args <- utils::modifyList(list(x = as.numeric(g$x), y = as.numeric(g$y), z = g$z,
        xlab = p$variables$label[varying[1L]], ylab = p$variables$label[varying[2L]],
        zlab = label, main = label, theta = 0, phi = 20,
        zlim = .np_plot_expand_surface_range(.np_plot_data_limits(
          c(values$estimate, restricted, corrected$z, restricted.corrected$z, intervals$lower, intervals$upper, display$overlay$value)))),
        style[!names(style) %in% c("type", "lty", "lwd")])
      if (identical(x$family, "npcopula") && !is.null(style$zlim)) {
        # Match fresh copula display clipping, leaving all saved numbers intact.
        args$zlim <- .npcopula_validate_zlim(style$zlim)
        args$z <- .npcopula_clip_z_for_display(args$z, args$zlim)
        lower <- .npcopula_clip_z_list_for_display(lower, args$zlim)
        upper <- .npcopula_clip_z_list_for_display(upper, args$zlim)
      }
      all <- length(lower) > 1L
      if (renderer == "rgl") {
        args$draw.extras <- function() {
          if (!is.null(corrected))
            rgl::surface3d(corrected$x, corrected$y, corrected$z, color = "#555555",
                           front = "lines", back = "lines", lit = FALSE)
          if (!is.null(surface)) {
            rgl::surface3d(surface$x, surface$y, surface$z, color = "#0072B2",
                           front = "lines", back = "lines", lit = FALSE)
            if (all && identical(shape.legend, TRUE)) shape.legend <- "bottomright"
            if (!is.null(restricted.corrected))
              rgl::surface3d(restricted.corrected$x, restricted.corrected$y, restricted.corrected$z,
                             color = "#A34300", front = "lines", back = "lines", lit = FALSE)
            draw.legend(surface = TRUE)
          }
          if (!is.null(display$overlay)) do.call(.np_plot_overlay_points_rgl,
            c(list(x1 = as.numeric(display$overlay$grid[[1L]]),
              x2 = as.numeric(display$overlay$grid[[2L]]), y = display$overlay$value), display$points_args))
          if (!is.null(display$rug)) .np_plot_draw_floor_rug_rgl(
            x1 = as.numeric(display$rug[[1L]]), x2 = as.numeric(display$rug[[2L]]), zlim = args$zlim)
          if (length(lower)) .np_plot_error_surfaces_rgl(
            x = args$x, y = args$y, plot.errors.type = if (all) "all" else names(lower),
            plot.errors.method = x$request$errors,
            lerr = lower[[1L]], herr = upper[[1L]],
            lerr.all = if (all) lower else NULL, herr.all = if (all) upper else NULL)
        }
        # Use the renderer's own argument matching for supplied x/y limits.
        # They have no generated defaults here; zlim does, so retain its style origin.
        matched.limits <- match.call(.np_plot_render_surface_rgl,
          as.call(c(list(quote(.np_plot_render_surface_rgl)), args)))
        args$automatic.limits <- .np_plot_rgl_automatic_limits(list(
          xlim = matched.limits[["xlim", exact = TRUE]],
          ylim = matched.limits[["ylim", exact = TRUE]],
          zlim = style[["zlim", exact = TRUE]]))
        widget <- do.call(.np_plot_render_surface_rgl, .np_plot_literal_labels(args))
      } else {
        if (!is.null(native)) {
          if (is.null(args$ticktype)) args$ticktype <- "detailed"
          args$col <- grDevices::adjustcolor(.np_plot_persp_surface_colors(args$z, style$col),
                                             alpha.f = .np_plot_surface_alpha("base"))
          if (is.null(args$border)) args$border <- .np_plot_color("surface_border")
          args$lwd <- .np_plot_lwd("surface_border", if (is.null(style$lwd)) graphics::par("lwd") else style$lwd)
        }
        if (!is.null(surface) || !is.null(corrected))
          mesh <- .np_plot_wireframe_templates_persp(g$x, g$y)
        draw.frame <- function(theta) {
          args$theta <- theta
          mat <- .np_plot_render_surface_base_frame(
            args, range(args$x), range(args$y), args$zlim)
          if (!is.null(corrected))
            .np_plot_draw_wire_surface_persp(mesh, corrected$z, mat, "#555555", lty = 3L)
          if (!is.null(surface)) {
            .np_plot_draw_wire_surface_persp(mesh, surface$z, mat, "#0072B2", lty = 1L)
            if (!is.null(restricted.corrected))
              .np_plot_draw_wire_surface_persp(mesh, restricted.corrected$z, mat, "#A34300", lty = 1L)
            draw.legend(surface = TRUE)
          }
          if (!is.null(display$overlay)) do.call(.np_plot_overlay_points_persp,
            c(list(x1 = as.numeric(display$overlay$grid[[1L]]),
              x2 = as.numeric(display$overlay$grid[[2L]]), y = display$overlay$value,
              persp.mat = mat), display$points_args))
          if (!is.null(display$rug)) .np_plot_draw_floor_rug_persp(
            x1 = as.numeric(display$rug[[1L]]), x2 = as.numeric(display$rug[[2L]]),
            zlim = args$zlim, persp.mat = mat)
          if (length(lower)) .np_plot_draw_error_wireframes_persp(
            x = args$x, y = args$y, persp.mat = mat,
            plot.errors.type = if (all) "all" else names(lower),
            lerr = lower[[1L]], herr = upper[[1L]],
            lerr.all = if (all) lower else NULL, herr.all = if (all) upper else NULL,
            annotation = caption.spec(args, all(vapply(grid[varying], is.numeric, logical(1L))), view == "fixed"))
          if (all && is.null(shape) && !is.null(ordinary.legend))
            .np_plot_draw_all_band_legend(legend = ordinary.legend, x = "topright",
              plot.errors.method = x$request$errors,
              construction = .np_plot_surface_legend_method(caption$construction, view != "fixed"),
              lerr.all = lower, herr.all = upper)
        }
        if (view == "fixed") draw.frame(args$theta) else {
          pace <- .np_plot_rotate_defaults()
          angles <- args$theta + (seq_len(360 %/% pace$dtheta) - 1L) * pace$dtheta
          progress <- .np_plot_rotation_progress_begin(length(angles))
          on.exit(.np_plot_rotation_progress_end(progress), add = TRUE)
          for (i in seq_along(angles)) {
            draw.frame(angles[i])
            progress <- .np_plot_rotation_progress_tick(progress, done = i)
            Sys.sleep(pace$sleep)
          }
        }
      }
      next
    }
    if (renderer != "base") stop("one-dimensional replay uses the base renderer", call. = FALSE)
    column <- if (length(varying)) varying[1L] else 1L
    coord <- grid[[column]]
    # A specific Z-role override wins; otherwise preserve the generic replay
    # xlim override, or the retained Z-role limit when neither is supplied.
    if (identical(p$variables$role[column], "Z")) {
      if ("zlim" %in% names(dots)) style$xlim <- dots$zlim
      else if (is.null(native) && !"xlim" %in% names(dots) &&
               (is.null(shape) || !is.null(style$zlim))) style$xlim <- style$zlim
      if ("zlab" %in% names(dots)) style$xlab <- .np_plot_data_field(dots, "zlab", defaults$xlab)
      else if (is.null(native) && !"xlab" %in% names(dots) &&
               (is.null(shape) || !is.null(style$zlab))) style$xlab <- style$zlab
    }
    categorical <- is.factor(coord) || is.character(coord)
    xpos <- if (categorical) match(as.character(coord), unique(as.character(coord))) else coord
    args <- utils::modifyList(list(x = xpos, y = values$estimate,
      type = if (categorical) "p" else "l", xlab = p$variables$label[column],
      ylab = label, main = label,
      ylim = .np_plot_data_limits(c(values$estimate, values$bias_corrected, intervals$lower, intervals$upper,
        display$overlay$value))),
      style[!names(style) %in% c("theta", "phi", "zlim", "zlab")])
    if (!is.null(display$shape)) {
      if (is.null(style$ylim)) args$ylim <- .np_plot_overlay_range(args$ylim, c(restricted, corrected.shape))
      args$legend <- NULL
    }
    # On shape regression plots keep the observed points behind the fitted curve.
    shape.points <- (!is.null(shape) || (identical(x$family, "npreg") && !is.null(x$diagnostics$shape))) &&
      !is.null(display$overlay)
    frame <- args
    if (shape.points) frame$type <- "n"
    if (categorical) frame$xaxt <- "n"
    iv.levels <- identical(x$family, "npregiv") && isTRUE(display[["iv_factor_levels"]])
    class.score <- identical(x$family, "npconmode") && identical(x$request$errors, "score")
    if ((iv.levels || class.score || count.exact) && is.null(frame$pch)) args$pch <- frame$pch <- .np_plot_pch("factor_estimate")
    caps <- NULL
    if (categorical && nrow(intervals) && length(xpos) %in% 2:3 &&
        !anyNA(coord) && !anyDuplicated(xpos) && is.null(shape) &&
        is.null(x$diagnostics$shape) && !isTRUE(display$boxplot_enabled)) {
      caps <- .np_plot_factor_caps(frame, values$row_id, intervals)
      if (!is.null(caps$xlim)) frame$xlim <- caps$xlim
    }
    ordered.shade <- is.ordered(coord) && !is.null(x$family) &&
      (iv.levels || class.score ||
       x$family %in% c("npreg", "npplreg", "npscoef", "npcdens", "npcdist") ||
       (x$family %in% c("npudens", "npudist") && length(x$panels) == 1L) ||
       (x$family %in% c("npqreg", "nplsqreg") && length(unique(x$targets$tau)) == 1L &&
          (!identical(x$family, "npqreg") || length(x$panels) == 1L))) &&
      is.null(shape) && is.null(x$diagnostics$shape) && !isTRUE(display$boxplot_enabled)
    if ((ordered.shade || (!categorical && !identical(display$interval_style$style[1L], "bar"))) &&
        identical(x$request$center, "bias-corrected") && "simultaneous" %in% intervals$band) {
      d <- intervals[intervals$band == "simultaneous", , drop = FALSE]
      owner <- x$targets$inference_id[match(job$target, x$targets$target_id)]
      meta <- if (length(owner) == 1L && !is.na(owner)) x$inference[[owner]]
      note <- .np_plot_data_correction_note(meta)
      # Some earlier writers recorded only the requested center and scope.
      # Those fields alone cannot identify what varied in the band.
      identified <- any(nzchar(c(note, meta[["construction"]]), keepNA = TRUE), na.rm = TRUE)
      if (identified && (!ordered.shade || .np_plot_ordered_owner(x$family, meta[["construction"]], note, meta)) &&
          !isTRUE(endsWith(as.character(note), "Correction uncertainty is omitted.")) &&
          .np_plot_ribbon_requested(x$request$center, "simultaneous", c(caption$construction, meta[["construction"]]))) {
        ord <- match(values$row_id, d$row_id)
        ord[which(d$status[ord] != "available")] <- NA_integer_
        frame <- .np_plot_ribbon_layer(frame, xpos, d$lower[ord], d$upper[ord], discrete = ordered.shade)
      }
    }
    do.call(graphics::plot, .np_plot_literal_labels(frame))
    if (categorical) graphics::axis(1, at = unique(xpos), labels = unique(as.character(coord)))
    if (!is.null(display$overlay)) {
      fun <- if (categorical) .np_plot_overlay_points_factor else .np_plot_overlay_points_1d
      do.call(fun, c(list(x = display$overlay$grid[[1L]], y = display$overlay$value), display$points_args))
    }
    if (shape.points && !identical(args$type, "n"))
      do.call(graphics::lines, args[intersect(c("x", "y", "type", "lty", "lwd", "col", "pch", "cex", "bg"), names(args))])
    if (!is.null(display$rug) && !categorical) .np_plot_draw_rug_1d(display$rug[[1L]])
    box <- display$boxplots[[job$target]]
    if (categorical && isTRUE(display$boxplot_enabled) && !is.null(box)) {
      graphics::bxp(box, add = TRUE, outline = isTRUE(display$interval_style$boxplot_outliers))
      if (is.null(shape)) next
    }
    if (!iv.levels && !class.score && !count.exact && any(is.finite(values$bias_corrected))) graphics::lines(xpos, values$bias_corrected, lty = 3)
    colors <- .np_plot_all_band_colors()
    for (bn in unique(intervals$band)) {
      col <- if (length(unique(intervals$band)) > 1L && bn %in% names(colors)) colors[[bn]] else "black"
      if (is.null(caps)) {
        d <- intervals[intervals$band == bn, , drop = FALSE]
        ord <- match(values$row_id, d$row_id)
      } else {
        d <- intervals
        ord <- caps$rows[[bn]]$ord
      }
      if (categorical || identical(display$interval_style$style[1L], "bar")) {
        keep <- if (is.null(caps))
          which(is.finite(xpos) & is.finite(d$lower[ord]) & is.finite(d$upper[ord]))
        else caps$rows[[bn]]$keep
        count <- display$interval_style$bar_num
        if (!categorical && length(count) && length(keep) > count)
          keep <- keep[unique(round(seq(1, length(keep), length.out = count)))]
        if (length(keep) && categorical) {
          # Match immediate factor panels, including zero reference contrasts.
          draw.error.bars(xpos[keep], d$lower[ord][keep], d$upper[ord][keep],
                          hbar = TRUE, col = col)
        } else if (length(keep)) graphics::arrows(xpos[keep], d$lower[ord][keep], xpos[keep], d$upper[ord][keep],
          angle = 90, code = 3, length = if (identical(display$interval_style$bar[1L], "I")) .03 else 0, col = col)
      } else if (!is.null(display[["rank_knots"]])) {
        knots <- display$rank_knots
        span <- range(xpos)
        at <- sort(unique(c(span, knots$x[knots$x > span[1L] & knots$x < span[2L]])))
        limits <- .np_udist_rank_limits(knots, at)
        if (length(at) == 1L) {
          graphics::segments(at, limits$lower, at, limits$upper, col = col)
        } else {
          graphics::lines(at, limits$lower, type = "s", col = col, lty = 2)
          graphics::lines(at, limits$upper, type = "S", col = col, lty = 2)
        }
      } else {
        geometry <- .np_plot_interval_geometry(xpos, d$lower[ord], d$upper[ord])
        graphics::lines(geometry$x, geometry$lower, col = col, lty = 2)
        graphics::lines(geometry$x, geometry$upper, col = col, lty = 2)
      }
    }
    if (categorical && is.null(shape) && !identical(args$type, "n") &&
        (nrow(intervals) || !is.null(display$overlay)) && args$type %in% c("p","b","o"))
      do.call(graphics::points, args[intersect(c("x","y","pch","cex","col","bg","lwd"), names(args))])
    if (iv.levels || class.score || count.exact)
      .np_plot_draw_bias_center_1d(xpos, values$bias_corrected, xi.factor = TRUE,
                                   plotOnEstimate = FALSE, draw.legend = FALSE)
    if (nrow(intervals)) {
      .np_plot_draw_variability_annotation(caption.spec(args, !categorical))
      if (is.null(shape) && !is.null(ordinary.legend)) {
        if (iv.levels)
          .np_iv_factor_legend(ordinary.legend, style, intervals, x$request, caption$construction, .np_plot_ribbon_fill(frame))
        else if (class.score || count.exact) {
          target <- if (count.exact) {
            if (identical(x$request[["contrast"]], "adjacent")) "adjacent difference" else
              switch(x$family, npudens = "mass", npcdens = "conditional mass",
                     npudist = "marginal CDF", "CDF")
          } else if (isTRUE(x$request$gradients)) "adjacent difference" else "class probability"
          .np_ordered_count_legend(ordinary.legend, style, intervals, .np_plot_ribbon_fill(frame), target, x$request$errors)
        }
        else if (length(unique(intervals$band)) > 1L)
          .np_plot_draw_all_band_legend(legend = ordinary.legend, x = "topleft",
            lty = .np_plot_lty("interval"), plot.errors.method = x$request$errors,
            construction = caption$construction, ribbon = .np_plot_ribbon_fill(frame),
            drawn = tapply(is.finite(intervals$lower) & is.finite(intervals$upper), intervals$band, any))
        else if (any(is.finite(values$bias_corrected)))
          .np_plot_draw_bias_center_legend(legend = ordinary.legend, estimate.col = style$col,
            estimate.lty = style$lty, estimate.lwd = style$lwd, factor.panel = categorical,
            ribbon = .np_plot_ribbon_fill(frame), ribbon.col = col)
        else .np_plot_single_band_key(ordinary.legend, .np_plot_ribbon_fill(frame), col = col)
      }
    }
    if (!is.null(display$shape)) {
      if (length(unique(intervals$band)) > 1L)
        .np_plot_draw_all_band_legend(legend = shape.legend, x = "topleft", lty = .np_plot_lty("interval"),
          plot.errors.method = x$request$errors, construction = display$shape$construction,
          ribbon = .np_plot_ribbon_fill(frame),
          drawn = tapply(is.finite(intervals$lower) & is.finite(intervals$upper), intervals$band, any))
      else .np_plot_single_band_key(shape.legend, .np_plot_ribbon_fill(frame), col = "black")
      if (categorical || length(xpos) == 1L)
        graphics::points(xpos, restricted, col = "#0072B2", pch = 4L, lwd = 2)
      else graphics::lines(xpos, restricted, col = "#0072B2", lty = 4L, lwd = 2)
      if (!is.null(corrected.shape)) {
        if (length(xpos) == 1L) graphics::points(xpos, corrected.shape, col = "#A34300", pch = 16L)
        else graphics::lines(xpos, corrected.shape, col = "#A34300", lty = 1L, lwd = 2)
      }
      draw.legend(points = categorical || length(xpos) == 1L)
    }
  }
  if (renderer == "rgl") widget else invisible(NULL)
}
