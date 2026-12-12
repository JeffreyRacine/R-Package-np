# Preserve coordinate and endpoint alignment across missing interval rows.
.np_plot_interval_geometry <- function(ex, ely, ehy) {
  n <- min(length(ex), length(ely), length(ehy))
  idx <- seq_len(n)
  x <- as.double(ex[idx])
  lower <- as.double(ely[idx])
  upper <- as.double(ehy[idx])
  finite <- is.finite(x) & is.finite(lower) & is.finite(upper)
  # Keep the declared row positions: NA separates finite line runs.
  x[!finite] <- lower[!finite] <- upper[!finite] <- NA_real_
  list(x = x, lower = lower, upper = upper, finite = finite)
}

.np_plot_error_vectors_with_gaps <- function(x, estimate, err,
                                             plotOnEstimate = TRUE) {
  bounds <- .np_plot_error_bounds(estimate, err, plotOnEstimate)
  .np_plot_interval_geometry(x, bounds$lower, bounds$upper)
}

.np_plot_draw_errors_with_gaps <- function(ex, ely, ehy,
                                           plot.errors.style,
                                           plot.errors.bar,
                                           plot.errors.bar.num,
                                           lty,
                                           col = par("col"),
                                           annotation = NULL) {
  if (plot.errors.style == "bar")
    return(draw.errors(ex, ely, ehy, plot.errors.style, plot.errors.bar,
                       plot.errors.bar.num, lty, col, annotation))
  geometry <- .np_plot_interval_geometry(ex, ely, ehy)
  if (!any(geometry$finite))
    return(invisible(NULL))
  if (plot.errors.style == "band")
    draw.error.bands(ex = geometry$x, ely = geometry$lower,
                     ehy = geometry$upper, lty = lty, col = col)
  .np_plot_draw_variability_annotation(annotation)
}

.np_plot_draw_all_errors_with_gaps <- function(ex, center, all.err,
                                               plot.errors.style = "band",
                                               plot.errors.bar = "|",
                                               plot.errors.bar.num = min(length(ex), 25),
                                               lty = .np_plot_lty("interval"),
                                               add.legend = TRUE,
                                               legend.loc = "topleft",
                                               legend = TRUE,
                                               xi.factor = FALSE,
                                               plot.errors.method,
                                               annotation = NULL,
                                               construction = NULL, ribbon = NULL) {
  if (is.null(all.err)) return(invisible(NULL))
  if (xi.factor) {
    plot.errors.style <- "bar"
    plot.errors.bar <- "I"
  }
  draw_one <- function(err, col) {
    if (is.null(err)) return(invisible(FALSE))
    panel.center <- .np_plot_range_center(center, list(err))
    lower <- panel.center - err[, 1L]
    upper <- panel.center + err[, 2L]
    geometry <- .np_plot_interval_geometry(ex, lower, upper)
    if (!any(geometry$finite)) return(invisible(FALSE))
    .np_plot_draw_errors_with_gaps(
      ex = geometry$x, ely = geometry$lower, ehy = geometry$upper,
      plot.errors.style = plot.errors.style,
      plot.errors.bar = plot.errors.bar,
      plot.errors.bar.num = plot.errors.bar.num, lty = lty, col = col)
    invisible(TRUE)
  }
  band.cols <- .np_plot_all_band_colors()
  drawn <- c(
    pointwise = draw_one(all.err$pointwise, band.cols[["pointwise"]]),
    simultaneous = draw_one(all.err$simultaneous, band.cols[["simultaneous"]]),
    bonferroni = draw_one(all.err$bonferroni, band.cols[["bonferroni"]])
  )
  if (add.legend)
    .np_plot_draw_all_band_legend(
      legend = legend, x = legend.loc, lty = .np_plot_lty("interval"),
      lwd = .np_plot_lwd("band_all_1d"),
      plot.errors.method = plot.errors.method, drawn = drawn,
      construction = construction, ribbon = ribbon)
  if (any(drawn))
    .np_plot_draw_variability_annotation(annotation)
  invisible(NULL)
}

# The fill is a panel background. All foreground primitives keep their native
# arguments and order, including the original fit and the corrected reference.
.np_plot_ribbon_requested <- function(center, band, construction = NULL) {
  identical(center, "bias-corrected") && isTRUE(band %in% c("simultaneous", "all")) &&
    !any(construction %in% c("ordinary-spread", "ordinary-bootstrap-sd", "legacy"))
}

.np_plot_simultaneous_polygon <- function(x, lower, upper, fill, key = NULL) {
  valid <- is.finite(x) & is.finite(lower) & is.finite(upper) & lower <= upper
  if (graphics::par("xlog")) valid <- valid & x > 0
  if (graphics::par("ylog")) valid <- valid & lower > 0
  idx <- which(valid)
  if (length(idx) < 2L) return(invisible(NULL))
  runs <- split(idx, cumsum(c(TRUE, diff(idx) != 1L)))
  for (i in runs) {
    if (length(i) < 2L || all(x[i] == x[i[1L]])) next
    if (!is.null(key) && any(lower[i] < upper[i])) key$fill <- fill
    dx <- diff(x[i])
    if (any(dx < 0) && any(dx > 0)) {
      # A saved sample-order line can double back. Fill its consecutive
      # segments individually so the polygon cannot self-intersect.
      left <- i[-length(i)]
      right <- i[-1L]
      xx <- rbind(x[left], x[right], x[right], x[left], NA_real_)
      yy <- rbind(lower[left], lower[right], upper[right], upper[left], NA_real_)
      graphics::polygon(as.vector(xx), as.vector(yy), col = fill, border = NA, xpd = FALSE)
    } else {
      graphics::polygon(c(x[i], rev(x[i])), c(lower[i], rev(upper[i])),
                        col = fill, border = NA, xpd = FALSE)
    }
  }
  invisible(NULL)
}

# Only published constructions with a verified ordered target may use the key.
.np_plot_ordered_owner <- function(family, construction, note = NULL, meta = NULL) {
  if (identical(family, "npconmode"))
    return(identical(meta[["errors"]], "score") && isTRUE(construction %in% c("Wilson score", "Newcombe score difference")))
  if (family %in% c("npcdist", "npudens", "npcdens", "npudist") && identical(meta[["errors"]], "exact-binomial"))
    return(identical(construction, "Probability-ordered binomial inversion") ||
           (family %in% c("npcdens", "npcdist") && identical(construction, "Projected exact binomial") &&
            is.data.frame(meta[["transitions"]])))
  if (family %in% c("npcdens", "npcdist"))
    return(identical(meta[["correction"]], "pairs-score") &&
           identical(note, "The pairs calculation includes the correction at fixed tuning."))
  if (identical(family, "nplsqreg") && !identical(meta[["calibration"]], "smoothing-envelope")) return(FALSE)
  if (identical(family, "npqreg") && !identical(meta[["target"]], "conditional quantile categorical effect")) return(FALSE)
  expected <- switch(family, npregiv = if (identical(meta[["resampling_law"]], "inid") &&
                                                identical(construction, "Fuller(1) categorical IV"))
                       "Fuller(1) categorical IV" else "Saturated categorical IV moments",
                     npreg = "iterated", npudens = "density-joint-scale-envelope-S-v1",
                     npudist = "cdf-absolute-process-v1",
                     nplsqreg = "location-scale-fitted-shift", npqreg = "conditional-quantile-slope-pairs",
                     npplreg = "within-stratum polynomial pilot with a common profiled slope",
                     npscoef = "within-stratum polynomial pilot for the varying-coefficient model", NULL)
  !is.null(expected) && identical(expected, construction)
}

.np_plot_ordered_rectangles <- function(x, lower, upper, fill, key) {
  valid <- is.finite(x) & is.finite(lower) & is.finite(upper) & lower < upper
  if (graphics::par("xlog")) valid <- valid & x > 0
  if (graphics::par("ylog")) valid <- valid & lower > 0
  if (!any(valid)) return(invisible(NULL))
  # Measure separation on the device, as for the existing error-bar caps.
  xp <- graphics::grconvertX(x[valid], from = "user", to = "inches")
  sites <- sort(unique(xp))
  spacing <- if (length(sites) > 1L) min(min(diff(sites)), diff(range(sites))/length(sites))
             else graphics::par("pin")[[1L]]/2
  half <- 0.15 * spacing
  left <- graphics::grconvertX(xp-half, from = "inches", to = "user")
  right <- graphics::grconvertX(xp+half, from = "inches", to = "user")
  graphics::rect(left, lower[valid], right, upper[valid], col = fill, border = NA, xpd = FALSE)
  key$fill <- fill
  invisible(NULL)
}

.np_plot_ribbon_layer <- function(args, x, lower, upper, discrete = FALSE) {
  if (!length(x) || length(x) != length(lower) || length(x) != length(upper))
    return(args)
  fill <- .np_plot_color("simultaneous_fill")
  if (!isTRUE(grDevices::dev.capabilities("semiTransparency")[[1L]])) {
    # An opaque device cannot composite over ink already on the page.
    if (isTRUE(graphics::par("new"))) return(args)
    bg <- grDevices::col2rgb(graphics::par("bg"), alpha = TRUE)[, 1L]
    if (bg[4L] == 0L) bg[1:3] <- 255
    rgba <- grDevices::col2rgb(fill, alpha = TRUE)[, 1L]
    mix <- round(bg[1:3] + (rgba[1:3] - bg[1:3]) * rgba[4L] / 255)
    fill <- grDevices::rgb(mix[1L], mix[2L], mix[3L], maxColorValue = 255)
  }
  # plot.default evaluates panel.first after plot.window and before plot.xy.
  # Shared only by layers and legends in this panel. Empty runs leave the key blank.
  key <- attr(args, "ribbon.key", exact = TRUE)
  if (is.null(key)) key <- new.env(parent = emptyenv())
  attr(args, "ribbon.key") <- key
  draw <- if (discrete) .np_plot_ordered_rectangles else .np_plot_simultaneous_polygon
  layer <- as.call(list(draw, as.double(x),
                        as.double(lower), as.double(upper), fill, key))
  prior <- args[["panel.first"]]
  args$panel.first <- if (is.null(prior)) layer else as.call(list(as.name("{"), layer, prior))
  args
}

.np_plot_width_ribbon <- function(args, x, center, err, all.err, band, discrete = FALSE) {
  width <- if (identical(band, "all")) all.err[["simultaneous"]] else err
  if (!is.matrix(width) || ncol(width) < 2L) return(args)
  center <- .np_plot_range_center(center, list(width))
  i <- seq_along(center)
  args <- .np_plot_ribbon_layer(args, x[i], center - width[, 1L], center + width[, 2L], discrete)
  # The factor wrapper gathers ... before plot.window exists. Pass the layer
  # as data until the actual plot.default call can evaluate panel.first.
  if (discrete && !is.null(attr(args, "ribbon.key", exact = TRUE))) {
    args$.np.background <- list(args$panel.first)
    args$panel.first <- NULL
  }
  args
}

.np_plot_ribbon_fill <- function(args) attr(args, "ribbon.key", exact = TRUE)$fill

# Draw the native legend once and use its layout for the shaded line key.
.np_plot_keyed_legend <- function(args, key, fill) {
  if (is.null(args)) return(invisible(NULL))
  n <- length(args$legend)
  if (is.null(fill) || length(key) != 1L || is.na(key) || key < 1L || key > n ||
      identical(args$plot, FALSE) || !is.null(args$fill) || !is.null(args$density) ||
      (!is.null(args$pch) && !is.na(rep_len(args$pch, n)[key])))
    return(invisible(do.call(graphics::legend, args)))

  at.key <- function(value, default) {
    if (is.null(value)) default else rep_len(value, n)[key]
  }
  lty <- at.key(args$lty, 1L)
  lwd <- at.key(args$lwd, graphics::par("lwd"))
  if (is.na(lty) || lty %in% c("blank", "0") || is.na(lwd) || lwd <= 0)
    return(invisible(do.call(graphics::legend, args)))

  # Let legend lay out and paint every item, reserving the simultaneous line.
  lines <- if (is.null(args$lty)) rep(1L, n) else rep_len(args$lty, n)
  lines[key] <- if (is.character(lines)) "blank" else 0L
  args$lty <- lines
  if (is.null(args$lwd)) args$lwd <- lwd
  box <- do.call(graphics::legend, args)

  # Base legend measures the line and its gap from the returned text anchor
  # in character widths, including on reversed or logarithmic axes.
  size <- at.key(args$cex, 1) * graphics::par("cex")
  char.width <- size * graphics::xinch(graphics::par("cin")[1L], warn.log = FALSE)
  right <- box$text$x[key] - at.key(args$x.intersp, 1) * char.width
  x <- c(right - at.key(args$seg.len, 2) * char.width, right)
  y <- box$text$y[key]
  if (graphics::par("xlog")) x <- 10^x
  if (graphics::par("ylog")) y <- 10^y
  xpd <- if (is.null(args$xpd)) graphics::par("xpd") else args$xpd
  graphics::segments(x[1L], y, x[2L], y, col = fill, lty = 1L, lend = "butt",
                     lwd = max(1, 0.65 * graphics::par("ps") * size), xpd = xpd)
  graphics::segments(x[1L], y, x[2L], y, col = at.key(args$col, graphics::par("col")),
                     lty = lty, lwd = lwd, xpd = xpd)
  invisible(box)
}

.np_plot_single_band_key <- function(legend, fill, col = graphics::par("col"),
                                     lty = .np_plot_lty("interval"), lwd = graphics::par("lwd")) {
  if (is.null(fill)) return(invisible(NULL))
  if (is.list(legend) && "center" %in% names(legend) && !("bands" %in% names(legend)))
    legend <- TRUE
  args <- .np_plot_legend_args(list(x = "topleft", legend = "Simultaneous",
    col = col, lty = lty, lwd = lwd, bty = "n", cex = .np_plot_cex("legend")),
    legend = .np_plot_legend_role(legend, "bands"))
  .np_plot_keyed_legend(args, 1L, fill)
}
