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

.np_plot_ribbon_layer <- function(args, x, lower, upper) {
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
  layer <- as.call(list(.np_plot_simultaneous_polygon, as.double(x),
                        as.double(lower), as.double(upper), fill, key))
  prior <- args[["panel.first"]]
  args$panel.first <- if (is.null(prior)) layer else as.call(list(as.name("{"), layer, prior))
  args
}

.np_plot_width_ribbon <- function(args, x, center, err, all.err, band) {
  width <- if (identical(band, "all")) all.err[["simultaneous"]] else err
  if (!is.matrix(width) || ncol(width) < 2L) return(args)
  center <- .np_plot_range_center(center, list(width))
  i <- seq_along(center)
  .np_plot_ribbon_layer(args, x[i], center - width[, 1L], center + width[, 2L])
}

.np_plot_ribbon_fill <- function(args) attr(args, "ribbon.key", exact = TRUE)$fill

# Let base legend lay out both strokes, including on log axes and in columns.
# The first pass paints the box and the broad sample. The second paints the
# original line samples, symbols and text at exactly the same positions.
.np_plot_keyed_legend <- function(args, key, fill) {
  if (is.null(args)) return(invisible(NULL))
  n <- length(args$legend)
  if (is.null(fill) || length(key) != 1L || is.na(key) || key < 1L || key > n ||
      identical(args$plot, FALSE) || !is.null(args$fill) || !is.null(args$density) ||
      !is.null(args$pch))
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
  args <- .np_plot_legend_args(list(x = "topleft", legend = "Simultaneous",
    col = col, lty = lty, lwd = lwd, bty = "n", cex = .np_plot_cex("legend")),
    legend = .np_plot_legend_role(legend, "bands"))
  .np_plot_keyed_legend(args, 1L, fill)
}
