# Use the normal IV reader for stored curves. A categorical first difference
# carries its actual endpoint labels, including the first ordered edge.
.np_iv_saved_slice <- function(spec) {
  out <- .np_plot_data_from_iv(spec, spec$variable)
  if (isTRUE(spec[["exogenous"]])) out$panels[[1L]]$variables$role <- "X"
  if (!is.null(spec[["contrast"]])) {
    out$targets$quantity <- "contrast"
    out$targets$label <- "First difference of the regularized IV fit"
    out$targets$order <- NA_integer_
    out$request$contrast <- if (is.ordered(spec$curve.args$x)) "adjacent" else "reference"
  }
  out
}

.np_iv_effect_display <- function(spec, graphics) {
  defaults <- list(xlab=spec$variable, ylab=spec$curve.args$ylab, main="")
  style <- utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")])
  if (!"zlab" %in% names(graphics)) style$zlab <- style$xlab
  if (!"zlim" %in% names(graphics)) style$zlim <- style$xlim
  list(kind="curve", columns=1L, iv_factor_levels=TRUE, graphics=style, contrast=spec$contrast,
       graphics_defaults=defaults, legend=if ("legend" %in% names(graphics)) graphics$legend else TRUE)
}

# The bottom ordered level repeats the first edge. The nominal reference is
# an exact zero. Neither row adds a comparison to the simultaneous family.
.np_iv_effect_family <- function(spec) {
  at <- spec$curve.args$x
  if (anyNA(at) || !identical(as.integer(at), seq_along(levels(at))))
    stop("IV contrast grids must preserve the fitted ordering of the levels", call.=FALSE)
  index <- seq_along(at)[-1L]
  if (!length(index))
    stop("An IV comparison family requires two observed levels", call.=FALSE)
  sites <- spec$sites
  points <- .np_iv_plot_columns(sites$z, sites$x)
  i <- order(points[[sites$variable]])[index]
  list(points=points[i,,drop=FALSE], partial=sites$partial,
       index=index, repeat.first=is.ordered(at))
}

.np_iv_effect_expand <- function(result, family) {
  first <- if (family$repeat.first) 1L else 0L
  result$se <- c(first*result$se[1L], result$se)
  result$bands <- lapply(result$bands, function(b) rbind(first*b[1L,,drop=FALSE], b))
  result
}

.np_iv_effect_grid <- function(spec, calc, n, req, draws, seed) {
  family <- .np_iv_effect_family(spec)
  at <- spec$curve.args$x
  panel <- function(i) {
    ans <- calc(family$points[i,,drop=FALSE], family$partial)
    if (!.np_iv_if_match(ans$value, spec$curve.args$y[family$index[i]]))
      stop("The case scores could not reproduce the plotted IV contrast", call.=FALSE)
    ans
  }
  if (length(family$index)==1L) {
    # All scopes reduce to the marginal interval for a single comparison.
    grid <- .np_iv_grid_limits(at[-1L], n, panel, req$alpha, "pointwise", draws, seed)
    scopes <- if (req$band=="all") c("pointwise","simultaneous","bonferroni") else req$band
    grid$limits$bands <- setNames(rep(grid$limits$bands,length(scopes)),scopes)
    grid$limits$settings$critical <- stats::qnorm(req$alpha/2,lower.tail=FALSE)
  } else {
    grid <- .np_iv_grid_limits(at[-1L], n, panel, req$alpha, req$band, draws, seed)
  }
  grid$limits <- .np_iv_effect_expand(grid$limits,family)
  grid$distinct <- c(FALSE, grid$distinct)
  grid$lookup <- seq_along(at)
  grid$value <- c(if (family$repeat.first) grid$value[1L] else 0, grid$value)
  if (!.np_iv_if_match(grid$value,spec$curve.args$y))
    stop("Inconsistent IV first difference at the reference level",call.=FALSE)
  grid
}
