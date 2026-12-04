# Intersect limits for a population level. Report empty sets explicitly.
# Keep marginal events separate, including repeated observations at the same y.
.np_population_limits <- function(lower, upper, cdf, family, joint,
                                  response = NULL, conditioning = NULL) {
  n <- length(lower)
  if (!n || length(upper) != n || length(family) != n ||
      anyNA(family) || anyNA(lower) || anyNA(upper) || any(lower > upper))
    stop("population limits require complete ordered input bounds and family IDs", call. = FALSE)
  lo <- pmax(lower, 0)
  hi <- if (cdf) pmin(upper, 1) else upper
  if (cdf && joint) {
    if (!is.numeric(response) || length(response) != n || any(!is.finite(response)) ||
        (!is.null(conditioning) && (length(conditioning) != n || anyNA(conditioning))))
      stop("CDF order requires finite response coordinates and complete conditioning values", call. = FALSE)
    # Group by exact matches. Do not convert numeric coordinates to strings.
    g <- match(family, unique(family))
    if (!is.null(conditioning)) {
      x <- match(conditioning, unique(conditioning))
      i <- order(g, x)
      g[i] <- cumsum(c(TRUE, diff(g[i]) != 0L | diff(x[i]) != 0L))
    }
    for (i in split(seq_len(n), g)) {
      if (length(i) < 2L) next
      i <- i[order(response[i])]
      y <- response[i]
      last <- !duplicated(y, fromLast = TRUE)
      first <- !duplicated(y)
      id <- cumsum(first)
      lo[i] <- cummax(lo[i])[last][id]
      hi[i] <- rev(cummin(rev(hi[i])))[first][id]
    }
  }
  empty <- lo > hi | lo == Inf | hi == -Inf
  if (joint && any(empty)) empty <- family %in% family[empty]
  lo[empty] <- hi[empty] <- NA_real_
  data.frame(restricted_lower = lo, restricted_upper = hi, empty_set = empty)
}

# Opt-in extraction. Do not alter stored plots, fitted values, family
# membership or the shape projection requested by a caller.
np_plot_bounds <- function(x, panel = NULL, band = NULL, population = FALSE) {
  if (!identical(population, TRUE))
    stop("set population = TRUE only for an underlying population density or distribution", call. = FALSE)
  if (!inherits(x, "np_plot_data"))
    stop("x must be saved plot data", call. = FALSE)
  z <- as.data.frame(x, panel = panel, band = band)
  id <- .np_plot_data_select(panel, names(x$panels), "panel")
  p <- x$panels[[id]]
  v <- p$variables
  quantity <- c(npudens = "density", npudist = "cdf",
                npcdens = "conditional_density", npcdist = "conditional_cdf")[x$family]
  target <- x$targets$quantity[match(unique(z$target_id), x$targets$target_id)]
  if (length(quantity) != 1L || is.na(quantity) || !identical(target, unname(quantity)) ||
      !identical(x$request$gradients, FALSE) || !is.null(p$display$shape) ||
      !all(c("lower","upper","family_id","band","interval_status") %in% names(z)) ||
      !all(z$interval_status == "available"))
    stop("requires ordinary population density or distribution level intervals", call. = FALSE)
  scope <- unique(z$band)
  if (length(scope) != 1L || !scope %in% c("pointwise","pmzsd","simultaneous","bonferroni"))
    stop("unrecognized interval scope", call. = FALSE)
  conditional <- x$family %in% c("npcdens","npcdist")
  cdf <- x$family %in% c("npudist","npcdist")
  joint <- scope %in% c("simultaneous","bonferroni")
  if (joint) {
    groups <- split(z$row_id, z$family_id, drop = TRUE)
    for (key in names(groups)) {
      rows <- groups[[key]]
      members <- x$coverage_families[[key]]$members
      if (anyDuplicated(rows) || anyNA(rows) || !is.data.frame(members) || nrow(members) != length(rows) ||
          !all(c("panel_id","row_id","target_id") %in% names(members)) ||
          anyNA(members[c("panel_id","row_id","target_id")]) ||
          !all(members$panel_id == id) || !all(members$target_id == unique(z$target_id)) ||
          !setequal(members$row_id, rows))
        stop("requires complete within-panel coverage families", call. = FALSE)
    }
  }
  y <- given <- NULL
  if (cdf && joint) {
    if (!identical(as.character(v$role), if (conditional) c("X","Y") else "X"))
      stop("joint CDF ordering requires one response and at most one predictor", call. = FALSE)
    y <- z[[v$coordinate[nrow(v)]]]
    if (conditional) given <- z[[v$coordinate[1L]]]
  }
  cbind(z, .np_population_limits(z$lower, z$upper, cdf, z$family_id, joint, y, given))
}
