# The solver uses ranks for ordering. Kernel evaluations always receive the
# original ordered factor, including the levels retained by the fitted model.
.np_shape_ordinal <- function(x) {
  if (!is.ordered(x)) return(NULL)
  levels(x)
}

.np_shape_ranks <- function(x, ordinal) {
  if (is.null(ordinal)) return(.np_shape_coordinates(x))
  if (!(is.factor(x) || is.character(x)) || !is.null(dim(x)) || !length(x))
    stop("supply fitted ordered level labels for the shape grid", call. = FALSE)
  ranks <- match(as.character(x), ordinal)
  if (anyNA(ranks)) stop("unknown fitted ordered level in shape coordinates", call. = FALSE)
  as.double(ranks)
}

.np_shape_labels <- function(x, ordinal) {
  if (is.null(ordinal)) return(x)
  if (is.factor(x) || is.character(x)) x <- .np_shape_ranks(x, ordinal)
  .np_factor_with_levels(ordinal[x], levels = ordinal, ordered = TRUE)
}

.np_shape_ordinal_constraints <- function(shapes, ordinal) {
  if (!is.null(ordinal) && any(shapes %in% c("convex", "concave", "log-concave")))
    stop("curvature requires quantitative spacing between levels of the shape coordinate", call. = FALSE)
}

# Public bound functions receive the same labels as grid and prediction.
.np_shape_label_bound <- function(bound, ordinal) {
  if (is.null(ordinal)) return(bound)
  if (is.list(bound)) return(lapply(bound, .np_shape_label_bound, ordinal = ordinal))
  if (is.function(bound)) {
    force(bound)
    force(ordinal)
    return(function(x) bound(.np_shape_labels(x, ordinal)))
  }
  bound
}

.np_shape_effect <- function(x, values, ordinal) {
  if (is.factor(x) || is.character(x)) x <- .np_shape_ranks(x, ordinal)
  result <- rep(NA_real_, length(x))
  take <- which(x > 1L)
  if (length(take)) {
    at <- unique(c(x[take], x[take] - 1L))
    level <- values(at)
    result[take] <- level[match(x[take], at)] - level[match(x[take] - 1L, at)]
  }
  result
}
