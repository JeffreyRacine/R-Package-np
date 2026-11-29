# Post-fit restrictions on a scalar target. Rows in the optimization problem
# address retained observations; rows in the certificate address distinct nodes.
shape.constrain <- function(object, constraint = NULL, lower = NULL, upper = NULL,
                            at = c("sample+grid", "sample", "grid"), grid = NULL,
                            ngrid = NULL, target = NULL, ...) UseMethod("shape.constrain")

shape.constrain.default <- function(object, ...)
  stop("shape.constrain requires a supported fitted estimator", call. = FALSE)

.np_shape_names <- function(x) {
  aliases <- c(nondecreasing = "nondecreasing", isotonic = "nondecreasing",
    "monotonic increasing" = "nondecreasing", "mono.incr" = "nondecreasing",
    nonincreasing = "nonincreasing", antitonic = "nonincreasing",
    "monotonic decreasing" = "nonincreasing", "mono.decr" = "nonincreasing",
    convex = "convex", concave = "concave")
  if (is.null(x)) return(character())
  if (!is.character(x) || anyNA(match(x, names(aliases))))
    stop("unknown constraint; see ?shape.constrain for the supported names", call. = FALSE)
  unique(unname(aliases[x]))
}

.np_shape_coordinates <- function(x) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)))
    stop("grid must be a nonempty vector of finite scalar coordinates", call. = FALSE)
  as.double(x)
}

.np_shape_bounds <- function(spec, parts, side) {
  by.part <- is.list(spec)
  if (by.part && (is.null(names(spec)) || anyDuplicated(names(spec)) ||
                  !all(names(spec) %in% names(parts))))
    stop("bound lists must name the applicable sample or grid", call. = FALSE)
  if (!by.part && length(parts) > 1L && is.numeric(spec) && length(spec) > 1L)
    stop("name sample and grid vector bounds separately", call. = FALSE)
  lapply(names(parts), function(part) {
    x <- parts[[part]]
    b <- if (by.part) spec[[part]] else spec
    kind <- if (is.null(b)) "absent" else if (is.function(b)) "function" else
      if (length(b) == 1L) "scalar" else "vector"
    value <- switch(kind, absent = if (side == "lower") -Inf else Inf,
                    "function" = b(x), b)
    if (!is.numeric(value) || !is.null(dim(value)) || !length(value) ||
        !(length(value) %in% c(1L, length(x))) || anyNA(value) ||
        any(value == if (side == "lower") Inf else -Inf))
      stop(sprintf("invalid %s bound on %s coordinates", side, part), call. = FALSE)
    list(part = part, kind = kind, x = x, value = rep_len(as.double(value), length(x)))
  })
}

.np_shape_envelope <- function(parts, records) {
  x <- sort(unique(unlist(parts, use.names = FALSE)))
  aggregate.side <- function(group, lower) {
    vals <- rep(if (lower) -Inf else Inf, length(x))
    for (r in group) {
      idx <- match(r$x, x)
      if (anyDuplicated(idx)) {
        reduced <- tapply(r$value, idx, if (lower) max else min)
        idx <- as.integer(names(reduced))
        v <- as.double(reduced)
      } else v <- r$value
      vals[idx] <- if (lower) pmax(vals[idx], v) else pmin(vals[idx], v)
    }
    vals
  }
  lo <- aggregate.side(records$lower, TRUE)
  hi <- aggregate.side(records$upper, FALSE)
  bad <- which(lo > hi)
  if (length(bad)) stop(sprintf("incompatible lower and upper bounds at %.16g", x[bad[1L]]), call. = FALSE)
  data.frame(x = x, lower = lo, upper = hi)
}

# Keep diagnostics in the units of the requested levels or adjacent slopes.
.np_shape_slacks <- function(values, env, constraint) {
  out <- list()
  add <- function(type, slack, x, scale) {
    if (length(slack)) out[[type]] <<- data.frame(type = type, x = x, slack = slack,
      tolerance = 1e-8 * pmax(1, scale))
  }
  for (side in c("lower", "upper")) {
    ii <- which(is.finite(env[[side]]))
    gap <- values[ii] - env[[side]][ii]
    add(side, if (side == "lower") gap else -gap, env$x[ii],
        pmax(abs(values[ii]), abs(env[[side]][ii])))
  }
  for (shape in constraint) {
    v <- values
    curvature <- shape %in% c("convex", "concave")
    if (curvature) v <- diff(v) / diff(env$x)
    rhs <- seq_along(v)[-1L]
    gap <- diff(v)
    add(shape, if (shape %in% c("convex", "nondecreasing")) gap else -gap,
        env$x[rhs], pmax(abs(v[rhs]), abs(v[rhs - 1L])))
  }
  if (!length(out)) return(data.frame(type = character(), x = numeric(),
                                       slack = numeric(), tolerance = numeric()))
  do.call(rbind, unname(out))
}

.np_shape_solve <- function(A, env, constraint, density) {
  n <- ncol(A)
  eq <- list(matrix(1, 1L, n)); be <- list(n)
  ge <- bg <- list()
  add <- function(mat, b, equality = FALSE) {
    if (!nrow(mat)) return()
    if (equality) {
      eq[[length(eq) + 1L]] <<- mat
      be[[length(be) + 1L]] <<- b
    } else {
      ge[[length(ge) + 1L]] <<- mat
      bg[[length(bg) + 1L]] <<- b
    }
  }
  fixed <- env$lower == env$upper
  for (side in c("lower", "upper")) {
    sign <- if (side == "lower") 1 else -1
    i <- is.finite(env[[side]]) & !fixed
    add(sign * A[i,,drop = FALSE], sign * env[[side]][i])
  }
  add(A[fixed,,drop = FALSE], env$lower[fixed], TRUE)
  for (pair in list(c("nondecreasing", "nonincreasing"), c("convex", "concave"))) {
    take <- pair %in% constraint
    if (!any(take)) next
    D <- diff(A)
    if (pair[1L] == "convex") D <- diff(D / diff(env$x))
    add(if (take[1L]) D else -D, numeric(nrow(D)), all(take))
  }
  if (density) add(diag(n), numeric(n))
  E <- do.call(rbind, eq)
  M <- if (length(ge)) rbind(E, do.call(rbind, ge)) else E
  rhs <- c(unlist(be), unlist(bg)) - rowSums(M)
  norm <- sqrt(rowSums(M^2))
  equal <- seq_along(norm) <= nrow(E)
  zero <- norm == 0
  if (any(zero & ifelse(equal, abs(rhs) > 1e-12, rhs > 1e-12)))
    stop("constraint has a zero response operator and an incompatible bound", call. = FALSE)
  M <- M[!zero,,drop = FALSE] / norm[!zero]
  rhs <- rhs[!zero] / norm[!zero]
  neq <- sum(equal[!zero])
  decomp <- qr(t(M[seq_len(neq),,drop = FALSE]), tol = 1e-12)
  basis <- decomp$pivot[seq_len(decomp$rank)]
  keep <- c(basis, which(seq_len(nrow(M)) > neq))
  result <- tryCatch(quadprog::solve.QP(diag(n), numeric(n),
    t(M[keep,,drop = FALSE]), rhs[keep], meq = length(basis), factorized = TRUE),
    error = function(e) stop("could not certify a solution to the shape constraints: ",
                             conditionMessage(e), call. = FALSE))
  1 + result$solution
}

.np_shape_certify <- function(level, env, shapes) {
  bad <- which(!is.finite(level))
  if (length(bad)) stop(sprintf("undefined target at %.16g; narrow the grid or refit",
                                env$x[bad[1L]]), call. = FALSE)
  .np_shape_slacks(level, env, shapes)
}

.np_shape_fit <- function(object, state, parts, bounds, initial = NULL) {
  env <- .np_shape_envelope(parts, bounds)
  shape <- state$constraint
  if ((any(shape %in% c("nondecreasing", "nonincreasing")) && nrow(env) < 2L) ||
      (any(shape %in% c("convex", "concave")) && nrow(env) < 3L))
    stop("too few distinct coordinates for the requested shape", call. = FALSE)
  n <- length(state$sample); m <- nrow(env)
  density <- state$family == "npudens"
  rows <- 1 + sum(is.finite(env$lower)) + sum(is.finite(env$upper)) +
    length(shape) * m + density * n
  bytes <- 8 * (6 * n * m + 5 * n * rows + 3 * n^2)
  limit <- getOption("np.shape.max.bytes", 1024^3)
  if (bytes > limit) stop(sprintf("dense shape problem needs an estimated %.1f MiB; use a smaller grid or raise options(np.shape.max.bytes=...) if memory permits", bytes/1024^2), call. = FALSE)
  A <- .np_shape_matrix(object, state, env$x)
  bad <- which(rowSums(!is.finite(A)) != 0L)
  if (length(bad)) stop(sprintf("undefined operator at %.16g; narrow the grid or refit", env$x[bad[1L]]), call. = FALSE)
  if (!density) A <- sweep(A, 2L, state$y, "*")
  w <- if (is.null(initial)) rep(1, n) else unname(initial)
  check <- function(w) {
    fitted <- .np_shape_component(object, state, env$x, w)
    modeled <- drop(A %*% w)
    diagnostics <- .np_shape_certify(fitted, env, shape)
    qp <- .np_shape_certify(modeled, env, shape)
    if (any(abs(fitted - modeled) > 1e-8 * pmax(1, abs(fitted), abs(modeled))))
      stop("target operator and fixed-bandwidth evaluator disagree", call. = FALSE)
    list(ok = all(qp$slack >= -qp$tolerance) &&
           all(diagnostics$slack >= -diagnostics$tolerance) &&
           abs(sum(w) - n) <= 1e-9 * n && (!density || all(w >= 0)),
         diagnostics = diagnostics, levels = fitted)
  }
  evaluated <- check(w)
  solved <- !evaluated$ok
  if (solved) {
    w <- .np_shape_solve(A, env, shape, density)
    evaluated <- check(w)
    if (!evaluated$ok) stop("solution failed shape certification in original units", call. = FALSE)
  }
  state$weights <- setNames(w, row.names(state$x))
  state$parts <- parts
  state$bounds <- bounds
  state$nodes <- transform(env, fitted = evaluated$levels)
  state$diagnostics <- evaluated$diagnostics
  state$objective <- sum((w - 1)^2)/2
  state$solved <- solved
  .np_shape_finish(object, state)
}

.np_shape_method <- function(object, constraint = NULL, lower = NULL, upper = NULL,
                             at = c("sample+grid", "sample", "grid"), grid = NULL,
                             ngrid = NULL, target = NULL, ...) {
  if (!is.null(object[["shape", exact = TRUE]]))
    stop("use refine_shape() to extend a constrained fit", call. = FALSE)
  at <- match.arg(at)
  shapes <- .np_shape_names(constraint)
  if (!length(shapes) && is.null(lower) && is.null(upper))
    stop("supply a shape or a level bound", call. = FALSE)
  state <- .np_shape_state(object, target, ...)
  state$constraint <- shapes
  if ((!is.null(grid) && !is.null(ngrid)) ||
      (at == "sample" && (!is.null(grid) || !is.null(ngrid))))
    stop("choose one grid specification and a grid-enabled 'at'", call. = FALSE)
  parts <- list()
  if (at != "grid") parts$sample <- state$sample
  if (at != "sample") {
    if (is.null(grid)) grid <- .np_shape_grid(object, state, ngrid)
    parts$grid <- .np_shape_coordinates(grid)
  }
  bounds <- list(lower = .np_shape_bounds(lower, parts, "lower"),
                 upper = .np_shape_bounds(upper, parts, "upper"))
  state$at <- at
  .np_shape_fit(object, state, parts, bounds)
}

shape.constrain.npregression <- .np_shape_method

refine_shape <- function(object, grid, lower = NULL, upper = NULL) {
  s <- object[["shape", exact = TRUE]]
  if (is.null(s)) stop("refine_shape requires a constrained fit", call. = FALSE)
  new <- list(grid = .np_shape_coordinates(grid))
  bounds <- s$bounds
  for (side in c("lower", "upper")) {
    supplied <- if (side == "lower") lower else upper
    for (r in s$bounds[[side]]) {
      if (r$kind == "function") {
        if (!is.function(supplied)) stop("resupply the ", side, " function to extend its envelope", call. = FALSE)
        old <- .np_shape_bounds(supplied, list(grid = r$x), side)[[1L]]
        if (!identical(old$value, r$value)) stop("resupplied envelope differs at recorded coordinates", call. = FALSE)
      }
      if (r$kind == "scalar")
        bounds[[side]] <- c(bounds[[side]], .np_shape_bounds(r$value[1L], new, side))
    }
    bounds[[side]] <- c(bounds[[side]], .np_shape_bounds(supplied, new, side))
  }
  object <- .np_shape_unmark(object)
  .np_shape_fit(object, s, c(s$parts, new), bounds, s$weights)
}

.np_shape_state <- function(object, target, ...) {
  .np_reject_unused_dots(list(...), "shape.constrain")
  b <- object$bws
  if (!is.null(target) && !identical(target, "mean"))
    stop("npreg supports target='mean'", call. = FALSE)
  x <- toFrame(.np_eval_bws_call_arg(b, "xdat"))
  y <- .np_eval_bws_call_arg(b, "ydat")
  ok <- complete.cases(x, y)
  x <- x[ok,,drop = FALSE]
  if (ncol(x) != 1L || !is.numeric(x[[1L]]) || !is.numeric(y))
    stop("npreg needs one continuous predictor and a numeric response", call. = FALSE)
  if (nrow(x) != object$ntrain) stop("cannot identify the retained training sample; refit the model", call. = FALSE)
  list(version = 1L, family = "npreg", target = "mean", x = x,
       sample = as.double(x[[1L]]), y = as.double(y[ok]))
}

.np_shape_grid <- function(object, s, ngrid) {
  n <- if (is.null(ngrid)) formals(.np_plot_rbandwidth_engine)$neval else ngrid
  n <- .np_plot_validate_neval(n, where = "shape.constrain")
  limits <- trim.quantiles(s$sample, 0)
  seq(limits[1L], limits[2L], length.out = n)
}

.np_shape_frame <- function(x, name) setNames(data.frame(x), name)

.np_shape_matrix <- function(object, s, x) {
  npreghat(object$bws, txdat = s$x, exdat = .np_shape_frame(x, names(s$x)), output = "matrix")
}

.np_shape_component <- function(object, s, x, w) {
  fitted(npreg(object$bws, txdat = s$x, tydat = s$y * unname(w),
               exdat = .np_shape_frame(x, names(s$x)), se = FALSE))
}

.np_shape_unmark <- function(object) {
  attr(object$bws, "np.shape.required") <- NULL
  if (inherits(object, "plregression")) object$bw <- object$bws
  object[["shape"]] <- NULL
  object
}

.np_shape_finish <- function(object, s) {
  x <- toFrame(object$eval)[[1L]]
  value <- rep(NA_real_, length(x))
  good <- is.finite(x)
  value[good] <- .np_shape_component(object, s, x[good], s$weights)
  object$mean <- value
  training <- .np_shape_component(object, s, s$sample, s$weights)
  object$resid <- s$y - training
  if (isTRUE(object$trainiseval) && length(value) != length(object$resid)) {
    padded <- value
    padded[good] <- object$resid
    object$resid <- padded
  }
  object$residuals <- TRUE
  object$se <- object$gradients <- FALSE
  object$merr <- object$grad <- object$gerr <- object$gradient.order <- NULL
  scores <- c("R2", "MSE", "MAE", "MAPE", "CORR", "SIGN")
  metrics <- list(RSQfunc, MSEfunc, MAEfunc, MAPEfunc, CORRfunc, SIGNfunc)
  object[scores] <- if (isTRUE(object$trainiseval))
    lapply(metrics, function(f) suppressWarnings(f(s$y, training))) else rep(list(NA_real_), 6L)
  object$shape <- s
  attr(object$bws, "np.shape.required") <- TRUE
  object
}

.np_shape_guard <- function(x) {
  if (isTRUE(attr(x, "np.shape.required", exact = TRUE)) ||
      (is.list(x) && !is.null(x[["shape", exact = TRUE]])))
    stop("this operation cannot use constrained bandwidth or inference; use the constrained fit for point prediction, or the original fit for unrestricted estimation", call. = FALSE)
}

.np_shape_predict <- function(object, se.fit, ...) {
  if (!identical(se.fit, FALSE)) stop("constrained inference is unavailable", call. = FALSE)
  dots <- list(...)
  allowed <- c("newdata", "exdat", "na.action")
  if (length(dots) && (is.null(names(dots)) || !all(names(dots) %in% allowed)))
    stop("constrained prediction accepts evaluation data only", call. = FALSE)
  s <- object$shape
  if (is.null(dots$exdat) && is.null(dots$newdata)) return(fitted(object))
  object <- .np_shape_unmark(object)
  b <- object$bws
  if (!is.null(dots$exdat)) dots$newdata <- NULL
  if (!is.null(dots$newdata) && is.null(b$formula)) {
    dots$exdat <- .np_native_newdata_parts(dots$newdata, list(exdat = b$xnames), "predict")$exdat
    dots$newdata <- NULL
  }
  if (!is.null(dots$newdata)) {
    tt <- stats::delete.response(b$terms)
    npValidateNewdataFormula(dots$newdata, tt, include.response = FALSE)
    frame <- .np_formula_model_frame(tt, dots$newdata, na.action = stats::na.pass)
    dots$exdat <- frame[, .np_formula_term_names(attr(tt, "term.labels")),drop = FALSE]
  }
  x <- toFrame(dots$exdat)[[1L]]
  if (ncol(toFrame(dots$exdat)) != 1L || !is.numeric(x)) stop("expected one continuous evaluation predictor", call. = FALSE)
  good <- !is.na(x)
  value <- rep(NA_real_, length(x))
  if (any(good)) value[good] <- .np_shape_component(object, s, x[good], s$weights)
  action <- dots$na.action
  if (!is.null(action) && !all(good) && identical(match.fun(action), stats::na.fail))
    stop("missing values in evaluation data", call. = FALSE)
  if ((is.null(action) || identical(match.fun(action), stats::na.omit)) && any(!good))
    value <- value[good]
  value
}

.np_shape_plot <- function(object, ...) {
  s <- object$shape
  dots <- list(...)
  if (any(names(dots) %in% c("tydat","txdat","ydat","xdat","zdat","bws","interval",
                             "B","gradient.order","gradient.index")) ||
      (!is.null(dots$errors) && !identical(dots$errors, "none")) ||
      isTRUE(dots$gradients)) stop("constrained plots support point estimates with the original training data", call. = FALSE)
  output <- if (is.null(dots$output)) "plot" else match.arg(dots$output, c("plot", "data", "plot-data"))
  dots$output <- "data"
  normal <- .np_shape_unmark(object)
  # The ordinary plot provider owns viewport coordinates, overlay geometry and
  # labels. Replace its estimate before replaying either renderer.
  dots$xdat <- s$x
  dots$ydat <- s$y
  value <- do.call(plot, c(list(x = normal), dots))
  panel <- value$panels[[1L]]
  x <- panel$grid[[1L]]
  level <- .np_shape_component(normal, s, x, s$weights)
  panel$values$estimate <- level
  value$panels[[1L]] <- panel
  value$targets$label <- paste(value$targets$label, "(shape constrained)")
  full <- sort(unique(c(s$nodes$x, x)))
  display <- .np_shape_envelope(list(full), s$bounds)
  for (side in c("lower", "upper"))
    for (r in s$bounds[[side]]) if (r$kind == "scalar")
      display[[side]] <- if (side == "lower") pmax(display[[side]], r$value[1L]) else
        pmin(display[[side]], r$value[1L])
  levels <- s$nodes$fitted[match(full, s$nodes$x)]
  levels[match(x, full)] <- level
  d <- .np_shape_slacks(levels, display, s$constraint)
  value$diagnostics$shape <- list(target = s$target, restrictions = d,
    undefined = full[!is.finite(levels)], nodes = s$nodes$x,
    function.envelope.unavailable = any(!x %in% s$nodes$x) &&
      any(vapply(c(s$bounds$lower,s$bounds$upper), function(r) r$kind == "function", logical(1))))
  bad <- which(d$slack < -d$tolerance)
  if (length(bad)) {
    i <- bad[which.min(d$slack[bad])]
    warning(sprintf("%s restriction violated at %.16g by %.5g; use refine_shape(fit, grid = ...) to enforce this grid",
                    d$type[i], d$x[i], -d$slack[i]), call. = FALSE)
  }
  if (output != "data") {
    rendered <- plot(value, renderer = if (is.null(dots$renderer)) "base" else dots$renderer)
    if (output == "plot") return(invisible(rendered))
  }
  value
}

weights.npregression <- function(object, ...) {
  if (is.null(object[["shape", exact = TRUE]])) return(NextMethod())
  object$shape$weights
}

.np_shape_print <- function(s) {
  cat("Shape-constrained", s$target, "on", nrow(s$nodes), "distinct coordinates\n")
  if (length(s$constraint)) cat("Shape:", paste(s$constraint, collapse = ", "), "\n")
  cat("Squared weight distance / 2:", format(s$objective), "\n")
}
