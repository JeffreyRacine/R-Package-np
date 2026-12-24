# The IV shape problem is a response tilt of one frozen, unrestricted fit.
# Weight normalization lets an affine offset enter the existing QP exactly.
.np_iv_shape <- function(object, constraint=NULL, lower=NULL, upper=NULL,
                         at=c("sample+grid","sample","grid"), grid=NULL,
                         ngrid=NULL, target=NULL, ...,
                         distance=c("weights","fits"), bounds=NULL, mode=NULL) {
  if (...length() || !is.null(mode)) stop("unexpected IV shape control")
  family <- if (inherits(object,"npregivderiv")) "npregivderiv" else "npregiv"
  direct <- family=="npregivderiv"
  s <- .np_iv_tuning(object,family)
  x <- as.data.frame(s$design$z)
  if (ncol(x)!=1L || !is.numeric(x[[1L]]) || !is.null(s$design$x))
    stop("IV shape estimation requires one continuous structural predictor")
  sample <- x[[1L]]
  if (length(unique(sample))<2L) stop("shape requires distinct predictor values")
  target <- if (is.null(target)) { if (direct) "derivative" else "level" }
            else match.arg(target,c("level","derivative"))
  base <- as.integer(target=="derivative")
  at <- match.arg(at); distance <- match.arg(distance)
  if ((!is.null(grid) && !is.null(ngrid)) ||
      (at=="sample" && (!is.null(grid) || !is.null(ngrid))))
    stop("choose one grid specification and a grid-enabled 'at'")
  parts <- list()
  if (at!="grid") parts$sample <- sample
  if (at!="sample") {
    if (is.null(grid)) {
      if (direct && base==0L && is.null(ngrid)) grid <- sort(unique(sample))
      else grid <- seq(min(sample),max(sample),length.out=if (is.null(ngrid)) 50L else
                         .np_iv_validate_integer(ngrid,"ngrid",2))
    }
    parts$grid <- .np_shape_coordinates(grid)
  }
  shapes <- .np_shape_names(constraint)
  if (any(!shapes %in% c("nondecreasing","nonincreasing","convex","concave")))
    stop("unsupported IV shape constraint")
  if (!length(shapes) && is.null(lower) && is.null(upper) && is.null(bounds))
    stop("supply a shape or a level or derivative bound")
  state <- list(family=family, ordinal=NULL)
  records <- lapply(.np_shape_bound_records(bounds,object,state),.np_shape_realize,parts=parts)
  envelopes <- function(k) {
    extra <- if (k==base) list(lower=.np_shape_bounds(lower,parts,"lower"),
                               upper=.np_shape_bounds(upper,parts,"upper"))
             else list(lower=list(),upper=list())
    .np_shape_envelope(parts,.np_shape_collect(records,k,extra))
  }
  env <- envelopes(base)
  nodes <- env$x
  orders <- setdiff(unique(vapply(records,"[[",integer(1),"s")),base)
  n <- length(sample)
  if ((length(shapes) && length(nodes)<2L) ||
      (any(shapes %in% c("convex","concave")) && length(nodes)<3L))
    stop("too few distinct coordinates for the requested IV shape")
  .np_shape_memory_check(n,length(nodes),2L*length(nodes)*(1L+length(orders)),
                         if (distance=="fits") length(nodes) else 0L,length(orders))
  # Identical training coordinates retain the training evaluation and its
  # ridge convention.
  index <- match(nodes,sample)
  training <- !anyNA(index)
  needs.slope <- 1L %in% c(base, orders)
  if (direct && !training && needs.slope && !is.null(s$controls$starting.values))
    stop("fixed starting slopes require observed structural coordinates")
  rows <- function(k) {
    op <- .np_iv_prepare(s,family,if (!training) nodes,NULL,k,1L)
    i <- if (training) index else seq_len(op$m)
    H <- .np_iv_response_rows(op,i)
    a <- op$offset()[i]
    sweep(H,2L,as.numeric(s$response),"*") + a/n
  }
  A <- rows(base)
  d <- lapply(orders,function(k) list(s=k,env=envelopes(k),A=rows(k)))
  scale <- .np_shape_scale(A,sample)
  groups <- list(nodes)
  reference <- if (distance=="fits") seq_along(nodes)
  solve.at <- function(candidate=NULL)
    .np_shape_coordinator(.np_shape_solve(A,env,shapes,FALSE,reference,d,
                           scale=scale,groups=groups,candidate=candidate))
  weights <- rep(1,n)
  if (!solve.at(weights)) weights <- solve.at()$weights
  fun <- if (direct) npregivderiv else npregiv
  tilted <- if (all(weights == 1)) object else fun(y=weights*as.numeric(s$response),bws=s)
  proof <- if (training || (direct && !needs.slope)) tilted else fun(y=weights*as.numeric(s$response),bws=s,zeval=nodes)
  get.value <- function(k) {
    if (direct && k == 0L && !training) {
      primitive <- .np_iv_grid_integrator(sample, nodes)
      return(drop(primitive(matrix(tilted$phi.prime, ncol=1L))) + mean(tilted$y))
    }
    name <- if (direct && k==1L) {
      if (training) "phi.prime" else "phi.prime.eval"
    } else if (k) paste0("phi.deriv.",if (!training) "eval.",k)
    else if (training) "phi" else "phi.eval"
    v <- as.numeric(proof[[name]])
    if (training) v[index] else v
  }
  value <- get.value(base)
  .np_shape_agree(value,drop(A%*%weights),nodes,base,"IV response tilt disagrees with direct fit")
  diagnostics <- .np_shape_certify(value,env,shapes,NULL,scale,groups)
  for (r in d) {
    actual <- get.value(r$s)
    .np_shape_agree(actual,drop(r$A%*%weights),nodes,r$s,"IV derivative tilt disagrees with direct fit")
    diagnostics <- rbind(diagnostics,.np_shape_derivative_slacks(actual,r$env,r$s,scale))
  }
  if (abs(sum(weights)-n)>1e-9*n ||
      any(diagnostics$slack < -diagnostics$tolerance-diagnostics$roundoff))
    stop("direct IV replay could not certify the requested shape on its nodes")
  structure(list(unrestricted=object, fit=tilted, weights=weights, target=target,
                 at=at, distance=distance, nodes=nodes, values=value,
                 diagnostics=diagnostics),class="npivshape")
}
npshape.npregiv <- npshape.npregivderiv <- .np_iv_shape

fitted.npivshape <- function(object, ...) fitted(object$fit, ...)
gradients.npivshape <- function(x, ...) gradients(x$fit, ...)
residuals.npivshape <- function(object, ...) {
  .np_iv_restore_omit(object$unrestricted, as.numeric(object$unrestricted$y) -
                       as.numeric(object$fit$phi))
}
print.npivshape <- function(x, ...) {
  cat("Shape-constrained IV",x$target,"on",length(x$nodes),"enforcement nodes\n")
  invisible(x)
}
plot.npivshape <- function(x, gradients = identical(x$target, "derivative"), ...) {
  if (any(c("band.target", "band.bounds") %in% names(substitute(list(...))[-1L])))
    return(.np_plot_iv_shape_band(x, gradients, list(...), !missing(gradients)))
  copy <- x$fit
  copy$y <- x$unrestricted$y
  copy$iv.shape.display <- list(target = x$target, at = x$at,
                                nodes = x$nodes, values = x$values)
  plot(copy, gradients = gradients, ...)
}

# Saved fits contain certified slacks. Subtracting them to infer the original
# numerical limits can lose significant digits. Require the original limits
# again and check their slacks at their exact coordinates.
.np_plot_iv_restrictions <- function(x, bounds) {
  nodes <- x[["nodes"]]
  value <- x[["values"]]
  cert <- x[["diagnostics"]]
  shapes <- c("nondecreasing", "nonincreasing")
  if (!identical(x[["at"]], "grid") || !is.numeric(nodes) || !length(nodes) ||
      is.unsorted(nodes, strictly = TRUE) || !is.numeric(value) || length(value) != length(nodes) ||
      !is.data.frame(cert) || !nrow(cert) ||
      !all(c("type", "x", "slack", "tolerance", "roundoff") %in% names(cert)) ||
      any(!cert$type %in% c(shapes, "lower", "upper")) ||
      any(!is.finite(c(nodes, value, cert$x, cert$slack, cert$tolerance, cert$roundoff))) ||
      any(cert$slack < -cert$tolerance - cert$roundoff))
    stop("IV shape bands require certified grid bounds or monotonicity on the plotted target", call. = FALSE)
  selected <- intersect(shapes, cert$type)
  for (shape in selected) {
    a <- cert[cert$type == shape, , drop = FALSE]
    gap <- if (shape == "nondecreasing") diff(value) else -diff(value)
    if (!identical(as.numeric(a$x), as.numeric(nodes[-1L])) ||
        !identical(as.numeric(gap), as.numeric(a$slack)))
      stop("the IV monotonicity certificate does not match the fitted grid", call. = FALSE)
  }
  if (!is.null(bounds) && (!is.list(bounds) || !length(bounds) ||
      is.null(names(bounds)) || anyDuplicated(names(bounds)) ||
      any(!names(bounds) %in% c("lower", "upper"))))
    stop("supply band.bounds as a list with lower or upper limits", call. = FALSE)
  tab <- data.frame(x = as.numeric(nodes), lower = -Inf, upper = Inf)
  for (side in c("lower", "upper")) {
    a <- cert[cert$type == side, , drop = FALSE]
    b <- bounds[[side]]
    if (!nrow(a) && is.null(b)) next
    if (!is.numeric(b) || !is.null(dim(b)) || !length(b) ||
        !length(b) %in% c(1L, length(nodes)) || anyNA(b) ||
        any(b == if (side == "lower") Inf else -Inf))
      stop("repeat the fitted limits in band.bounds on the ordered enforcement grid", call. = FALSE)
    b <- rep_len(b, length(nodes))
    i <- which(is.finite(b))
    gap <- if (side == "lower") value[i] - b[i] else b[i] - value[i]
    if (!length(i) || !identical(as.numeric(a$x), as.numeric(nodes[i])) ||
        !identical(as.numeric(a$slack), as.numeric(gap)))
      stop("band.bounds does not reproduce the IV shape certificate", call. = FALSE)
    tab[[side]] <- b
  }
  if (any(tab$lower > tab$upper)) stop("reversed IV limits", call. = FALSE)
  list(nodes = tab, shapes = selected)
}

.np_plot_iv_shape_band <- function(x, gradients, dots, explicit.gradient) {
  dots <- .np_plot_unique_args(dots)
  if (!identical(dots[["band.target"]], "constrained"))
    stop("select band.target='constrained' for an IV shape intersection", call. = FALSE)
  rules <- .np_plot_iv_restrictions(x, dots[["band.bounds"]])
  supplied <- names(dots)
  if (explicit.gradient) supplied <- c(supplied, "gradients")
  dots[c("band.bounds", "band.target")] <- NULL
  if (!identical(npValidateScalarLogical(gradients, "gradients"), x$target == "derivative"))
    stop("Select the structural target used for shape enforcement.", call. = FALSE)
  if (identical(dots[["slope.method"]],"differentiated"))
    stop("The saved IV derivative certificate applies to the reported slope.",call.=FALSE)
  if (!is.null(dots[["neval"]]) || !is.null(dots[["plot.vars"]]))
    stop("IV shape bands are calibrated jointly at the saved enforcement nodes.", call. = FALSE)
  if (!identical(dots[["band"]], "simultaneous") ||
      !identical(dots[["errors"]], "bootstrap") || !identical(dots[["bootstrap"]], "inid") ||
      !identical(dots[["center"]], "bias-corrected"))
    stop('IV shape bands require band="simultaneous", errors="bootstrap", bootstrap="inid" and center="bias-corrected".', call. = FALSE)
  output <- if (is.null(dots[["output"]])) "plot" else match.arg(dots[["output"]], c("plot", "data", "plot-data"))
  original <- x$unrestricted
  original$iv.record$grid$zeval <- x$nodes
  dots$output <- "data"
  saved <- do.call(plot, .np_plot_literal_labels(c(list(x = original, gradients = gradients), dots)))
  panel <- saved$panels[[1L]]
  grid <- as.numeric(panel$grid[[1L]])
  if (!identical(grid, x$nodes) || !identical(grid, rules$nodes$x))
    stop("The IV confidence and enforcement grids differ.", call. = FALSE)
  parent <- panel$intervals
  limits <- .np_shape_band_limits(parent, grid, rules)
  state <- unique(limits$status)
  if (length(state) != 1L) stop("Inconsistent simultaneous IV family status.", call. = FALSE)
  label <- sprintf("%s%% simultaneous constrained %s band at grid nodes",
                   format(100 * (1 - saved$request$alpha), trim = TRUE), x$target)
  if (state != "available") label <- paste0(label, " (", state, ")")
  panel$intervals <- limits
  panel$display$shape <- list(estimate = x$values, interval_owner = "constrained",
    band_label = label, legend = panel$display[["legend"]], gradient.label = "Structural slope")
  if (!"ylim" %in% supplied) {
    lim <- .np_plot_data_limits(c(panel$values$estimate, panel$values$bias_corrected,
                                  limits$lower, limits$upper, x$values, panel$display$overlay$value))
    panel$display <- .np_iv_legend_limits(panel$display, lim, 4L)
    if (is.null(panel$display$graphics$ylim))
      panel$display$graphics_defaults$ylim <- panel$display$graphics$ylim <- lim
  }
  saved$panels[[1L]] <- panel
  owner <- saved$targets$inference_id[1L]
  saved$inference[[owner]]$projection <- list(method = "grid-band intersection", status = state,
    applied = rules$shapes, target = x$target)
  saved$inference[[owner]]$components$simultaneous$status <- state
  saved$diagnostics$shape <- list(band = list(status = state, unrestricted_intervals = parent,
    restrictions = rules))
  saved$request$band.target <- "constrained"
  saved$request$supplied <- .np_plot_data_supplied_names(supplied)
  saved$request$argument_origin$supplied <- saved$request$supplied
  if (state == "empty")
    warning("The simultaneous IV band contains no curve satisfying the restrictions on this grid.", call. = FALSE)
  .np_plot_adjacent_return(saved, output, dots[["layout"]])
}
