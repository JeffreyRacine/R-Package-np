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
  copy <- x$fit
  copy$y <- x$unrestricted$y
  copy$iv.shape.display <- list(target = x$target, at = x$at,
                                nodes = x$nodes, values = x$values)
  plot(copy, gradients = gradients, ...)
}
