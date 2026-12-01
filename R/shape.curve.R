.np_shape_byte_limit <- function() {
  limit <- getOption("np.shape.max.bytes", 1024^3)
  if (!is.numeric(limit) || !is.null(dim(limit)) || length(limit) != 1L ||
      is.na(limit) || limit <= 0)
    stop("np.shape.max.bytes must be a positive byte limit", call. = FALSE)
  limit
}

.np_shape_snap_generated <- function(grid, observed) {
  if (!length(grid) || !length(observed)) return(grid)
  observed <- sort(unique(observed))
  i <- findInterval(grid, observed)
  left <- observed[pmax(1L, i)]
  right <- observed[pmin(length(observed), i + 1L)]
  near <- ifelse(abs(grid - left) <= abs(grid - right), left, right)
  # seq() evaluates start+i*step. Its addition can cancel near zero,
  # so the rounding scale includes the endpoints even at an interior node.
  span.scale <- max(abs(observed[1L]),abs(tail(observed,1L)))
  same <- abs(grid - near) <= 4 * .Machine$double.eps * span.scale
  grid[same] <- near[same]
  grid
}

# Derivatives of the ordinary radial kernel in its standardized coordinate.
# Multiplicative constants common to all observations cancel from the fit.
.np_shape_radial <- function(kernel, degree, order) {
  polynomial <- switch(kernel,
    uniform = quote(1),
    gaussian = switch(as.character(degree),
      "2" = quote(1), "4" = quote(1.5 - .5*u^2),
      "6" = quote(1.875 - 1.25*u^2 + .125*u^4),
      "8" = quote(2.1875 - 2.1875*u^2 + .4375*u^4 - 0.02083333333*u^6)),
    epanechnikov = switch(as.character(degree),
      "2" = quote(1), "4" = quote(15 - 7*u^2),
      "6" = quote(2.734375 - 3.28125*u^2 + .721875*u^4),
      "8" = quote(3.5888671875 - 7.8955078125*u^2 + 4.1056640625*u^4 - .5865234375*u^6)))
  if (is.null(polynomial)) stop("unknown kernel for fitted-curve derivatives", call. = FALSE)
  if (kernel == "gaussian") polynomial <- substitute(P * exp(-u^2/2), list(P=polynomial))
  if (kernel == "epanechnikov") polynomial <- substitute(P * (1-u^2/5), list(P=polynomial))
  f <- list(polynomial)
  for (j in seq_len(order)) f[[j+1L]] <- stats::D(f[[j]], "u")
  f
}

# Beta kernels are evaluated at the observation. Their two shape parameters
# depend on the query. Neighbour bandwidths can also move with the query.
.np_shape_beta_terms <- function(order) {
  expr <- quote((a-1)*log.obs + (b-1)*log.comp - lgamma(a) - lgamma(b) + lgamma(a+b))
  precision <- quote((span/(h+dh*t))^2 / component)
  a <- substitute(1 + (u+t)/span * p, list(p=precision))
  b <- substitute(1 + (span-u-t)/span * p, list(p=precision))
  log.weight <- do.call(substitute, list(expr, list(a=a, b=b)))
  deriv <- list(log.weight)
  for (j in seq_len(order)) deriv[[j+1L]] <- stats::D(deriv[[j]], "t")
  deriv
}

.np_shape_kernel_jet <- function(bw, train, at, h, dh, order, terms, mass) {
  n <- length(train)
  if (identical(bw$ckertype, "beta")) {
    span <- bw$ckerub - bw$ckerlb
    u <- at - bw$ckerlb
    t <- 0
    obs <- (train-bw$ckerlb)/span
    inside <- obs > 0 & obs < 1
    if (any(!inside & train == at))
      stop(sprintf("beta fitted-curve derivative is discontinuous at %.16g", at), call. = FALSE)
    log.obs <- log(ifelse(inside,obs,.5))
    log.comp <- log1p(-ifelse(inside,obs,.5))
    count <- bw$ckerorder %/% 2L
    jets <- matrix(0, n, order+1L)
    for (component in seq_len(count)) {
      log.jet <- lapply(terms, eval, envir=environment())
      value <- matrix(0,n,order+1L)
      value[,1L] <- exp(log.jet[[1L]])
      for (k in seq_len(order))
        for (j in seq_len(k))
          value[,k+1L] <- value[,k+1L] +
            choose(k-1L,j-1L)*log.jet[[j+1L]]*value[,k-j+1L]
      jets <- jets + (-1)^(component-1L)*choose(count,component)*value
    }
    jets[!inside,] <- 0
    return(jets)
  }
  u <- (at - train)/h
  edge <- switch(bw$ckertype, uniform=1, epanechnikov=sqrt(5), Inf)
  du <- (1-u*dh)/h
  if (is.finite(edge) && any(abs(abs(u)-edge) <= 4*.Machine$double.eps*edge &
                             abs(du*h) > 8*.Machine$double.eps))
    stop(sprintf("kernel support changes at %.16g; a two-sided fitted-curve derivative is undefined", at),
         call. = FALSE)
  inside <- abs(u) < edge
  # With a balloon bandwidth the kth neighbour can stay exactly on a moving
  # support face throughout an open interval. The package uses strict support.
  if (is.finite(edge)) inside[abs(abs(u)-edge)<=4*.Machine$double.eps*edge & du==0] <- FALSE
  jets <- matrix(0, n, order+1L)
  f <- lapply(terms, eval, envir=environment())
  jets[,1L] <- f[[1L]]
  for (k in seq_len(order)) {
    for (j in seq_len(k))
      jets[,k+1L] <- jets[,k+1L] + factorial(k)/factorial(j) * choose(k-1L,j-1L) *
        du^j * (-dh/h)^(k-j) * f[[j+1L]]
  }
  jets[!inside,] <- 0
  # A query-common normalization cancels, including the balloon's 1/h(t).
  if (identical(bw$type,"adaptive_nn")) jets <- jets / (h * mass)
  jets
}

.np_shape_curve_rows <- function(bw, train, x, order, response = NULL, fitted.rows = NULL) {
  train <- as.double(train)
  degree <- if (identical(bw$regtype,"lc")) 0L else if (identical(bw$regtype,"ll")) 1L else bw$degree
  h <- as.double(.np_physical_bandwidth(bw))
  type <- bw$type
  mass <- 1
  sorted <- sort(train)
  if (type != "fixed") {
    package <- getNamespaceName(environment(.np_physical_bandwidth))
    rank <- .Call("C_np_plot_ann_rank_decode", h, length(train), PACKAGE=package)
    count <- rank$lookup
    if (type == "adaptive_nn") {
      h <- rank$distance.scale * .np_marginal_nn_radius(sorted, train, count+1L)
      if (bw$ckerbound != "none" && bw$ckertype != "beta") {
        kernel <- switch(bw$ckertype, gaussian=0L, epanechnikov=4L, uniform=8L)
        if (kernel < 8L) kernel <- kernel + bw$ckerorder/2L-1L
        mass <- .Call("C_np_plot_ann_kernel_terms",matrix(train),matrix(numeric(),0L,1L),
          matrix(h),as.integer(kernel),matrix(c(bw$ckerlb,bw$ckerub)),.np_shape_byte_limit(),
          PACKAGE=package)$mass
        mass <- as.numeric(mass)
      }
    }
  }
  beta <- identical(bw$ckertype,"beta")
  terms <- if (beta) .np_shape_beta_terms(order) else
    .np_shape_radial(bw$ckertype, bw$ckerorder, order)
  coefficient <- seq.int(0L, degree)
  tx <- .np_shape_frame(train, bw$xnames[1L])
  ex <- .np_shape_frame(x, names(tx))
  if (is.null(fitted.rows)) fitted.rows <- npreghat(bw, txdat=tx, exdat=ex, output="matrix")
  ridge <- attr(fitted.rows, "ridge.used", exact=TRUE)
  out <- matrix(0, length(x), if (is.null(response)) length(train) else 1L)
  groups <- .np_regression_global_groups(bw, train, x)
  transition <- attr(groups, "transition", exact = TRUE)
  if (length(transition))
    stop(sprintf("large-bandwidth rule changes at %.16g; a two-sided fitted-curve derivative is undefined",
                 x[transition[1L]]), call. = FALSE)
  global <- if (is.null(groups)) integer() else which(groups > 0L)
  if (length(global)) {
    if (any(ridge[global] > 0))
      stop("a global fitted-curve derivative requires an unregularized fit", call. = FALSE)
    # With constant kernel weights the mean is constant or the fitted line.
    # Take the slope from the fitted owner's projection, including its basis.
    if (degree == 1L && order == 1L) {
      slope <- npreghat(bw, txdat = tx, exdat = ex[global, , drop = FALSE],
                        s = 1L, output = "matrix")
      out[global, ] <- if (is.null(response)) slope else drop(slope %*% response)
    }
  }
  for (i in if (length(global)) setdiff(seq_along(x), global) else seq_along(x)) {
    at <- x[i]
    dh <- 0
    if (type == "generalized_nn") {
      radius <- .np_marginal_nn_radius(sorted, at, count)
      signs <- unique(sign(at-train[abs(train-at)==radius]))
      if (length(signs)!=1L || signs==0)
        stop(sprintf("nearest-neighbour radius changes branch at %.16g", at), call.=FALSE)
      h <- rank$distance.scale * radius
      dh <- rank$distance.scale * signs
    }
    if (any(!is.finite(h) | h<=0)) stop("undefined local kernel bandwidth",call.=FALSE)
    K <- .np_shape_kernel_jet(bw, train, at, h, dh, order, terms, mass)
    # Freeze the basis origin at this query. A nearby prediction at t evaluates
    # the same polynomial basis at (t-at)/scale, while its coefficients move.
    scale <- stats::median(h)
    D <- outer((train-at)/scale,coefficient,"^")
    normal <- lapply(seq_len(order+1L), function(j) crossprod(D, K[,j]*D))
    rhs <- lapply(seq_len(order+1L), function(j) {
      if (is.null(response)) t(K[,j]*D) else crossprod(D,K[,j]*response)
    })
    M <- normal[[1L]]
    if (any(!is.finite(M)) || rcond(M) <= .Machine$double.eps*ncol(M) ||
        (length(ridge) && isTRUE(ridge[i] > 0)))
      stop(sprintf("fitted-curve derivative requires a numerically full-rank unregularized fit at %.16g",at),call.=FALSE)
    theta <- list(solve(M, rhs[[1L]]))
    reference <- if (is.null(response)) fitted.rows[i,] else sum(fitted.rows[i,]*response)
    if (any(!is.finite(reference)) ||
        max(abs(theta[[1L]][1L,]-reference)) > 1e-8*max(1,abs(reference)))
      stop(sprintf("analytic local fit does not reproduce the fitted level operator at %.16g",at),call.=FALSE)
    for (k in seq_len(order)) {
      residual <- rhs[[k+1L]]
      for (j in seq_len(k)) residual <- residual - choose(k,j)*normal[[j+1L]] %*% theta[[k-j+1L]]
      theta[[k+1L]] <- solve(M,residual)
    }
    for (j in 0:min(order,degree))
      out[i,] <- out[i,] + choose(order,j)*factorial(j)*theta[[order-j+1L]][j+1L,]/scale^j
  }
  out
}
