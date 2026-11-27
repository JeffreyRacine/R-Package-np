# Conditional CDF slope at the realized NN radii of this sample.
.np_cdf_nn_slope_layer <- function(plan, donors, scale) {
  delta <- outer(donors$x, plan$gx, "-")
  radius <- scale * donors$rx
  if (plan$gnn) {
    z <- .np_conditional_gnn_layer(plan, donors, scale, rows = TRUE)
    weights <- z$w
    response <- t(z$y)
    score <- sweep(delta, 2L, radius, "/")
    score <- sweep(score, 2L, radius, "/")
  } else {
    z <- .np_conditional_ann_layer(plan, donors, scale, contributions = TRUE)
    weights <- sweep(z$w, 2L, colSums(z$w), "/")
    response <- z$y
    score <- (delta / radius) / radius
  }
  # Both additive constants cancel from the derivative of the normalized ratio.
  dw <- weights * sweep(score, 2L, colSums(weights * score), "-")
  response <- sweep(response, 2L, response[1L, ], "-")
  slope <- unname(crossprod(dw, response)[plan$index])
  if (any(!is.finite(slope)))
    stop("nonfinite conditional CDF nearest-neighbour derivative", call. = FALSE)
  slope
}

.np_cdf_nn_slope_block <- function(task, plan) {
  donor <- if (plan$gnn) .np_conditional_gnn_donors else .np_conditional_ann_donors
  m <- nrow(plan$index)
  out <- matrix(0, task$bsz, 2L*m)
  for (j in seq_len(task$bsz)) {
    d <- donor(plan, task$value[, j])
    main <- .np_cdf_nn_slope_layer(plan, d, 1)
    wide <- .np_cdf_nn_slope_layer(plan, d, sqrt(2))
    out[j, seq_len(m)] <- 2*main - wide - plan$center
  }
  out[, m + seq_len(m)] <- crossprod(task$value - 1L, plan$local)
  out
}

.np_cdf_nn_slope_inference <- function(bws, x, y, grid, B, alpha, band) {
  n <- length(x)
  if (n != length(y) || n < 12L || !nrow(grid) || anyDuplicated(x) || anyDuplicated(y) ||
      any(!is.finite(c(x, y, grid$x, grid$y))))
    stop("conditional nearest-neighbour slope bands require finite untied scalar data and a finite grid", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "conditional nearest-neighbour slope draws")
  if (B < 2L) stop("conditional nearest-neighbour slope bands require at least two draws", call. = FALSE)
  central <- quantile(x, c(.1, .9), names = FALSE)
  if (min(grid$x) < central[1L] || max(grid$x) > central[2L])
    stop("conditional nearest-neighbour slope bands require conditioning targets within the sample deciles; use xtrim=0.1 or supply interior coordinates", call. = FALSE)
  xb <- c(bws$cxkerlb, bws$cxkerub)
  yb <- c(bws$cykerlb, bws$cykerub)
  if (any(c(x, grid$x) < xb[1L] | c(x, grid$x) > xb[2L]) ||
      any(c(y, grid$y) < yb[1L] | c(y, grid$y) > yb[2L]))
    stop("conditional nearest-neighbour slope observations and targets must lie in fitted support", call. = FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws, "x"), .npcdhat_physical_bandwidth(bws, "y"))
  ranks <- .Call("C_np_plot_ann_rank_decode", as.double(h), as.integer(n),
                 PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  if (any(ranks$extended) || any(ranks$distance.scale != 1) || any(ranks$lookup < 1L | ranks$lookup >= n))
    stop("conditional nearest-neighbour slope bands require ordinary fitted neighbour counts", call. = FALSE)
  ux <- unique(grid$x)
  cell <- match(grid$x, ux) + as.double(length(ux))*(match(grid$y, unique(grid$y))-1L)
  # A declared response endpoint fixes the CDF for all X. A fitted endpoint does not.
  fixed <- identical(bws$cykerbound, "fixed") & grid$y %in% yb
  active <- !fixed & !duplicated(cell)
  w <- which(!fixed)
  m <- sum(active)
  map <- match(cell[w], cell[active])
  width <- length(cell)
  bytes <- 8*(as.double(n)*(30*as.double(m) + 10*(length(ux)+length(unique(grid$y))) +
                   5*min(128L,B) + 20) + 18*as.double(m)*B + 12*as.double(width))
  if (!is.finite(bytes) || bytes > 256*1024^2)
    stop("conditional nearest-neighbour slope exceeds the 256 MiB numerical workspace; reduce the grid or draws explicitly", call. = FALSE)
  original <- center <- se <- numeric(width)
  scopes <- if (band=="pointwise") "pointwise" else c("pointwise","simultaneous","bonferroni")
  bands <- lapply(scopes, function(s) matrix(0, width, 2L))
  names(bands) <- scopes
  tail <- alpha / (2*max(1L,m))
  critical <- 0
  if (m) {
    g <- grid[active, , drop=FALSE]
    gx <- unique(g$x)
    gy <- unique(g$y)
    ix <- match(g$x, gx)
    iy <- match(g$y, gy)
    gnn <- identical(bws$type,"generalized_nn")
    pivot <- median(y)
    plan <- list(x=x, y=y, gx=gx, gy=gy, ox=order(x), oy=order(y),
                 index=cbind(ix,iy), rank=ranks$lookup, cdf=TRUE, gnn=gnn,
                 kernel=bws$cykertype, conditioning.kernel="gaussian", physical.span=1,
                 response.bounds=yb, time.pivot=pivot, survival=which(gy>pivot),
                 tile.label="Conditional nearest-neighbour slope pairs")
    if (gnn) {
      plan$response <- list(grid=gy, bounds=yb, kernel=bws$cykertype, ann=FALSE,
                            bounded=TRUE, tail.pivot=pivot)
    } else if (any(is.finite(xb))) plan$conditioning.bounds <- xb
    donor <- if (gnn) .np_conditional_gnn_donors else .np_conditional_ann_donors
    orig <- donor(plan,rep.int(1L,n))
    main <- .np_cdf_nn_slope_layer(plan,orig,1)
    mu <- 2*main - .np_cdf_nn_slope_layer(plan,orig,sqrt(2))
    diff <- 2*.np_cdf_nn_slope_layer(plan,orig,1/sqrt(2)) - main - mu
    ref <- .np_cdf_slope_reference(x,y,gx,gy,ix,iy,alpha)
    plan$local <- ref$factor
    plan$center <- mu
    draws <- matrix(0,2L*m,B)
    for (first in seq.int(1L,B,by=128L)) {
      cols <- seq.int(first,min(B,first+127L))
      draws[,cols] <- .np_conditional_pairs_wave(plan,n,length(cols),"nn-slope-pairs",2L*m)
    }
    s <- apply(draws,1L,sd)
    q <- t(vapply(seq_len(m), function(j)
      quantile(draws[j,], c(tail,alpha/2,1-alpha/2,1-tail), names=FALSE, type=1L), numeric(4L)))
    sim <- band != "pointwise"
    lim <- .np_conditional_slope_limits(mu,s[seq_len(m)],pmin(0,diff),pmax(0,diff),
             pmin(0,q[,2L]),pmax(0,q[,3L]),ref,s[m+seq_len(m)],qnorm(1-alpha/2),
             draws,alpha,cbind(mu+q[,1L],mu+q[,4L]),sim,NULL)
    original[w] <- main[map]
    center[w] <- mu[map]
    se[w] <- s[map]
    for (scope in scopes) bands[[scope]][w,] <- lim$bands[[scope]][map,,drop=FALSE]
    critical <- lim$critical
    if (any(!is.finite(c(center,se,critical,unlist(bands,use.names=FALSE)))))
      stop("nonfinite conditional nearest-neighbour slope interval",call.=FALSE)
  }
  list(original=original,center=center,se=se,bands=bands,B=if(m)B else 0L,alpha=alpha,
       law="inid",correction="slope-score",calibration="pairs-percentile",critical=critical,
       critical.units="square root of derivative units",physical.bandwidth=h,grid=grid,
       endpoint.construction="paired two-scale frozen-radius derivatives, local indicator slope and partially standardized maximum",
       scope="experimental first conditioning derivative at central conditioning coordinates on this finite panel",
       resolution.limited=m>0L && band %in% c("bonferroni","all") && B*tail<1,
       estimated.numerical.bytes=bytes)
}
