# Calibration is performed on all targets using the same paired draws.
# A positive estimation error sets the lower confidence limit.
.np_udens_nn_sd_limits <- function(draws, mu, pilot, local, alpha, bands, asymmetric, size=length(mu)) {
  m <- length(mu)
  se <- apply(draws, 1L, sd)
  if (any(!is.finite(se)) || any(se <= 0))
    stop("nearest-pairs density has unresolved bootstrap variation", call. = FALSE)
  lower <- upper <- se
  marginal <- adjusted <- numeric(m)
  raw.max <- standard.max <- numeric(ncol(draws))
  for (i in seq_len(m)) {
    root <- draws[i, ] - mu[i]
    if (asymmetric) {
      lower[i] <- sqrt(2 * mean(pmax(root, 0)^2))
      upper[i] <- sqrt(2 * mean(pmin(root, 0)^2))
      if (!all(is.finite(c(lower[i], upper[i]))) || min(lower[i], upper[i]) <= 0)
        stop("nearest-pairs density has an unresolved one-sided scale", call. = FALSE)
    }
    pivot <- pmax(root/lower[i], -root/upper[i])
    raw.max <- pmax(raw.max, abs(root))
    standard.max <- pmax(standard.max, pivot)
    cut <- quantile(pivot, c(1-alpha, 1-alpha/size), type=1L, names=FALSE)
    marginal[i] <- cut[1L]
    adjusted[i] <- cut[2L]
  }
  crit <- quantile(standard.max, 1-alpha, type=1L, names=FALSE)
  raw <- quantile(raw.max, 1-alpha, type=1L, names=FALSE)
  gap <- abs(mu-pilot)
  point <- cbind(pmin(mu-lower*marginal, local[,1L])-gap,
                 pmax(mu+upper*marginal, local[,2L])+gap)
  joint <- cbind(pmin(point[,1L], mu-pmax(raw, crit*lower)-gap),
                 pmax(point[,2L], mu+pmax(raw, crit*upper)+gap))
  bonf <- cbind(pmin(joint[,1L], mu-lower*adjusted-gap),
                pmax(joint[,2L], mu+upper*adjusted+gap))
  widths <- lapply(list(pointwise=point, simultaneous=joint, bonferroni=bonf)[bands],
    function(v) array(v, c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(se=se, raw=raw, standardized=crit, widths=widths)
}

.np_udens_nn_spacing <- function(plan, n, alpha) {
  g <- plan$grid
  r <- .np_marginal_nn_radius(plan$sorted,g,plan$rank)
  length.window <- if (is.null(plan$bounds)) 2*r else
    pmin(plan$bounds[2L],g+r)-pmax(plan$bounds[1L],g-r)
  if (any(!is.finite(length.window) | length.window<=0))
    stop("local density reference window is undefined",call.=FALSE)
  prob <- .np_orthant_count_limits(plan$rank,n,alpha/2)
  cbind(prob[1L]/length.window,prob[2L]/length.window)
}
