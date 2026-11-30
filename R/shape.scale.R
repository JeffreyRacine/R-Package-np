# The statistical relaxation is fixed before optimizing the weights. Neither
# a tentative solution nor a new plotting viewport can change its units.
.np_shape_relative <- 1e-9

.np_shape_scale <- function(A, sample) {
  level <- max(abs(rowSums(A)))
  if (level == 0) level <- max(rowSums(abs(A)))
  list(relative = .np_shape_relative, level = level, span = diff(range(sample)))
}

.np_shape_units <- function(scale, order = 0L, bound = 0) {
  base <- scale$level
  if (order && scale$span > 0) base <- base / scale$span^order
  units <- pmax(base, abs(bound))
  if (any(!is.finite(units))) stop("restriction scale exceeds the numerical range", call. = FALSE)
  units
}

# Bounds fixed by explicit equality and structural weight constraints remain
# equalities. The solver and public replay use the same one-sided allowances.
.np_shape_allowance <- function(scale, units, exact = FALSE) {
  ifelse(rep_len(exact, length(units)), 0, scale$relative * units)
}

.np_shape_hat_check <- function(H, state, bw, x) {
  if (state$family == "npudens") return(invisible(NULL))
  constant <- as.numeric(state$family != "npscoef" || state$index == 1L)
  bad <- which(abs(rowSums(H) - constant) > 1e-9)
  if (length(bad)) stop(sprintf("level operator fails constant reproduction at %.16g; narrow the grid or refit",
                                x[bad[1L]]), call. = FALSE)
  linear <- state$family %in% c("npreg", "npindex") &&
    (identical(bw$regtype,"ll") || (identical(bw$regtype,"lp") && isTRUE(bw$degree > 0L)))
  ridge <- attr(H, "ridge.used", exact = TRUE)
  if (linear && length(ridge) == length(x)) {
    origin <- min(state$sample)
    err <- drop(H %*% (state$sample - origin)) - (x - origin)
    bad <- which(ridge == 0 & abs(err) > 1e-9 * diff(range(state$sample)))
    if (length(bad)) stop(sprintf("unregularized level operator fails linear reproduction at %.16g; narrow the grid or refit",
                                  x[bad[1L]]), call. = FALSE)
  }
  invisible(NULL)
}

.np_shape_differences <- function(hat, response, x, curvature, train, affine) {
  indices <- order(train,response)
  hat <- hat[,indices,drop=FALSE]
  train <- train[indices]
  preserve <- function(rows, influence, linear, moment) {
    pivot <- max.col(influence,ties.method="first")
    at <- cbind(seq_len(nrow(rows)),pivot)
    rows[at] <- 0
    rows[at] <- -rowSums(rows)
    # Where each local polynomial also reproduces the linear coordinate,
    # its differentiated/secant rows have a known first moment. Restore it
    # using two well-separated influential donors in the stencil.
    for(i in which(linear)) {
      d <- train-train[pivot[i]]
      j <- which.max(influence[i,]*abs(d))
      if(d[j]==0) next
      rows[i,c(pivot[i],j)] <- 0
      rows[i,j] <- (moment[i]-sum(rows[i,]*d))/d[j]
      rows[i,pivot[i]] <- -sum(rows[i,])
    }
    rows
  }
  near <- abs(hat[-1L,,drop=FALSE])+abs(hat[-nrow(hat),,drop=FALSE])
  linear <- affine[-1L] & affine[-length(affine)]
  rows <- preserve(diff(hat),near,linear,diff(x))
  if (curvature) {
    near <- near[-1L,,drop=FALSE]+near[-nrow(near),,drop=FALSE]
    linear <- linear[-1L] & linear[-length(linear)]
    rows <- preserve(diff(rows/diff(x)),near,linear,numeric(nrow(near)))
  }
  sweep(rows[,order(indices),drop=FALSE],2L,response,"*")
}

# For an ordinary unregularized Gaussian local-linear row, use a centred
# weighted variance. The normal-equation determinant can cancel badly on
# sparse tails. Validate this equivalent expression against the fitted hat.
.np_shape_gaussian_ll <- function(H, state, bw, x) {
  if (state$family != "npreg" || !identical(bw$regtype,"ll") ||
      !identical(bw$type,"fixed") || !identical(bw$ckertype,"gaussian") ||
      bw$ckerorder != 2L || !identical(bw$ckerbound,"none")) return(H)
  ridge <- attr(H,"ridge.used",exact=TRUE)
  if (length(ridge) != length(x)) return(H)
  h <- as.double(.np_physical_bandwidth(bw))
  train <- state$sample
  order <- order(train)
  train <- train[order]
  offset <- train-train[1L]
  center <- mean(offset)
  centered <- offset-center
  ss <- sum(centered^2)
  global <- logical(length(x))
  for (i in which(ridge == 0)) {
    # A sufficiently wide bandwidth may select the ordinary global linear
    # projection. Recognize its actual hat coefficients, including at query
    # points outside the sample. Bandwidth size alone cannot identify it.
    if (ss > 0 && is.finite(ss)) {
      line <- 1/length(train) + ((x[i]-train[1L])-center)*centered/ss
      if (max(abs(H[i,order]-line)) <= 64*.Machine$double.eps*max(1,abs(line))) {
        H[i,order] <- line
        global[i] <- TRUE
        next
      }
    }
    logk <- -0.5*((train-x[i])/h)^2
    pivot <- which.max(logk)
    k <- exp(logk-logk[pivot])
    p <- k/sum(k)
    u <- (train-train[pivot])/h
    mu <- sum(p*u)
    d <- u-mu
    variance <- sum(p*d^2)
    if (!is.finite(variance) || variance <= 0) next
    row <- p + (((x[i]-train[pivot])/h-mu)/variance)*(p*d)
    if (any(!is.finite(row)) || max(abs(row-H[i,order])) > 1e-9*max(1,abs(row)))
      stop(sprintf("unregularized Gaussian level operator disagrees with its centred moments at %.16g; narrow the grid or refit",x[i]),call.=FALSE)
    H[i,order] <- row
  }
  attr(H,"shape.global.row") <- global
  H
}
