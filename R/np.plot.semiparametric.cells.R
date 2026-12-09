# Response-linear limit for replicated categorical modifiers. In each cell
# the correction removes smoothing across categories. Partial linear models
# additionally constrain the slopes to be common to all cells.
.np_plot_semiparametric_cells <- function(x, z, y, ex, ez, component = NULL,
                                          common.slope = FALSE, retain.design = FALSE,
                                          estimated.variance = TRUE) {
  if (!ncol(z) || !all(vapply(z, is.factor, TRUE)))
    stop("the finite-cell correction requires categorical modifiers", call. = FALSE)
  design <- toMatrix(x)
  external <- toMatrix(adjustLevels(ex, untangle(x), allowNewCells = TRUE))
  n <- nrow(design)
  p <- ncol(design)
  if (!is.null(component) && (!length(component) %in% c(1L, nrow(ez)) ||
      any(!is.finite(component)) || any(component != as.integer(component) | component < 0L | component > p)))
    stop("invalid structural coefficient", call. = FALSE)
  support <- lapply(z, unique)
  group <- .np_pljoint_stratum_keys(z, support)
  ids <- split(seq_len(n), factor(group, levels = unique(group)))
  target.key <- .np_pljoint_stratum_keys(ez, support)
  if (anyNA(target.key) || !all(target.key %in% names(ids)))
    stop("no structural reference in an unobserved modifier cell", call. = FALSE)
  target <- split(seq_len(nrow(ez)), target.key)
  if (length(y) != n || nrow(ex) != nrow(ez))
    stop("incompatible structural plot coordinates", call. = FALSE)
  if (estimated.variance) .np_plot_require_profile_variance(z, ids)
  contrast <- cbind(1, external)
  if (!is.null(component)) {
    contrast[,] <- 0
    contrast[cbind(seq_len(nrow(ez)), rep_len(component, nrow(ez)) + 1L)] <- 1
  }
  rows <- matrix(0, nrow(ez), n)
  fitted <- leverage <- numeric(n)
  solve.design <- function(X, source = X) {
    norms <- .np_pljoint_col_norms(source)
    q <- .np_pljoint_identified_qr(X, norms, .Machine$double.eps * norms)$qr
    Q <- qr.Q(q)
    K <- matrix(0, ncol(X), nrow(X))
    K[q$pivot,] <- backsolve(qr.R(q), t(Q))
    list(K = K, leverage = rowSums(Q^2))
  }
  if (common.slope) {
    # Center within cells without constructing their indicator matrix.
    id <- match(group, names(ids))
    sizes <- lengths(ids)
    xm <- .np_cat_profile_rowsum(design, id, length(ids)) / sizes
    ym <- drop(.np_cat_profile_rowsum(matrix(y,ncol=1L), id, length(ids))) / sizes
    within <- design - xm[id,,drop=FALSE]
    q <- solve.design(within, design)
    fitted <- ym[id] + drop(within %*% (q$K %*% y))
    leverage <- 1/sizes[id] + q$leverage
    for (key in names(target)) {
      k <- target[[key]]; donors <- ids[[key]]
      dx <- contrast[k,-1L,drop=FALSE] - outer(contrast[k,1L],xm[match(key, names(ids)), , drop=TRUE])
      rows[k,] <- dx %*% q$K
      rows[k,donors] <- rows[k,donors,drop=FALSE] + contrast[k,1L]/length(donors)
    }
  } else {
    for (key in names(ids)) {
      donors <- ids[[key]]
      X <- cbind(1, design[donors,,drop=FALSE])
      q <- solve.design(X)
      fitted[donors] <- drop(X %*% (q$K %*% y[donors]))
      leverage[donors] <- q$leverage
      k <- target[[key]]
      if (length(k)) rows[k,donors] <- contrast[k,,drop=FALSE] %*% q$K
    }
  }
  if (any(!is.finite(leverage)) || any(1-leverage <= 0))
    stop("finite-cell residual scale is unidentified", call. = FALSE)
  result <- list(center = drop(rows %*% y), rows = rows, fitted = fitted,
       residual = (y-fitted)/sqrt(1-leverage), leverage = leverage,
       df = n - if (common.slope) p+length(ids) else length(ids)*(p+1L))
  if (retain.design)
    result$design <- list(x = design, y = y, donors = ids, target = target,
      contrast = contrast, common.slope = common.slope)
  result
}
