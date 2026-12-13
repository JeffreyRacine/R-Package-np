# An action returns (fitted value, case derivative), or (left H, left dH v)
# in reverse. Donor blocks are owned by the caller, including MPI rank zero.
.np_iv_chunks <- function(index, width = 512L) {
  if (length(index) <= width) return(list(index))
  split(index, (seq_along(index) - 1L) %/% width)
}

.np_iv_stream <- function(n, m, build, x = NULL, at = NULL, h = NULL, kind = NULL) {
  force(n); force(m); force(build)
  if (!is.null(kind) && !identical(getOption("matprod"), "internal")) {
    x <- as.numeric(x)
    at <- as.numeric(at)
    if (length(h) != 1L || !is.finite(h) || h <= 0)
      stop("IV inference requires a positive finite stage bandwidth", call. = FALSE)
    force(kind)
    marginal <- NULL
    return(function(v, g=0L, cases=integer(), J=NULL, sign=1, left=NULL) {
      a <- .Call(C_np_iv_scores, x, at, h, kind, g, as.numeric(v), as.integer(cases),
            if (is.null(left)) J else left, sign, !is.null(left),
            if (kind == 2L) mean(v) else 0, marginal)
      if (length(a)==3L) {
        marginal <<- a[[3L]]
        a <- a[1:2]
      }
      a
    })
  }
  # Mixed data, higher-order bases and explicit internal matrix arithmetic
  # use the existing stage owners on bounded target panels.
  function(v, g=0L, cases=integer(), J=NULL, sign=1, left=NULL) {
    reverse <- !is.null(left)
    value <- if (reverse) matrix(0,nrow(left),n) else numeric(m)
    scores <- if (reverse) matrix(0,nrow(left),n) else matrix(0,m,length(cases))
    for (first in seq.int(1L,m,by=128L)) {
      i <- first:min(first+127L,m)
      op <- build(i)
      rows <- op$rows(g)
      if (reverse) {
        a <- left[,i,drop=FALSE]
        value <- value + a %*% rows
        scores <- scores + a %*% op$score(v,g,seq_len(n))
      } else {
        value[i] <- rows %*% v
        if (length(cases)) {
          scores[i,] <- op$score(v,g,cases)
          if (!is.null(J)) scores[i,] <- scores[i,,drop=FALSE] + sign*(rows %*% J)
        }
      }
    }
    list(value,scores)
  }
}

# For unprojected targets insert the corresponding rows of the identity
# in panels. Never allocate the square identity for a training curve.
.np_iv_pull <- function(op, v, g, m, left=NULL) {
  size <- if (is.null(left)) m else nrow(left)
  if (!is.null(left) && size <= 512L)
    return(op(v,g,left=left))
  weights <- scores <- matrix(0,size,length(v))
  for (i in .np_iv_chunks(seq_len(size),128L)) {
    if (is.null(left)) {
      l <- matrix(0,length(i),m)
      l[cbind(seq_along(i),i)] <- 1
    } else l <- left[i,,drop=FALSE]
    p <- op(v,g,left=l)
    weights[i,] <- p[[1L]]
    scores[i,] <- p[[2L]]
  }
  list(weights,scores)
}
