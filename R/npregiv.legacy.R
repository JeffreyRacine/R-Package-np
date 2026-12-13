# Historical response weights are explicit output. Keep the original
# smoother and singular-cell decision, but defer composition until the
# stopping index is known. A stage can return selected columns or apply a
# bounded panel of right hand sides.
.np_iv_weight_stage <- function(mydata.train, mydata.eval=NULL, bws, p=0L,
                                deriv=0L, deriv.index=1L, ..., cache, legacy=FALSE) {
  x <- as.data.frame(mydata.train)
  e <- if (is.null(mydata.eval)) x else as.data.frame(mydata.eval)
  dots <- list(...)
  degree <- if (length(p)) p[1L] else 0L
  force(bws); force(deriv); force(deriv.index)
  n <- nrow(x)
  m <- nrow(e)
  if (legacy || (!degree && all(vapply(x,is.numeric,logical(1))) && !length(dots))) {
    rows <- function(i) do.call(.np_iv_tikh_rows,
      c(list(deriv=deriv,deriv.index=deriv.index,mydata.train=x,
             mydata.eval=e[i,,drop=FALSE],bws=bws,p=degree),dots))
  } else {
    rows <- .np_iv_glp_stage(x,e,bws,degree,deriv,deriv.index,dots,cache,
                             dense=TRUE,rows.only=TRUE)
  }
  multiply <- attr(rows,"multiply")
  saved <- NULL
  if (m<=128L && n*as.double(m)<=cache$remaining) {
    saved <- rows(seq_len(m))
    cache$remaining <- cache$remaining-length(saved)
  }
  function(rhs=NULL, columns=NULL, subtract=FALSE) {
    if (!is.null(saved)) {
      if (is.null(rhs)) return(saved[,columns,drop=FALSE])
      prod <- saved %*% rhs
      if (subtract) return(saved[,columns,drop=FALSE]-prod)
      return(prod)
    }
    q <- if (is.null(rhs)) length(columns) else ncol(rhs)
    result <- matrix(0,m,q)
    for (first in seq.int(1L,m,by=256L)) {
      i <- first:min(m,first+255L)
      if (!is.null(multiply) && !is.null(rhs)) {
        result[i,] <- multiply(i,rhs,if (subtract) columns)
        next
      }
      panel <- rows(i)
      if (is.null(rhs)) result[i,] <- panel[,columns,drop=FALSE]
      else if (subtract) result[i,] <- panel[,columns,drop=FALSE]-panel %*% rhs
      else result[i,] <- panel %*% rhs
    }
    result
  }
}

.np_iv_weight_replay <- function(n, m, initial, start, steps, selected,
                                 nested, smooth, constant, first, second) {
  external <- m > 0L
  H <- matrix(0,n,n)
  H1 <- if (first) matrix(0,n,n)
  H2 <- if (second) matrix(0,n,n)
  E <- if (external) matrix(0,m,n)
  E1 <- if (external && first) matrix(0,m,n)
  E2 <- if (external && second) matrix(0,m,n)
  for (cols in .np_iv_chunks(seq_len(n),512L)) {
    S <- if (!smooth || (nested && !is.null(start))) initial(columns=cols)
    begin <- function(op, size) {
      if (is.null(start)) return(matrix(0,size,length(cols)))
      if (nested) op(S) else op(columns=cols)
    }
    h <- begin(start$level,n)
    if (first) d <- begin(start$d1,n)
    if (second) d2 <- begin(start$d2,n)
    if (external) {
      a <- begin(start$eval,m)
      if (first) ad <- begin(start$eval.d1,m)
      if (second) ad2 <- begin(start$eval.d2,m)
    }
    for (j in seq_len(selected)) {
      step <- steps[[j]]
      r <- if (smooth) step$W(h,cols,TRUE) else S-step$W(h)
      z <- step$Z
      if (external) {
        a <- a + constant*z$eval(r)
        if (first) ad <- ad + constant*z$eval.d1(r)
        if (second) ad2 <- ad2 + constant*z$eval.d2(r)
      }
      if (first) d <- d + constant*z$d1(r)
      if (second) d2 <- d2 + constant*z$d2(r)
      h <- h + constant*z$level(r)
    }
    H[,cols] <- h
    if (first) H1[,cols] <- d
    if (second) H2[,cols] <- d2
    if (external) {
      E[,cols] <- a
      if (first) E1[,cols] <- ad
      if (second) E2[,cols] <- ad2
    }
  }
  list(H,H1,H2,E,E1,E2)
}
