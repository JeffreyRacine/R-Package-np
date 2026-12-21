# Lapenta-Lavergne reconstruction. Row normalization includes the diagonal.
.np_exog_ll_fit <- function(u, ids, c=u$selected) {
  m <- length(ids)
  result <- norm <- numeric(m)
  for (a in .np_exog_tile(m, .np_exog_panel(nrow(u$d)))) {
    G <- exp((-.5/c^2)*.np_exog_dist2(u$d,ids[a]))
    norm[a] <- G %*% u$reg$count
    result[a] <- (G %*% u$sum)/norm[a]
  }
  list(fit=result,norm=norm)
}

# Every local grid point uses the same row geometry. Retain only
# two vectors per candidate, then score on the original observations.
.np_exog_ll_loss <- function(u,ids) {
  if (!length(ids)) return(numeric())
  g <- nrow(u$d)
  fit <- norm <- matrix(0,g,length(ids))
  multiplier <- -.5/u$grid[ids]^2
  vectors <- cbind(u$reg$count,u$sum)
  for (i in .np_exog_tile(g)) {
    D <- .np_exog_dist2(u$d,i)
    for (k in seq_along(ids)) {
      tmp <- exp(multiplier[k]*D) %*% vectors
      norm[i,k] <- tmp[,1L]
      fit[i,k] <- tmp[,2L]/tmp[,1L]
    }
  }
  n <- length(u$y)
  vapply(seq_along(ids), function(k) {
    tr <- sum(u$reg$count/norm[,k])
    mse <- mean((u$y-fit[u$reg$id,k])^2)
    if (!is.finite(tr) || tr>=n-2 || !is.finite(mse) || mse<=0)
      stop("invalid AICc trace or residual variance at grid index ",ids[k])
    log(mse)+(n+tr)/(n-2-tr)
  },0)
}

.np_exog_ll_action <- function(u, rhs, transpose=FALSE) {
  x <- .np_exog_sum(rhs,u$reg)
  # H = C diag(1/norm) G C'. Transpose normalizes the inputs instead.
  if (transpose) x <- x/u$norm
  out <- matrix(0,nrow(x),ncol(x))
  for (i in .np_exog_tile(nrow(x))) {
    G <- exp((-.5/u$selected^2)*.np_exog_dist2(u$d,i))
    out[i,] <- G %*% x
  }
  if (!transpose) out <- out/u$norm
  .np_exog_expand(out,u$reg)
}

.np_exog_ll_score <- function(u,Y) {
  e <- Y-.np_exog_ll_action(u,Y)
  q <- if (u$statistic=="icm") e else e-.np_exog_ll_action(u,e,u$statistic=="lr")
  q <- .np_exog_sum(q,u$mark)
  # The statistic includes self-products. sinc(0) is exactly one.
  value <- numeric(ncol(Y))
  for (i in .np_exog_tile(nrow(q))) {
    K <- 1
    for (j in seq_len(ncol(u$v))) {
      d <- outer(u$v[i,j],u$v[,j],"-")
      a <- sinpi(d)
      a[d==0] <- 1
      d[d==0] <- 1/pi
      K <- K*(a/(pi*d))
    }
    value <- value+colSums(q[i,,drop=FALSE]*(K %*% q))
  }
  value <- value/nrow(Y)
  if (any(!is.finite(value)) || any(value<0)) stop("unresolved integrated statistic")
  value
}

.np_exog_ll <- function(y,z,w,x,statistic,compress,size,session,rule) {
  n <- length(y)
  inc <- if (is.null(x)) NULL else as.double(x[[1L]])
  d <- cbind(z,inc)
  v <- cbind(w,inc)
  reg <- .np_exog_partition(d,compress)
  mark <- .np_exog_partition(v,compress)
  h0 <- apply(d,2L,stats::sd)*n^(-1/(4+ncol(d)))
  if (any(!is.finite(h0) | h0<=0)) stop("unresolved regression scale")
  # Compute differences after centering to avoid cancellation at large offsets.
  d <- sweep(sweep(d,2L,d[1L,],"-"),2L,h0,"/")
  if (any(!is.finite(d))) stop("loss of regression scale")
  for (j in seq_len(ncol(v))) {
    # The published mark acts on supplied units. In the refinement
    # scale centered differences first, before the nonlinear transform.
    a <- v[,j]
    if (rule=="refined") {
      r <- a-a[1L]
      m <- max(abs(r))
      if (!is.finite(m) || m==0) stop("unresolved mark scale")
      r <- r/m
      a <- (r-mean(r))/stats::sd(r)
      spread <- stats::IQR(a)
      if (spread>0 && spread<1e-3)
        warning("very little spread in the central half of mark coordinate ",j,
                " after standardization. Check for extreme observations.",call.=FALSE)
    }
    a <- stats::plogis(a)
    s <- stats::sd(a)
    if (!is.finite(s) || s<=0)
      stop("logistic mark has no variation",
           if (rule=="original") ". Try calibration = 'refined'." else "")
    if (length(unique(a))!=length(unique(v[,j])))
      warning("partial logistic mark saturation on coordinate ",j,call.=FALSE)
    v[,j] <- (a-mean(a))/s
  }
  u <- list(reg=reg, d=d[reg$at,,drop=FALSE], y=y,
            sum=drop(.np_exog_sum(matrix(y,ncol=1L),reg)),
            grid=10^seq(-1,1,length.out=31L))
  .np_exog_stage(u,size,session)
  parts <- .np_exog_assign(seq_along(u$grid),size)
  ans <- session$exchange(lapply(seq_len(size),function(k)
    list(type="wild.aicc",owner=k-1L,ids=parts[[k]])))
  loss <- unlist(lapply(ans,"[[","loss"),use.names=FALSE)
  if (length(loss)!=length(u$grid) || any(!is.finite(loss))) stop("invalid AICc grid")
  j <- which.min(loss)
  margin <- min(loss[-j])-loss[j]
  if (margin>0 && margin<=64*.Machine$double.eps*max(1,abs(loss[j])))
    stop("numerically unresolved AICc winner")
  if (j==1L || j==length(loss)) warning("AICc selected a grid endpoint",call.=FALSE)
  u$selected <- u$grid[j]
  # Allocate each selected fitted profile once and retain its multiplicity.
  grid.work <- lengths(parts)
  g <- nrow(u$d)
  fit <- norm <- numeric(g)
  work <- integer(size)
  parts <- .np_exog_assign(seq_len(g),size)
  ans <- session$exchange(lapply(seq_len(size),function(k)
    list(type="wild.fit",owner=k-1L,ids=parts[[k]],scale=u$selected)))
  for (a in ans) if (length(a$ids)) {
    fit[a$ids] <- a$fit$fit
    norm[a$ids] <- a$fit$norm
    work[a$rank+1L] <- sum(reg$count[a$ids])
  }
  if (sum(work)!=n || any(norm<=0)) stop("incomplete fitted rows")
  u$norm <- norm
  u$fit <- fit[reg$id]
  u$e <- y-u$fit
  u$mark <- mark
  u$v <- v[mark$at,,drop=FALSE]
  u$statistic <- statistic
  u$work <- work
  u$support <- list(compression=compress,regression.rows=g,mark.rows=nrow(u$v))
  u$calibration <- list(grid=u$grid, aicc=loss, index=j, gap=margin, scale=u$selected,
                        bandwidth=h0*u$selected, trace=sum(reg$count/norm),
                        grid.by.rank=grid.work,
                        mark.scale=if (rule=="refined") "standardized" else "as-is")
  u
}
