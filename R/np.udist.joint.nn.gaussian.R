# Each deletion affects at most two consecutive radii on each axis. Preserve donor identity across both axes.
.np_udist_joint_nn_jackknife <- function(plan) {
  n <- length(plan$axis[[1L]]$x)
  m <- nrow(plan$grid)
  ann <- plan$axis[[1L]]$ann
  density <- isTRUE(plan[["joint.density", exact=TRUE]])
  grouped <- !is.null(plan[["ordinal",exact=TRUE]])
  axes <- lapply(plan$axis,function(axis) {
    x <- axis$x
    ordered <- x[axis$order]
    loc <- if (ann) x else axis$grid
    k <- axis$rank
    if (k >= n) stop("the fitted count is too large for a deletion")
    begin <- .np_marginal_nn_radius(ordered,loc,k,start.only=TRUE)
    end <- begin+k-1L
    h <- pmax(abs(loc-ordered[begin]),abs(loc-ordered[end]))
    hn <- .np_marginal_nn_radius(ordered,loc,k+1L)
    if (any(h<=0) || any(!is.finite(hn))) stop("undefined deletion radius")
    delta <- outer(axis$grid,x,"-")
    kernel.rows <- if (density) function(width) .np_udens_joint_nn_rows(axis,x,delta,width)
                   else function(width) .np_udist_nn_kernel_rows(axis,x,delta,width,FALSE)
    row <- function(width,next.width) {
      a <- kernel.rows(width)
      d <- kernel.rows(next.width)-a
      list(a=a[axis$map,,drop=FALSE],d=d[axis$map,,drop=FALSE])
    }
    list(main=if (grouped) row(h/sqrt(2),hn/sqrt(2)) else row(h,hn),
         wide=if (grouped) row(h,hn) else row(sqrt(2)*h,sqrt(2)*hn), inside=if (!ann) (abs(delta)<=h)[axis$map,,drop=FALSE],
         begin=begin,end=end,position=order(axis$order),by.pos=axis$order)
  })
  a <- axes[[1L]]; b <- axes[[2L]]
  window.sum <- function(weights,axis) {
    events <- rowsum(t(weights),axis$begin,reorder=FALSE)
    finish <- rowsum(t(weights),axis$end+1L,reorder=FALSE)
    increments <- matrix(0,m,n+1L)
    increments[,as.integer(rownames(events))] <- t(events)
    ix <- as.integer(rownames(finish))
    increments[,ix] <- increments[,ix,drop=FALSE]-t(finish)
    ans <- t(vapply(seq_len(m),function(j)cumsum(increments[j,seq_len(n)]),numeric(n)))
    ans[,axis$position,drop=FALSE]-weights
  }
  rectangle.sum <- function(weights) {
    # Sweep the first coordinate. A Fenwick tree stores active intervals in the second.
    left <- c(a$begin,a$end+1L,a$begin,a$end+1L)
    bottom <- c(b$begin,b$begin,b$end+1L,b$end+1L)
    index <- rep.int(seq_len(n),4L)
    sign <- rep(c(1,-1,-1,1),each=n)
    events <- order(left);events <- events[left[events]<=n & bottom[events]<=n]
    tree <- out <- matrix(0,m,n)
    pos <- 1L
    for (x in seq_len(n)) {
      while (pos<=length(events) && left[events[pos]]==x) {
        j <- events[pos]; k <- bottom[j]; v <- sign[j]*weights[,index[j]]
        while (k<=n) {
          tree[,k] <- tree[,k]+v
          k <- k+bitwAnd(k,-k)
        }
        pos <- pos+1L
      }
      donor <- a$by.pos[x];k <- b$position[donor]; val <- numeric(m)
      while (k>0L) { val <- val+tree[,k]; k <- k-bitwAnd(k,-k) }
      out[,donor] <- val
    }
    out-weights
  }
  coeff <- function(key) {
    A <- a[[key]]; B <- b[[key]]
    if (density)
      return(list(base=A$a*B$a, x=A$d*B$a, y=B$d*A$a, xy=A$d*B$d))
    ax <- plan$upper[,1L]; ay <- plan$upper[,2L]
    list(base=A$a*B$a+ax*B$a+ay*A$a,x=A$d*(B$a+ay),y=B$d*(A$a+ax),xy=A$d*B$d)
  }
  first <- coeff("main"); wide <- coeff("wide")
  if (grouped) {
    # Both radius updates and their intersection belong to the same retained donor.
    narrow.weight <- plan$ordinal[[2L]][plan$group.map,plan$group,drop=FALSE]
    fitted.weight <- plan$ordinal[[1L]][plan$group.map,plan$group,drop=FALSE]
    if (density) {
      z <- Map(function(x,y)2*(x*narrow.weight)-y*fitted.weight,first,wide)
    } else {
      upper <- plan$upper[,3L]
      z <- Map(function(x,y)2*x*(upper+narrow.weight)-y*(upper+fitted.weight),first,wide)
      # The two continuous factors removed their common upper-tail unit.
      # Its product with the ordered residual still varies across donors.
      z$base <- z$base + (plan$upper[,1L]*plan$upper[,2L])*(2*narrow.weight-fitted.weight)
    }
  } else z <- Map(function(x,y)2*x-y,first,wide)
  sums <- function(mat) rowSums(mat)-mat
  total <- sums(z$base)
  if (ann) {
    total <- total+window.sum(z$x,a)+window.sum(z$y,b)+rectangle.sum(z$xy)
  } else {
    total <- total+a$inside*sums(z$x)+b$inside*sums(z$y)+(a$inside&b$inside)*sums(z$xy)
  }
  leave <- total/(n-1)
  -sqrt((n-1)/n)*(leave-rowMeans(leave))
}

# Process small groups of coordinates before forming the shared bootstrap process.
.np_udist_joint_nn_gaussian_values <- function(state,grid,B) {
  n <- state$n
  m <- nrow(grid)
  tile <- max(1L,min(32L,m,floor(16*1024^2/(8*40*n))))
  wave <- min(B,max(32L,32L*floor(8*1024^2/(8*32*m))))
  bytes <- 8*(3*as.double(n)*m + 40*n*as.double(tile) + 6*m*as.double(wave) +
              64*as.double(n) + 8*as.double(B))
  if (!is.finite(bytes) || bytes>256*1024^2)
    stop("joint Gaussian CDF workspace exceeds 256 MiB per process",call.=FALSE)
  factor <- matrix(0,m,n)
  first <- main <- pilot <- numeric(m)
  mixed <- isTRUE(state[["mixed.nn.cdf", exact=TRUE]])
  offset <- if (mixed) numeric(m)
  ones <- rep.int(1L,n)
  for (start in seq.int(1L,m,by=tile)) {
    at <- seq.int(start,min(start+tile-1L,m))
    if (mixed) {
      plan <- .np_udist_mixed_nn_plan(state,grid[at,,drop=FALSE])
      offset[at] <- as.numeric(rowSums(plan$upper)==ncol(grid))
    } else plan <- .np_udist_joint_nn_plan(state,grid[at,,drop=FALSE])
    first[at] <- .np_udist_joint_nn_value(plan,ones,corrected=FALSE)
    main[at] <- .np_udist_joint_nn_value(plan,ones)
    pilot[at] <- .np_udist_joint_nn_value(plan,ones,scale=1/sqrt(2))
    factor[at,] <- .np_udist_joint_nn_jackknife(plan)
  }
  se <- sqrt(rowSums(factor^2))
  result <- list(first=first,main=main,pilot=pilot,factor=factor,se=se,wave=wave)
  if (mixed) result$offset <- offset
  result
}

.np_udist_joint_nn_gaussian_maximum <- function(factor,se,B,wave,alpha) {
  if (!B) return(c(raw=0,standardized=0))
  raw <- standardized <- numeric(B)
  active <- se>0
  for (start in seq.int(1L,B,by=wave)) {
    at <- seq.int(start,min(B,start+wave-1L))
    roots <- .np_bias_process_draws(factor,length(at),"gaussian",NULL)
    if (any(!is.finite(roots))) stop("nonfinite joint Gaussian CDF process",call.=FALSE)
    raw[at] <- apply(abs(roots),2L,max)
    if (any(active)) standardized[at] <- apply(abs(roots[active,,drop=FALSE])/se[active],2L,max)
  }
  c(raw=unname(quantile(raw,1-alpha,type=1L)),standardized=unname(quantile(standardized,1-alpha,type=1L)))
}

.np_udist_joint_nn_probability_reference <- function(state,grid,hits,alpha,size) {
  n <- state$n
  point <- NULL
  conditional.family <- isTRUE(state[["extrema.surface", exact=TRUE]])
  conditional.point <- conditional.family || isTRUE(state[["extrema.pointwise", exact=TRUE]])
  if (conditional.point && n > 4L) {
    sample <- state$x
    extreme <- unique(c(which.min(sample[[1L]]),which.max(sample[[1L]]),
                        which.min(sample[[2L]]),which.max(sample[[2L]])))
    # Conditional on the defining rows, the rest are iid inside their rectangle.
    boundary <- sample[extreme,,drop=FALSE]
    removed <- vapply(seq_len(nrow(grid)),function(j)
      sum(boundary[[1L]]<=grid[[1L]][j] & boundary[[2L]]<=grid[[2L]][j]),integer(1))
    inside <- hits - removed
    n.inside <- n - length(extreme)
    # Sequential marginal extrema bound all four outside tails and the two
    # lower tails by Beta(4,n-3) and Beta(2,n-1), without coordinate independence.
    all.tails <- qbeta(alpha/4,4,n-3,lower.tail=FALSE)
    lower.tails <- qbeta(alpha/4,2,n-1,lower.tail=FALSE)
    limits <- function(m) {
      ci <- .np_orthant_count_limits(inside, n.inside, alpha/(4*m))
      cbind((1-all.tails)*ci[,1L], ci[,2L]+lower.tails*(1-ci[,2L]))
    }
    point <- limits(1L)
    if (conditional.family)
      return(list(point=point, family=if (size == 1L) point else limits(size)))
  }
  # Bracket arbitrary thresholds by population quantiles along one axis.
  # Each partition boundary needs only a one-dimensional empirical CDF bound.
  radius <- function(k) sqrt((log(2*(k+1))-log(alpha))/(2*n))+1/k
  k <- optimize(radius,c(1,8*as.double(n)))$minimum
  width <- min(radius(floor(k)),radius(ceiling(k)))
  list(point=point, family=cbind(pmax(0,hits/n-width),pmin(1,hits/n+width)))
}
