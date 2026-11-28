# Removing another observation can change a donor's kth neighbour only to
# its next distance. Store those two kernel evaluations per donor and axis.
.np_conditional_ann_delete_layers <- function(plan, donors) {
  n <- length(plan$x)
  two <- !is.null(plan[["x2"]])
  cutoff <- donors
  if (!is.null(plan[["delete.request"]])) {
    radii <- .np_conditional_two_delete_radii(plan, donors, TRUE)
    donors <- radii$current
    next.donors <- radii$following
    cutoff <- radii$cutoff
  } else {
    if (any(c(plan$rank, plan[["rank2"]])+2L>n))stop("conditional adaptive deletion exceeds the remaining neighbour count",call.=FALSE)
    next.donors <- donors
    next.donors$rx <- .np_marginal_nn_radius(sort(plan$x),plan$x,plan$rank[1L]+2L)
    next.donors$ry <- .np_marginal_nn_radius(sort(plan$y),plan$y,plan$rank[2L]+2L)
    if (two)
      next.donors$rx2 <- .np_marginal_nn_radius(sort(plan$x2), plan$x2, plan$rank2+2L)
  }
  make <- function(scale) {
    calc <- function(d) .np_conditional_ann_layer(plan,d,scale,contributions=TRUE)
    rows <- list(original=calc(donors), next.radius=calc(next.donors))
    if (two) {
      # Each surviving donor can advance on either predictor independently.
      advanced <- donors
      advanced$rx <- next.donors$rx
      rows$x.only <- calc(advanced)$w
      advanced <- donors
      advanced$rx2 <- next.donors$rx2
      rows$x2.only <- calc(advanced)$w
    }
    rows
  }
  list(rx=cutoff$rx,rx2=cutoff[["rx2"]],ry=cutoff$ry,main=make(1),wide=make(sqrt(2)))
}

.np_conditional_ann_delete_factor <- function(plan,cache,targets) {
  n <- length(plan$x)
  ix <- plan$index[targets,1L]; iy <- plan$index[targets,2L]
  gx <- unique(ix); gy <- unique(iy)
  lookup <- cbind(match(ix,gx),match(iy,gy))
  two <- !is.null(cache[["rx2"]])
  layers <- function(layer) {
    rows <- list(w=layer$original$w[,gx,drop=FALSE],w.next=layer$next.radius$w[,gx,drop=FALSE],
         y=layer$original$y[,gy,drop=FALSE],y.next=layer$next.radius$y[,gy,drop=FALSE])
    if (two) {
      rows$x.only <- layer$x.only[,gx,drop=FALSE]
      rows$x2.only <- layer$x2.only[,gx,drop=FALSE]
    }
    rows
  }
  main <- layers(cache$main); wide <- layers(cache$wide)
  value <- function(layer,i,shift.x,shift.y,only.x,only.x2) {
    W <- layer$w; Y <- layer$y
    if (any(shift.x)) W[shift.x,] <- layer$w.next[shift.x,,drop=FALSE]
    if (two) {
      if (length(only.x)) W[only.x,] <- layer$x.only[only.x,,drop=FALSE]
      if (length(only.x2)) W[only.x2,] <- layer$x2.only[only.x2,,drop=FALSE]
    }
    if (any(shift.y)) Y[shift.y,] <- layer$y.next[shift.y,,drop=FALSE]
    W[i,] <- 0
    total <- colSums(W)
    if(any(!is.finite(total)) || any(total<=0))
      stop("adaptive delete-one conditional fit has zero remaining conditioning mass",call.=FALSE)
    crossprod(sweep(W,2L,total,"/"),Y)[lookup]
  }
  only.x <- only.x2 <- integer()
  leave <- matrix(0,length(targets),n)
  for (i in seq_len(n)) {
    shift.x <- abs(plan$x-plan$x[i])<=cache$rx
    shift.y <- abs(plan$y-plan$y[i])<=cache$ry
    if (two) {
      shift.x2 <- abs(plan$x2-plan$x2[i])<=cache$rx2
      only.x <- which(shift.x & !shift.x2)
      only.x2 <- which(!shift.x & shift.x2)
      shift.x <- shift.x & shift.x2
    }
    leave[,i] <- 2*value(main,i,shift.x,shift.y,only.x,only.x2)-
      value(wide,i,shift.x,shift.y,only.x,only.x2)
  }
  if(any(!is.finite(leave)))stop("nonfinite adaptive delete-one conditional fit",call.=FALSE)
  -sqrt((n-1)/n)*(leave-rowMeans(leave))
}

