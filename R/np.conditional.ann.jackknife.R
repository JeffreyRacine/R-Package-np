# Removing another observation can change a donor's kth neighbour only to
# its next distance. Store those two kernel evaluations per donor and axis.
.np_conditional_ann_delete_layers <- function(plan, donors) {
  n <- length(plan$x)
  if (any(plan$rank+2L>n))stop("conditional adaptive deletion exceeds the remaining neighbour count",call.=FALSE)
  next.donors <- donors
  next.donors$rx <- .np_marginal_nn_radius(sort(plan$x),plan$x,plan$rank[1L]+2L)
  next.donors$ry <- .np_marginal_nn_radius(sort(plan$y),plan$y,plan$rank[2L]+2L)
  make <- function(scale) list(original=.np_conditional_ann_layer(plan,donors,scale,contributions=TRUE),
                               next.radius=.np_conditional_ann_layer(plan,next.donors,scale,contributions=TRUE))
  list(rx=donors$rx,ry=donors$ry,main=make(1),wide=make(sqrt(2)))
}

.np_conditional_ann_delete_factor <- function(plan,cache,targets) {
  n <- length(plan$x)
  ix <- plan$index[targets,1L]; iy <- plan$index[targets,2L]
  gx <- unique(ix); gy <- unique(iy)
  lookup <- cbind(match(ix,gx),match(iy,gy))
  layers <- function(layer) {
    list(w=layer$original$w[,gx,drop=FALSE],w.next=layer$next.radius$w[,gx,drop=FALSE],
         y=layer$original$y[,gy,drop=FALSE],y.next=layer$next.radius$y[,gy,drop=FALSE])
  }
  main <- layers(cache$main); wide <- layers(cache$wide)
  value <- function(layer,i,shift.x,shift.y) {
    W <- layer$w; Y <- layer$y
    if (any(shift.x)) W[shift.x,] <- layer$w.next[shift.x,,drop=FALSE]
    if (any(shift.y)) Y[shift.y,] <- layer$y.next[shift.y,,drop=FALSE]
    W[i,] <- 0
    total <- colSums(W)
    if(any(!is.finite(total)) || any(total<=0))
      stop("adaptive delete-one conditional fit has zero remaining conditioning mass",call.=FALSE)
    crossprod(sweep(W,2L,total,"/"),Y)[lookup]
  }
  leave <- matrix(0,length(targets),n)
  for (i in seq_len(n)) {
    shift.x <- abs(plan$x-plan$x[i])<=cache$rx
    shift.y <- abs(plan$y-plan$y[i])<=cache$ry
    leave[,i] <- 2*value(main,i,shift.x,shift.y)-value(wide,i,shift.x,shift.y)
  }
  if(any(!is.finite(leave)))stop("nonfinite adaptive delete-one conditional fit",call.=FALSE)
  -sqrt((n-1)/n)*(leave-rowMeans(leave))
}

