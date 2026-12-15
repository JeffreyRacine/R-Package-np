# Descriptive empirical diagnostics only. The raw table is neither the
# fitted kernel map nor a test of population identification.
.np_iv_profile_keys <- function(data) {
  if (!ncol(data)) return(rep.int("",nrow(data)))
  do.call(paste,c(unname(lapply(data,as.integer)),list(sep="/")))
}

.np_iv_effect_support <- function(s) {
  schema <- s[["effects"]]
  if (is.null(schema)) return(NULL)
  d <- s$design
  z <- if (is.null(d$x)) as.data.frame(d$z) else data.frame(d$z,d$x)
  w <- if (is.null(d$x)) as.data.frame(d$w) else data.frame(d$w,d$x)
  keys <- function(a) .np_iv_profile_keys(a[schema$categorical])
  codes <- keys(z)
  levels <- unique(codes)
  K <- length(levels)
  counts <- tabulate(match(codes,levels),nbins=K)
  observed <- function(a) match(keys(a),levels)
  discrete <- length(schema$categorical)==ncol(z) && all(vapply(w,is.factor,logical(1L)))
  rank <- NA_integer_
  nw <- NA_integer_
  V <- NULL
  if (discrete) {
    j <- .np_iv_profile_keys(w)
    nw <- length(unique(j))
    # Only the small-table diagnostic is optional. Fitting, prediction
    # and reporting observed profiles are independent of this budget.
    if (as.double(nw)*K<=65536) {
      row <- match(j,unique(j))
      P <- matrix(tabulate(row+nw*(observed(z)-1L),nbins=nw*K),nw,K)
      decomp <- svd(P/rowSums(P),nu=0L)
      keep <- decomp$d>max(nw,K)*.Machine$double.eps*max(decomp$d)
      rank <- sum(keep)
      V <- decomp$v[,keep,drop=FALSE]
    }
  }
  # A contrast is estimable exactly when its projection on the row
  # space is the contrast itself. Never form a K by K projector.
  test <- function(high,low) {
    yes <- !is.na(high) & !is.na(low)
    result <- rep.int(NA,length(high))
    if (is.null(V) || !any(yes)) return(result)
    for (i in .np_iv_chunks(which(yes),32L)) {
      delta <- V[high[i],,drop=FALSE]-V[low[i],,drop=FALSE]
      residual <- -tcrossprod(delta,V)
      upper <- cbind(seq_along(i),high[i])
      lower <- cbind(seq_along(i),low[i])
      residual[upper] <- residual[upper]+1
      residual[lower] <- residual[lower]-1
      result[i] <- sqrt(rowSums(residual^2)) < 128*max(K,nw)*.Machine$double.eps
    }
    result
  }
  profiles <- z[!duplicated(codes),schema$categorical,drop=FALSE]
  effects <- lapply(seq_along(profiles),function(j) {
    frames <- npCategoricalFirstDifferenceFrames(profiles,j,"IV support")
    a <- .np_iv_profile_keys(frames$upper)
    b <- .np_iv_profile_keys(frames$lower)
    upper <- match(a,levels)
    lower <- match(b,levels)
    data.frame(upper.count=ifelse(is.na(upper),0L,counts[upper]),
               lower.count=ifelse(is.na(lower),0L,counts[lower]),
               estimable=test(upper,lower))
  })
  names(effects) <- schema$labels[schema$categorical]
  list(profiles=profiles,counts=counts,instrument.profiles=nw,
       rank=rank,contrasts=effects)
}
