# Linear storage. Compression changes arithmetic reuse, never the empirical law.
.np_exog_partition <- function(a, compress) {
  n <- nrow(a)
  id <- if (compress) .np_exog_codes(as.data.frame(a)) else seq_len(n)
  at <- if (compress) which(!duplicated(id)) else id
  list(id=id, at=at, count=as.double(tabulate(id)), grouped=length(at)<n)
}

.np_exog_sum <- function(x, g) {
  if (g$grouped) rowsum(x,g$id,reorder=FALSE) else x
}

.np_exog_expand <- function(x, g) {
  if (g$grouped) x[g$id,,drop=FALSE] else x
}

.np_exog_panel <- function(n) {
  min(128L, max(1L, floor(n/2)), max(1L, floor(.np_exog_chunk()/n)))
}

.np_exog_dist2 <- function(x, i) {
  d <- outer(x[i,1L], x[,1L], "-")^2
  if (ncol(x)>1L)
    for (j in 2:ncol(x)) d <- d + outer(x[i,j], x[,j], "-")^2
  d
}

.np_exog_tile <- function(n, width=.np_exog_panel(n)) {
  starts <- seq.int(1L,n,by=width)
  lapply(starts, function(i) seq.int(i,min(n,i+width-1)))
}

.np_exog_assign <- function(ids, size) {
  cut <- floor((0:size)*as.double(length(ids))/size)
  lapply(seq_len(size), function(i) ids[cut[i]+seq_len(cut[i+1L]-cut[i])])
}

# Install a single invocation-local state, without serializing a function or
# caller environment. The MPI transport has an aggregate input limit.
.np_exog_stage <- function(model, size, session) {
  send <- function(value,part,parts) {
    session$exchange(lapply(seq_len(size), function(i)
      list(owner=i-1L, type="wild.stage", ids=integer(), value=value,
           part=part, parts=parts)))
    invisible(NULL)
  }
  if (size==1L) return(send(model,0L,0L))
  buf <- serialize(model,NULL,xdr=FALSE)
  width <- floor(8*.np_exog_chunk()/size)
  chunks <- ceiling(length(buf)/width)
  for (j in seq_len(chunks)) {
    ids <- seq.int(1+(j-1)*width,min(length(buf),j*width))
    send(buf[ids],j,chunks)
  }
  invisible(NULL)
}

.np_exog_wild_task <- function(a,rank,state) {
  ans <- list(rank=rank,ids=a$ids)
  if (a$type=="wild.stage") {
    if (!a$parts) {
      state$model <- a$value
    } else {
      if (a$part==1L) {
        state$model <- NULL
        state$staged <- vector("list",a$parts)
      }
      state$staged[[a$part]] <- a$value
      if (a$part==a$parts) {
        state$model <- unserialize(do.call(c,state$staged))
        state$staged <- NULL
      }
    }
    return(ans)
  }
  model <- state$model
  if (is.null(model)) stop("missing exogeneity calculation")
  if (a$type=="wild.aicc") {
    ans$loss <- .np_exog_ll_loss(model,a$ids)
  } else if (a$type=="wild.fit") {
    if (length(a$ids)) ans$fit <- .np_exog_ll_fit(model,a$ids,a$scale)
  } else if (a$type=="wild.diag") {
    if (length(a$ids)) ans$values <- .np_exog_hlr_diag(model,a$ids)
  } else if (a$type=="wild.draw") {
    if (length(a$ids)) {
      if (!identical(dim(a$xi),c(model$n,length(a$ids)))) stop("invalid multiplier panel")
      ans$values <- if (model$paired) .np_exog_hlr_score(model,a$xi) else
        .np_exog_ll_score(model,model$fit+model$e*a$xi)
    }
  } else stop("unknown exogeneity calculation")
  ans
}

.np_exog_wild <- function(y,z,w,x,method,statistic,B,seed,control,size,session,rule) {
  n <- length(y)
  paired <- method=="hsiao-li-racine"
  if (ncol(z)!=1L || ncol(w)!=1L || !is.numeric(z[[1L]]) || !is.numeric(w[[1L]]))
    stop("supply one numeric column each for z and w or explicitly choose ",
         "song-yuan or blundell-horowitz for factor or multivariate inputs")
  if (paired && !length(control)) control <- list(scale="range")
  if (paired && !identical(names(control),"scale"))
    stop("Paired HLR requires control = list(scale = 'as-is') or list(scale = 'range')")
  if (!paired) {
    if (length(control)) stop("Lapenta-Lavergne takes no extra controls")
    if (rule=="original" && !is.null(x))
      stop("use refined calibration for the Lapenta-Lavergne control extension")
    if (rule=="refined" && (is.null(x) || ncol(x)!=1L || !is.numeric(x[[1L]])))
      stop("refined Lapenta-Lavergne requires one numeric control")
  }
  if (all(w[[1L]]==z[[1L]]))
    warning("identical z and w give no excluded instrument variation",call.=FALSE)
  if (length(unique(w[[1L]]))==2L)
    warning("binary w limits the identifying content of this moment",call.=FALSE)
  if (!is.finite(diff(range(as.double(y)))) || max(y)==min(y))
    stop("unresolved response variation")
  if (n>.np_exog_chunk()) stop("one multiplier vector exceeds the exogeneity packet budget")
  if (paired && B+1>floor(.Machine$integer.max/2))
    stop("joint calibration exceeds the score vector indexing budget")
  compress <- .np_profile_enabled()
  y <- as.double(y)
  z <- as.double(z[[1L]])
  w <- as.double(w[[1L]])
  model <- if (paired) {
    scale <- .np_exog_choice(control[["scale"]], c("as-is","range"), "scale")
    .np_exog_hlr(y,z,w,x,scale,compress,size,session)
  } else .np_exog_ll(y,z,w,x,statistic,compress,size,session)
  model$paired <- paired
  model$n <- n
  .np_exog_stage(model,size,session)
  observed <- if (paired) .np_exog_hlr_score(model,NULL) else
    .np_exog_ll_score(model,matrix(y,ncol=1L))
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope),add=TRUE)
  .np_rng_scope_seed(scope,seed)
  progress <- .np_progress_activity_begin(B,"Exogeneity","Multipliers")
  completed <- FALSE
  on.exit(.np_progress_activity_end(progress,completed),add=TRUE)
  # The observed scores participate in the joint normalization.
  if (paired) {
    scores <- matrix(NA_real_,2L,B+1L)
    scores[,1L] <- observed
  }
  done <- exceed <- 0L
  work <- integer(size)
  width <- min(64*size,floor(.np_exog_chunk()/n))
  while (done<B) {
    count <- min(width,B-done)
    xi <- if (paired) stats::rnorm(n*count) else {
      u <- stats::runif(n*count)
      ifelse(u<=(5+sqrt(5))/10,(1-sqrt(5))/2,(1+sqrt(5))/2)
    }
    dim(xi) <- c(n,count)
    ranges <- .np_exog_assign(seq_len(count),size)
    packets <- lapply(seq_len(size),function(k) {
      j <- ranges[[k]]
      list(owner=k-1L,type="wild.draw",ids=as.integer(done+j),xi=xi[,j,drop=FALSE])
    })
    answers <- session$exchange(packets)
    for (a in answers) {
      m <- length(a$ids)
      if (!m) next
      if (length(a$values)!=m*(1L+paired) || any(!is.finite(a$values)))
        stop("invalid bootstrap score")
      work[a$rank+1L] <- work[a$rank+1L]+m
      if (paired) scores[,1L+a$ids] <- a$values
      else exceed <- exceed + sum(a$values>=observed)
    }
    done <- done+count
    .np_progress_activity_step(progress,done,"Multipliers")
  }
  if (sum(work)!=B) stop("incomplete multiplier assignment")
  if (paired) {
    centered <- scores-rowMeans(scores)
    s <- sqrt(rowMeans(centered^2))
    if (any(!is.finite(s) | s<=0)) stop("degenerate joint score")
    standardized <- centered/s
    maxima <- pmax(standardized[1L,],standardized[2L,])
    if (any(!is.finite(maxima))) stop("nonfinite joint score")
    model$calibration$components <- c(broad=observed[1L],fine=observed[2L])
    model$calibration$standardized <- standardized[,1L]
    observed <- maxima[1L]
    exceed <- sum(maxima[-1L]>=observed)
  }
  completed <- TRUE
  label <- if (paired) "Paired" else toupper(statistic)
  name <- if (paired) "Hsiao-Li-Racine inspired Paired Gaussian" else
    paste("Lapenta-Lavergne",label,"reconstruction")
  list(statistic=stats::setNames(as.numeric(observed),label),
       method=paste("Experimental",name,rule,"test"),
       p.value=(1+exceed)/(B+1), support=model$support,
       rows.by.rank=model$work,
       calibration=c(model$calibration,list(rule=rule, B=B, seed=seed,
         exceed=exceed, resolution=1/(B+1), multipliers.by.rank=work,
         multiplier=if (paired) "Gaussian" else "centered Mammen")))
}
