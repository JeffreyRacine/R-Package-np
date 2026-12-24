# Conditional scalar direct IV for observed categorical X strata.
# Each scalar path retains its own grid, anchor, operators and tuning.
.np_iv_strata_layout <- function(d,grid) {
  x <- .np_iv_predictor_frame(d$x,"x")
  z <- .np_iv_predictor_frame(d$z,"z")
  n <- nrow(z)
  external <- !is.null(grid$zeval) || !is.null(grid$xeval)
  ex <- if (is.null(grid$xeval)) x else as.data.frame(grid$xeval)
  ez <- if (is.null(grid$zeval)) z else as.data.frame(grid$zeval)
  continuous <- vapply(x,is.numeric,logical(1L))
  cell <- x[!continuous]
  if (!n || nrow(x)!=n || NROW(d$w)!=n || anyNA(x) || anyNA(z) ||
      !ncol(cell) || !all(vapply(cell,is.factor,logical(1L))))
    stop("Direct conditional IV requires complete, aligned categorical x",call.=FALSE)
  if (!nrow(ez) || !(z %~% ez) || anyNA(ez) || nrow(ex)!=nrow(ez))
    stop("Supply corresponding complete zeval and xeval rows",call.=FALSE)
  if (any(continuous) && (!(x %~% ex) || anyNA(ex)))
    stop("Supply matching complete conditional IV controls",call.=FALSE)
  profile <- .np_iv_profile_keys(cell)
  group <- match(profile,unique(profile))
  train <- unname(split(seq_len(n),group))
  g <- if (external) group[.np_iv_fd_query(cell,ex[!continuous])] else group
  query <- unname(split(seq_along(g),factor(g,levels=seq_along(train)),drop=FALSE))
  list(train=train,query=query,external=external,ez=ez,ex=ex,x=x,z=z,continuous=continuous)
}

.np_iv_strata_new <- function(args,dots,call,start) {
  d <- args[c("z","w","x")]
  grid <- args[intersect(c("zeval","xeval"),names(args))]
  layout <- .np_iv_strata_layout(d,grid)
  y <- args$y
  w <- .np_iv_predictor_frame(d$w,"w")
  n <- nrow(layout$z)
  if (!is.numeric(y) || NCOL(y)!=1L || NROW(y)!=n || any(!is.finite(y)))
    stop("Supply one finite IV response per row",call.=FALSE)
  if (!is.null(args$weval) && !identical(.np_iv_predictor_frame(args$weval,"w"),w))
    stop("weval cannot differ from the training instruments",call.=FALSE)
  fixed <- args$starting.values
  if (!is.null(fixed) && (!is.numeric(fixed) || !is.null(dim(fixed)) ||
       length(fixed)!=n || any(!is.finite(fixed))))
    stop("Supply one finite starting slope per training row",call.=FALSE)
  for (i in layout$train) if (length(unique(layout$z[[1L]][i]))<2L)
    stop("Each observed IV stratum needs at least two distinct z values",call.=FALSE)
  common <- args[setdiff(names(args),c("x","xeval","weval","zeval"))]
  fits <- lapply(seq_along(layout$train),function(h) {
    i <- layout$train[[h]]
    j <- layout$query[[h]]
    a <- common
    a$y <- y[i]
    a$z <- layout$z[i,,drop=FALSE]
    a$w <- w[i,,drop=FALSE]
    if (!is.null(fixed)) a$starting.values <- fixed[i]
    if (layout$external && length(j)) a$zeval <- layout$ez[j,,drop=FALSE]
    if (any(layout$continuous)) {
      a$x <- layout$x[i,layout$continuous,drop=FALSE]
      if (layout$external && length(j)) a$xeval <- layout$ex[j,layout$continuous,drop=FALSE]
    }
    .np_iv_ad_call("npregivderiv",call,a,dots)
  })
  children <- lapply(fits,function(f) {
    u <- f[["iv.record"]]
    u$grid <- list()
    u
  })
  first <- children[[1L]]
  controls <- first$controls
  controls$constant <- args$constant
  controls$starting.values <- fixed
  choices <- lapply(children,"[[","selection")
  selection <- list(method=first$method,rule=first$selection$rule,
    value=vapply(choices,function(a)as.numeric(a$value),numeric(1L)),
    strata=choices)
  s <- list(version=1L,family="npregivderiv",response=y,design=d,grid=grid,
    dots=dots,smoothing.spec=first$smoothing.spec,smoothing=first$smoothing,
    controls=controls,method=first$method,regularization=selection$rule,
    selection=selection,nmulti=first$nmulti,strata=list(version=1L,records=children))
  .np_iv_strata_join(s,call,fits,layout,start)
}

.np_iv_strata_child <- function(s,layout,h) {
  u <- s$strata$records[[h]]
  j <- layout$query[[h]]
  u$response <- s$response[layout$train[[h]]]
  if (isTRUE(s$selection[["response.replaced"]])) u$selection$response.replaced <- TRUE
  if (layout$external && length(j)) u$grid <- list(zeval=layout$ez[j,,drop=FALSE])
  if (layout$external && length(j) && any(layout$continuous))
    u$grid$xeval <- layout$ex[j,layout$continuous,drop=FALSE]
  structure(u,class=c("npregivderivbandwidth","npivbandwidth"))
}

.np_iv_strata_fit <- function(s,call,flags,start,cases) {
  layout <- .np_iv_strata_layout(s$design,s$grid)
  owned <- logical(length(s$response))
  owned[cases] <- TRUE
  fits <- lapply(seq_along(layout$train),function(h) {
    u <- .np_iv_strata_child(s,layout,h)
    donors <- which(owned[layout$train[[h]]])
    .np_iv_ad_fit(u,call,flags,start,cases=donors)
  })
  .np_iv_strata_join(s,call,fits,layout,start)
}

.np_iv_strata_join <- function(s,call,fits,layout,start) {
  scatter <- function(field,groups) {
    v <- numeric(sum(lengths(groups)))
    for (h in seq_along(groups)) {
      i <- groups[[h]]
      if (!length(i)) next
      x <- fits[[h]][[field]]
      if (length(x)!=length(i)) stop("Direct IV stratum returned inconsistent rows")
      v[i] <- x
    }
    v
  }
  ans <- list(y=s$response,call=call,z=data.frame(layout$z,layout$x),x=layout$x,
    w=data.frame(s$design$w,layout$x),xeval=layout$ex,zeval=data.frame(layout$ez,layout$ex),
    trainiseval=!layout$external,method=s$method,selection=s$selection,
    smoothing.spec=s$smoothing.spec,nmulti=s$nmulti,regularization=s$regularization,
    bws=list(strata=lapply(fits,"[[","bws")),iv.record=unclass(s))
  if (any(layout$continuous)) ans$conditional.support <- list(
    strata=lapply(fits,"[[","conditional.support"))
  ans$weval <- ans$w
  ans$stage.specs <- list(strata=lapply(fits,"[[","stage.specs"))
  if (s$method=="tikhonov") ans$alpha <- s$selection$value
  else ans$num.iterations <- as.integer(s$selection$value)
  fields <- c("phi","phi.prime")
  eval.fields <- paste0(fields,".eval")
  if (!is.null(fits[[1L]][["phi.se"]])) {
    ans$se <- TRUE
    fields <- c(fields,paste0(fields,".se"))
    eval.fields <- c(eval.fields,paste0(eval.fields,".se"))
  }
  for (key in c(fields,"starting.values.phi","starting.values.phi.prime"))
    ans[[key]] <- scatter(key,layout$train)
  if (layout$external) for (key in eval.fields)
    ans[[key]] <- scatter(key,layout$query)
  ans[names(s$metadata)] <- s$metadata
  ans$ptm <- proc.time()-start
  class(ans) <- s$family
  ans
}

.np_iv_strata_hat <- function(s,zeval,xeval,order) {
  if (order>1L) stop("Use order zero or one for a direct scalar IV fit",call.=FALSE)
  layout <- .np_iv_strata_layout(s$design,list(zeval=zeval,xeval=xeval))
  n <- length(s$response)
  m <- nrow(layout$ez)
  active <- which(lengths(layout$query)>0L)
  pieces <- lapply(active,function(h) {
    u <- .np_iv_strata_child(s,layout,h)
    .np_iv_prepare(u,s$family,u$grid$zeval,u$grid$xeval,order,1L)
  })
  action <- function(v,t=FALSE,offset=FALSE) {
    v <- .np_iv_rhs(v,if (t) m else n)
    out <- matrix(0,if (t) n else m,ncol(v))
    for (r in seq_along(active)) {
      h <- active[r]
      i <- layout$train[[h]]
      j <- layout$query[[h]]
      op <- pieces[[r]]
      if (t) out[i,] <- op$transpose(v[j,,drop=FALSE])
      else out[j,] <- if (offset) op$offset() else op$apply(v[i,,drop=FALSE])
    }
    colnames(out) <- colnames(v)
    out
  }
  structure(list(apply=action,transpose=function(v) action(v,TRUE),
    offset=function() drop(action(numeric(n),offset=TRUE)),n=n,m=m,family=s$family),
    class="npivoperator")
}

# An observed modal stratum has a complete scalar fitting record. Keep the
# original order within that group and use the existing scalar plot methods.
.np_iv_strata_curve <- function(fit,supplied) {
  s <- fit[["iv.record"]]
  layout <- .np_iv_strata_layout(s$design,list())
  if (length(layout$train)>1L && any(supplied[["bootstrap"]] %in% c("fixed","geom")))
    stop("A conditional IV slice cannot preserve full chronological blocks",call.=FALSE)
  h <- which.max(lengths(layout$train))
  i <- layout$train[[h]]
  u <- .np_iv_strata_child(s,layout,h)
  child <- list(iv.record=unclass(u),iv.path=u$path,call=fit$call,
    z=u$design$z,w=u$design$w,y=u$response,trainiseval=TRUE,
    smoothing.spec=u$smoothing.spec,method=u$method,regularization=u$regularization,
    selection=u$selection,iv.conditioning=as.list(layout$x[i[1L],,drop=FALSE]))
  if (any(layout$continuous)) {
    child$conditional.support <- fit$conditional.support$strata[[h]]
    child$iv.conditioning <- as.list(layout$x[i[1L],!layout$continuous,drop=FALSE])
  }
  child$zeval <- child$z
  child$weval <- child$w
  if (u$method=="tikhonov") child$alpha <- u$selection$value
  else child$num.iterations <- u$selection$value
  for (key in intersect(names(fit),c("phi","phi.prime","phi.se","phi.prime.se",
                                     "starting.values.phi","starting.values.phi.prime")))
    child[[key]] <- fit[[key]][i]
  class(child) <- s$family
  child
}
