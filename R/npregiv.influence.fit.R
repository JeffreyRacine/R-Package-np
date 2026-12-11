# Fit-time SEs require every training row. Propagate a block of donor
# columns through the fitted path, sharing the level solve and primal states
# across all requested levels, partials and external sites.
.np_iv_if_factor <- function(W, Z, rhs, penalty) {
  A <- W %*% Z
  diag(A) <- diag(A) + penalty
  condition <- rcond(A)
  if (!is.finite(condition) || condition < .Machine$double.eps)
    stop("IV inference cannot resolve the fitted Tikhonov system", call. = FALSE)
  factor <- qr(A, LAPACK=TRUE)
  list(factor=factor, a=drop(qr.coef(factor,rhs)))
}

.np_iv_if_forward <- function(s, train, evaluate, fit, cases, factorize) {
  y <- as.numeric(s$response)
  h <- s$path
  z <- .np_iv_plot_columns(s$design$z,s$design$x)
  ext <- !is.null(s$grid$zeval) || !is.null(s$grid$xeval)
  e <- if(ext) .np_iv_plot_columns(if(is.null(s$grid$zeval)) s$design$z else s$grid$zeval,
                                    if(is.null(s$grid$xeval)) s$design$x else s$grid$xeval)
  fields <- c("phi",if(ext)"phi.eval")
  last.slope <- .np_iv_if_last_slope(s, fit)
  target <- lapply(seq_along(fields),function(j) {
    if (last.slope) return(0L)
    partial <- if(j==1L) fit[["phi.deriv.1"]] else fit[["phi.deriv.eval.1"]]
    second <- if(j==1L) fit[["phi.deriv.2"]] else fit[["phi.deriv.eval.2"]]
    c(0L, if (!is.null(partial)) seq_len(ncol(as.matrix(partial))),
      if (!is.null(second)) -seq_len(ncol(as.matrix(second))))
  })
  initial <- train("w",h$bw.E.y.w)
  eyw <- drop(initial$level %*% y)
  Jw <- initial$score(y,FALSE,cases)
  rm(initial)
  # For training coordinates use the actual training operator. Right hand
  # sides for the level and all partials share this stage.
  stages <- function(Z, bw) if(ext) list(Z, evaluate(e,bw)) else list(Z)
  project <- function(op, v, J, g) {
    L <- op$rows(g)
    list(value=drop(L %*% v), score=op$score(v,g,cases) + L %*% J)
  }
  if(s$method=="Tikhonov") {
    W <- train("w",h$bw.E.phi.w)
    Z <- train("z",h$bw.E.E.phi.w.z)
    solve.state <- factorize(W$level,Z$level,eyw,h$alpha.iter)
    a <- solve.state$a
    phi <- drop(Z$level %*% a)
    dZ <- Z$score(a,FALSE,cases)
    da <- qr.coef(solve.state$factor,Jw - W$score(phi,FALSE,cases) - W$level %*% dZ)
    ops <- stages(Z,h$bw.E.E.phi.w.z)
    out <- lapply(seq_along(ops),function(j)
      lapply(target[[j]],function(g) {
        if(j==1L && g==0L) return(list(value=phi, score=dZ + Z$level %*% da))
        project(ops[[j]],a,da,g)
      }))
  } else {
    cstep <- s$controls$constant
    smooth <- s$controls$smooth.residuals
    nested <- identical(s$controls$start.from,"EEywz")
    fixed <- !is.null(s$controls$starting.values)
    source <- if(fixed) as.numeric(s$controls$starting.values) else if(nested) eyw else y
    zero <- matrix(0,length(y),length(cases))
    Jsource <- if(!fixed && nested) Jw else zero
    ops <- stages(train("z",h$bw.E.y.z),h$bw.E.y.z)
    out <- lapply(seq_along(ops),function(j) lapply(target[[j]],function(g)
      if(fixed && j==1L && g==0L) list(value=source,score=zero)
      else project(ops[[j]],source,Jsource,g)))
    for (i in seq_len(h$norm.index)) {
      state <- out[[1L]][[1L]]
      W <- train("w",h$bw.resid.w[i,])
      input <- if(smooth) y-state$value else state$value
      part <- W$score(input,FALSE,cases)
      r <- drop(W$level %*% input)
      if(!smooth) r <- eyw-r
      Jr <- (if(smooth) part else Jw-part) - W$level %*% state$score
      bw <- h$bw.resid.fitted.w.z[i,]
      ops <- stages(train("z",bw),bw)
      for(j in seq_along(ops)) for(t in seq_along(target[[j]])) {
        update <- project(ops[[j]],r,Jr,target[[j]][t])
        out[[j]][[t]]$value <- out[[j]][[t]]$value + cstep*update$value
        out[[j]][[t]]$score <- out[[j]][[t]]$score + cstep*update$score
      }
    }
  }
  output <- list()
  for(j in seq_along(fields)) {
    for(t in seq_along(target[[j]])) {
      g <- target[[j]][t]
      field <- if(!g) fields[j] else paste0(if(j==1L) "phi.deriv." else "phi.deriv.eval.", if(g<0L) 2L else 1L)
      ref <- fit[[field]]
      selected <- if(g) as.matrix(ref)[,abs(g)] else ref
      item <- out[[j]][[t]]
      if (!.np_iv_if_match(item$value,selected)) {
        if(g) next
        stop("IV influence calculation could not reproduce the fitted level",call.=FALSE)
      }
      variance <- rowSums(item$score^2)
      if(any(!is.finite(variance))) stop("IV case contributions are nonfinite",call.=FALSE)
      if(!g) { attributes(variance)<-attributes(ref); output[[field]]<-variance }
      else {
        if(is.null(output[[field]])) output[[field]]<-matrix(NA_real_,nrow(as.matrix(ref)),ncol(as.matrix(ref)),dimnames=dimnames(ref))
        output[[field]][,abs(g)]<-variance
      }
    }
  }
  output
}

.np_iv_if_fit_variance <- function(s, fit) {
  .np_iv_if_prepare(s, fit, seq_along(s$response), .np_iv_if_factor)
}
