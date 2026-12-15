# Frozen-design projections for one IV resample. Kernel sums carry only
# predictor-basis columns. Sample-size by sample-size arrays are unnecessary.
.np_iv_plot_stage <- function(x, at, h, degree, variable, dots, tikh = FALSE) {
  x <- as.data.frame(x)
  at <- as.data.frame(at)
  continuous <- vapply(x, is.numeric, logical(1))
  if (!any(continuous)) degree <- 0L
  # The original signed-kernel Tikhonov fitter can ridge an indefinite
  # local Gram. Its row construction, including rounding and ridge steps,
  # is part of the fitted estimator. Bound the number of cached weights.
  frozen.rows <- function(i) {
    if (tikh)
      return(do.call(.np_iv_tikh_rows, c(list(mydata.train=x,
        mydata.eval=at[i,,drop=FALSE], bws=h, p=degree,
        deriv=as.integer(variable != 0L), deriv.index=max(1L,variable)), dots)))
    .np_iv_glp_stage(x, at[i,,drop=FALSE], h, degree,
      as.integer(variable != 0L), max(1L,variable), dots, NULL, dense=TRUE, certify.response=TRUE)
  }
  bounded <- function(i) {
    stage <- .np_iv_row_stage(nrow(x), length(i), function(j) frozen.rows(i[j]),
                              list(remaining=65536L))
    function(y) drop(stage(as.matrix(y)))
  }
  canonical <- (tikh && degree > 0L && !is.null(dots$ckerorder) && dots$ckerorder > 2L) ||
    any(c("kernel.pow", "operator", "permutation.operator", "shrink") %in% names(dots))
  if (canonical) return(bounded(seq_len(nrow(at))))
  opts <- dots[intersect(names(dots), c("ckertype","ckerorder","ckerbound",
                           "ckerlb","ckerub","ukertype","okertype","bwtype","bwscaling"))]
  if (is.null(opts$ukertype)) opts$ukertype <- if (tikh) "aitchisonaitken" else "liracine"
  if (is.null(opts$okertype)) opts$okertype <- "liracine"
  kbw <- do.call(kbandwidth, c(list(bw = h, xdati = untangle(x), xnames = names(x)),opts))
  sum.rows <- function(y, operator = "normal") {
    .np_local_operator_ksum(kbw, x, at, operator, as.matrix(y),
                           where = "IV frozen projection")$ksum
  }
  if (!degree) {
    one <- rep(1, nrow(x))
    mass <- NZD(drop(sum.rows(one)))
    if (variable) {
      op <- rep("normal", ncol(x))
      op[which(continuous)[variable]] <- "derivative"
      dmass <- drop(sum.rows(one, op))/mass
      return(function(y) drop(sum.rows(y, op))/mass - dmass*drop(sum.rows(y))/mass)
    }
    return(function(y) drop(sum.rows(y))/mass)
  }
  degrees <- rep(degree, sum(continuous))
  basis <- W.lp(x, degree = degrees)
  partial <- if (variable) replace(integer(length(degrees)), variable, 1L)
  target <- W.lp(x, at, degree = degrees, gradient.vec = partial)
  dim.basis <- ncol(basis)
  ij <- which(upper.tri(diag(dim.basis), diag=TRUE), arr.ind=TRUE)
  gram.cols <- basis[, ij[,1L], drop=FALSE]*basis[, ij[,2L], drop=FALSE]
  gram <- sum.rows(gram.cols)
  # Kmat.lp uses undivided weights. The iterative GLP fit ordinarily
  # divides by the continuous bandwidth product. The distinction matters
  # when the local Gram is singular and an additive ridge is required.
  divided <- if (is.null(dots$bandwidth.divide)) !tikh else isTRUE(dots$bandwidth.divide)
  unit <- if (!divided && !identical(kbw$ckertype,"beta")) prod(h[continuous]) else 1
  gram <- gram*unit
  ridge <- npRidgeSequenceAdditive(n.train=nrow(x), cap=1)
  I <- diag(dim.basis)
  # Reconstitute the packed Gram only for the current panel. Keep the
  # original conditioning screen and exact repair for ambiguous cells.
  packed <- matrix(0L,dim.basis,dim.basis)
  packed[ij] <- packed[cbind(ij[,2L],ij[,1L])] <- seq_len(nrow(ij))
  weights <- target
  uncertain <- logical(nrow(at))
  width <- max(1L, min(512L, floor(65536 / dim.basis^2)))
  for (rows in .np_iv_chunks(seq_len(nrow(at)),width)) {
    cells <- array(t(gram[rows,as.vector(packed),drop=FALSE]),
                   c(dim.basis,dim.basis,length(rows)))
    factor.at <- .np_iv_factor_at(cells,ridge,I)
    for (i in seq_along(rows)) {
      j <- rows[i]
      fac <- factor.at(i)
      if (is.null(fac) || fac$ridge != 0 ||
          norm(cells[,,i],"1") * norm(fac$inverse,"1") *
          .Machine$double.eps > 1e-7) {
        uncertain[j] <- TRUE
        next
      }
      weights[j,] <- drop(fac$inverse %*% target[j,])
    }
  }
  idx <- which(uncertain)
  if (length(idx)) repair <- bounded(idx)
  function(y) {
    value <- rowSums(weights * sum.rows(as.numeric(y)*basis)) * unit
    if (length(idx)) value[idx] <- repair(y)
    value
  }
}

# The regularized product of the two non-symmetric smoothing operators is
# solved by restarted GMRES. Verify the residual on the original equation.
.np_iv_plot_solve <- function(A, b, target=NULL, cycles=NULL, shift=NULL) {
  n <- length(b)
  x <- numeric(n)
  if (is.null(target)) target <- 32*.Machine$double.eps^.8 * max(1,sqrt(sum(b^2)))
  width <- min(n,40L)
  if (is.null(cycles)) cycles <- max(12L,ceiling(n/width))
  for (cycle in seq_len(cycles)) {
    r <- b - A(x)
    beta <- sqrt(sum(r*r))
    if (beta <= target) return(x)
    V <- matrix(0,n,width+1L)
    H <- matrix(0,width+1L,width)
    V[,1L] <- r/beta
    rhs <- c(beta,numeric(width))
    for (j in seq_len(width)) {
      idx <- seq_len(j)
      space <- V[,idx,drop=FALSE]
      v <- A(V[,j])
      coeff <- drop(crossprod(space,v))
      v <- v-drop(space%*%coeff)
      extra <- drop(crossprod(space,v))
      v <- v-drop(space%*%extra)
      H[idx,j] <- coeff+extra
      H[j+1L,j] <- sqrt(sum(v*v))
      rows <- seq_len(j+1L)
      small <- if (is.null(shift)) qr(H[rows,idx,drop=FALSE]) else
        qr(H[rows,idx,drop=FALSE],tol=64*.Machine$double.eps)
      if (small$rank < j) break
      coef <- qr.coef(small,rhs[rows])
      if (j==width || H[j+1L,j]<.Machine$double.eps ||
          sqrt(sum(qr.resid(small,rhs[rows])^2)) <= target) {
        x <- x + drop(space %*% coef)
        break
      }
      V[,j+1L] <- v/H[j+1L,j]
    }
  }
  residual <- sqrt(sum((b-A(x))^2))
  if ((!is.null(shift) && !is.finite(residual)) || residual > target) {
    if (!is.null(shift))
      stop(sprintf(paste0("matrix-free Tikhonov did not converge at alpha=%.17g ",
                          "(relative residual %.3g after %d cycles)"),
                   shift, residual/sqrt(sum(b^2)), cycles), call.=FALSE)
    stop("the frozen Tikhonov equation could not be resolved to numerical precision",call.=FALSE)
  }
  x
}

.np_iv_plot_local_fit <- function(s, ze, xe, gradient, partial) {
  if (!is.null(s[["finite"]])) return(.np_iv_ad_local(.np_iv_fd_plot_fit(s,ze,xe,gradient)))
  if (!is.null(s[["selection"]])) return(.np_iv_ad_local(.np_iv_ad_plot(s,ze,xe,gradient,partial)))
  z <- .np_iv_plot_columns(s$design$z,s$design$x)
  w <- .np_iv_plot_columns(s$design$w,s$design$x)
  e <- .np_iv_plot_columns(ze,xe)
  names(e) <- names(z)
  y <- as.numeric(s$response)
  d <- s$smoothing$degree
  path <- s$path
  ctrl <- s$controls
  stage <- function(x,at,h,v=0L,tikh=FALSE)
    .np_iv_plot_stage(x,at,h,d,v,s$dots,tikh)
  if (.np_iv_ranked(s)) {
    owner <- .np_iv_rank_owner(d)
    stage <- function(x,at,h,v=0L,tikh=FALSE) {
      f <- owner$stage(x,at,h,as.integer(v!=0L),list(remaining=0L))
      function(y) drop(f(y))
    }
  }
  v <- if (gradient) partial else 0L
  if (identical(s$method,"Tikhonov")) {
    W <- stage(w,w,path$bw.E.phi.w,tikh=TRUE)
    Z <- stage(z,z,path$bw.E.E.phi.w.z,tikh=TRUE)
    G <- stage(z,e,path$bw.E.E.phi.w.z,v,tikh=TRUE)
    rhs <- stage(w,w,path$bw.E.y.w)(y)
    a <- .np_iv_plot_solve(function(b) path$alpha.iter*b + W(Z(b)),rhs)
    return(list(phi=Z(a),estimate=G(a)))
  }
  direct <- identical(s$family,"npregivderiv")
  if (direct) {
    # Direct derivative initialization and residual smoothing use the fitted
    # regression contract (including its actual basis and kernel).
    reg <- function(bw,x,at,v=0L) function(y) {
      out <- .np_regression_direct(bw,x,as.numeric(y),at,gradients=as.logical(v))
      if (v) out$grad[,v] else out$mean
    }
    init <- reg(path$E.y.w,w,w)
    start <- reg(path$E.y.z,z,z,1L)
    start.eval <- reg(path$E.y.z,z,e,1L)
    residual <- reg(path$residual.w,w,w)
    marginal <- path$marginal
    make.adjoint <- function(at) {
      k <- kbandwidth(marginal,xdati=untangle(z),xnames=names(z))
      one <- rep(1,nrow(z))
      sums <- function(ky,rhs,op) drop(.np_local_operator_ksum(ky,z,at,op,
                                   as.matrix(rhs),where="IV derivative adjoint")$ksum)/nrow(z)
      f <- sums(k,one,"normal")
      Fz <- sums(k,one,"integral")
      args <- .np_iv_deriv_adjoint_dots(s$dots)
      ky <- do.call(kbandwidth,c(list(bw=marginal,xdati=untangle(z),xnames=names(z)),args))
      function(rhs) (Fz*mean(rhs)-sums(ky,rhs,"integral"))/NZD(f)
    }
    update <- make.adjoint(z)
    update.eval <- if(gradient) make.adjoint(e)
    integral <- .np_iv_integrator(z[[1L]])
    level <- function(slope) drop(integral(as.matrix(slope)))+mean(y)
    steps <- path$num.iterations
  } else {
    init <- stage(w,w,path$bw.E.y.w)
    start <- stage(z,z,path$bw.E.y.z)
    start.eval <- stage(z,e,path$bw.E.y.z,v)
    level <- identity
    steps <- path$norm.index
  }
  nested <- identical(ctrl$start.from,"EEywz")
  initial.y <- if (nested || !ctrl$smooth.residuals) init(y)
  source <- if(nested) initial.y else y
  fixed <- !is.null(ctrl$starting.values)
  state <- if(fixed) as.numeric(ctrl$starting.values) else start(source)
  if (!direct || gradient) {
    if (direct && fixed && !identical(as.numeric(e[[1L]]),as.numeric(z[[1L]])))
      stop("starting.values with a separate zeval grid is not supported for npregivderiv")
    value <- if (!fixed) start.eval(source) else if(direct) state else start.eval(state)
  }
  for(j in seq_len(steps)) {
    if (!direct) {
      if(j==1L || !identical(path$bw.resid.w[j,],path$bw.resid.w[j-1L,]))
        residual <- stage(w,w,path$bw.resid.w[j,])
      if(j==1L || !identical(path$bw.resid.fitted.w.z[j,],path$bw.resid.fitted.w.z[j-1L,])) {
        update <- stage(z,z,path$bw.resid.fitted.w.z[j,])
        update.eval <- stage(z,e,path$bw.resid.fitted.w.z[j,],v)
      }
    }
    fitted <- level(state)
    r <- if(ctrl$smooth.residuals) residual(y-fitted) else initial.y-residual(fitted)
    state <- state + ctrl$constant*update(r)
    if (!direct || gradient) value <- value+ctrl$constant*update.eval(r)
  }
  if (direct && !gradient)
    value <- .np_iv_plot_integrated(z[[1L]],state,y,e[[1L]])
  list(phi=level(state),estimate=value)
}

