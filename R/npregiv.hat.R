# A stage accepts columns of right-hand sides. Its numerical transpose
# multiplies by the transpose of exactly the same discrete smoothing rows.
.np_iv_rhs <- function(x, n) {
  x <- as.matrix(x)
  if (!is.numeric(x) || nrow(x) != n || !ncol(x) || any(!is.finite(x)))
    stop("right-hand sides must be finite numeric columns with ", n, " rows",
         call. = FALSE)
  x
}

# Public weights may run independently, or under a fit or plot owner.
# Stage closures consult only the current call, never a saved progress state.
.np_iv_hat_pulse <- function(...) {
  pulse <- .np_progress_runtime$iv_hat
  if (!is.null(pulse)) pulse(...)
  invisible(NULL)
}

.np_iv_hat_run <- function(label, expr) {
  previous <- .np_progress_runtime$iv_hat
  if (!is.null(previous)) {
    # A nested call can advance time, but cannot take over the row count.
    on.exit(.np_progress_runtime$iv_hat <- previous, add = TRUE)
    .np_progress_runtime$iv_hat <- function(...) previous()
    return(force(expr))
  }
  if (!is.null(.np_progress_registry$active_id) ||
      !is.null(.np_progress_runtime$fit_forward) || !.np_progress_enabled())
    return(force(expr))

  ok <- FALSE
  state <- .np_progress_begin(label, surface = "fit")
  on.exit({
    .np_progress_runtime$iv_hat <- NULL
    if (ok && isTRUE(state$rendered)) .np_progress_end(state)
    else .np_progress_abort(state)
  }, add = TRUE)
  .np_progress_runtime$iv_hat <- function(stage = NULL, total = NULL, done = NULL) {
    if (!is.null(stage)) state$label <<- stage
    if (!is.null(total)) {
      state$total <<- total
      state$known_total <<- TRUE
      state$last_done <<- 0L
      state$throttle_sec <<- .np_progress_interval_sec(known_total = TRUE)
    }
    if (!is.null(done)) state$last_done <<- done
    now <- .np_progress_now()
    if (now - state$started < state$start_note_grace_sec) return(invisible(NULL))
    state$start_note_pending <<- FALSE
    state <<- .np_progress_step_at(state, now)
    invisible(NULL)
  }
  value <- force(expr)
  ok <- TRUE
  value
}

# Keep the action and its label only. A later invocation gets its own scope.
.np_iv_hat_action <- function(action, label) {
  force(action)
  force(label)
  if (is.null(formals(action))) function() .np_iv_hat_run(label, action())
  else function(rhs) .np_iv_hat_run(label, action(rhs))
}

.np_iv_row_stage <- function(n, m, rows, cache) {
  # Amortize the row owner's fixed preparation cost. The cell cap
  # remains independent of the number of evaluation sites.
  block <- max(1L, min(256L, floor(262144 / n)))
  # A bounded cache across the entire selected path helps repeated small
  # research calls. Larger stages stream rows and never store training hats.
  saved <- NULL
  if (n * as.double(m) <= cache$remaining) {
    saved <- matrix(0,m,n)
    for (first in seq.int(1L,m,by=block)) {
      i <- first:min(m,first+block-1L)
      saved[i,] <- rows(i)
      .np_iv_hat_pulse()
    }
    cache$remaining <- cache$remaining - length(saved)
  }
  function(rhs, transpose = FALSE) {
    rhs <- .np_iv_rhs(rhs, if (transpose) m else n)
    if (!is.null(saved))
      return(if (transpose) crossprod(saved, rhs) else saved %*% rhs)
    ans <- matrix(0, if (transpose) n else m, ncol(rhs))
    for (first in seq.int(1L, m, by = block)) {
      i <- first:min(m, first + block - 1L)
      H <- rows(i)
      .np_iv_hat_pulse()
      if (transpose) ans <- ans + crossprod(H, rhs[i, , drop = FALSE])
      else ans[i, ] <- H %*% rhs
    }
    ans
  }
}

.np_iv_unresolved <- function(...) {
  stop(structure(list(message=paste0(...), call=NULL),
                 class=c("npiv_unresolved_weights","error","condition")))
}

# The weights are formed from a positive kernel times an affine function.
# Test reproduction and sensitivity in unitless coordinates. The extra
# factor allows for cancellation in both affine moment identities.
.np_iv_glp_certified <- function(row, x, at) {
  if (is.null(row)) return(FALSE)
  dx <- x - at
  span <- max(abs(dx))
  if (!is.finite(span) || span <= 0) return(FALSE)
  u <- dx / span
  slope <- row$slope * span
  size <- max(1, sum(abs(row$level)), sum(abs(slope)))
  tol <- 64 * .Machine$double.eps * size
  if (!is.finite(tol) || tol * (1 + 2 * size) > sqrt(.Machine$double.eps))
    return(FALSE)
  error <- max(abs(c(sum(row$level) - 1, sum(row$level * u),
                     sum(slope), sum(slope * u) - 1)))
  is.finite(error) && error <= tol
}

.np_iv_glp_stage <- function(x, e, h, p, order, variable, dots, cache, dense = FALSE,
                             certify.response = FALSE, rows.only = FALSE) {
  force(h); force(p); force(order); force(variable); force(e)
  n <- nrow(x)
  numeric.cols <- vapply(x, is.numeric, logical(1))
  degree <- if (length(p)==1L) rep.int(p, sum(numeric.cols)) else p
  if (length(degree)!=sum(numeric.cols)) stop("Invalid IV projection degree count")
  p <- max(0L,degree)
  kernel <- .np_iv_kernel_dots(dots)
  if (is.null(kernel$ukertype)) kernel$ukertype <- "liracine"
  if (is.null(kernel$okertype)) kernel$okertype <- "liracine"
  if (is.null(kernel$bandwidth.divide)) kernel$bandwidth.divide <- TRUE
  if (!p && order) {
    # The incumbent LC slope is the quotient-rule regression derivative.
    kernel$bandwidth.divide <- NULL
    response <- numeric(n)
    reg <- .npregbw_build_rbandwidth(x, response, h, FALSE,
                                     c(list(regtype = "lc"), kernel), "response")
    if (isTRUE(reg$scaling)) {
      reg <- .np_semihat_make_regbw_state(reg, x, response, h,
                                          kernel.choices = reg$ckertype)
    } else if (identical(reg[["ckertype"]], "beta")) {
      # The beta derivative consumes the physical bandwidth. The template
      # has only the requested value. Finalize it without another search.
      reg <- npregbw.rbandwidth(xdat=x, ydat=response, bws=reg,
                                bandwidth.compute=FALSE)
    }
    s <- .np_iv_partial_orders(length(degree), order)[, variable]
    rows <- function(i) unclass(npreghat(reg, txdat=x, exdat=e[i,,drop=FALSE], s=s))
  } else {
    # Verify the problem before constructing a basis or accumulating any
    # moments. Reuse is local to a stage, including its coordinate system.
    key <- if (identical(x,e)) "training.inverse" else "external.inverse"
    inputs <- list(x,e,h,kernel,degree,.np_iv_level_basis(dots),certify.response)
    project <- rows.only && isTRUE(cache$polynomial)
    saved <- if (rows.only && order && p && !is.null(cache)) cache[[key]]
    reuse <- !is.null(saved) && identical(saved$inputs,inputs)
    if (reuse) {
      W <- saved$W
      bw <- saved$bw
    } else {
      spec <- list(x,degree,inputs[[6L]])
      prior <- if (project) cache$designs[[cache$role]]
      W <- if (!is.null(prior) && identical(prior$spec,spec)) prior$W else
        .np_iv_level_design(dots,xdat=x,degree=degree)
      if (project && !identical(prior$spec,spec))
        cache$designs[[cache$role]] <- list(spec=spec,W=W)
      if (p && qr(W, tol=.Machine$double.eps * max(dim(W)))$rank < ncol(W))
        .np_iv_unresolved("IV response weights are numerically unresolved: the training support ",
           "does not identify the requested polynomial basis")
      bw <- do.call(kbandwidth, c(list(bw=h, xdati=untangle(x),
        xnames=names(x), ydati=untangle(as.data.frame(W))),
        kernel[setdiff(names(kernel),"bandwidth.divide")]))
    }
    target <- if (order) .np_iv_partial_orders(length(degree), order)[, variable]
    E <- if (project && !order && identical(x,e)) W else
      .np_iv_level_design(dots,xdat=x,exdat=e,degree=degree,gradient.vec=target)
    divided <- isTRUE(kernel$bandwidth.divide)
    # Returning individual kernel weights can select a different native
    # accumulation order. Obtain the local normal equations from the exact
    # scalar-fit owner with its full grid and original response-column layout.
    # Its Gram columns are independent of the dummy response column.
    if (p && !reuse) {
      moments <- do.call(npksum,c(list(txdat=x,exdat=e,bws=h,
        tydat=cbind(0,W),weights=W),kernel))$ksum
      grams <- array(moments,c(ncol(W),ncol(W)+1L,nrow(e)))[,-1L,,drop=FALSE]
      .np_iv_hat_pulse()
    }
    # Cache the q coefficients of each local response row. Each complete
    # stage requires m*q values even when its dense m*n weights would be large.
    C <- matrix(0,nrow(e),ncol(W))
    streaming <- !dense && !order && n * as.double(nrow(e)) > cache$remaining
    certify <- if (certify.response && (dense || rows.only)) logical(nrow(e))
    sensitive <- logical(nrow(e))
    if (!reuse && .np_iv_glp_centerable(x, W, kernel, order))
      sensitive[.np_iv_glp_sensitive(grams)] <- TRUE
    reuse.inverse <- rows.only && p>0L && !is.null(cache) && !order &&
      (project || (p==1L && ncol(W)==2L) ||
       (isTRUE(cache$derivatives) && as.double(nrow(e))*ncol(W)^2<=262144))
    positive <- NULL
    if (reuse) {
      sensitive <- saved$sensitive
      if (length(certify)) certify <- saved$certify
      if (!is.null(cache$level.ridge))
        cache$level.ridge$gradient <- E[cache$level.ridge$i,,drop=FALSE]
      if (project) {
        # The unpenalised rows come from the shared design. Only the
        # selected positive equations need an inverse for later targets.
        index <- cache$level.ridge$i
        for (l in seq_along(index)) {
          j <- index[l]
          C[j,] <- drop(cache$level.ridge$inverse[,,l] %*% E[j,])
        }
      } else for (j in seq_len(nrow(e))) C[j,] <- drop(saved$inv[,,j] %*% E[j,])
      rm(saved)
    } else if (p) {
      if (reuse.inverse) {
        inv <- if (!project) array(0,dim(grams))
        if (project) penalized <- vector("list",nrow(e))
      }
      ridge <- npRidgeSequenceAdditive(n.train=n,cap=1.0)
      I <- diag(ncol(W))
      factor.at <- .np_iv_factor_at(grams,ridge,I)
      for (j in seq_len(nrow(e))) {
        G <- grams[,,j]
        factor <- factor.at(j)
        if (is.null(factor))
          stop(sprintf(paste0("no linear response map for an exhausted IV ridge sequence",
                              " at local row %d (maximum ridge %g). ",
                              "Check signed kernel weights and local support."),
                       j, max(ridge)), call.=FALSE)
        lambda <- factor$ridge
        if (lambda > 0) sensitive[j] <- FALSE
        amplification <- norm(G+lambda*I,"1") * norm(factor$inverse,"1")
        if (project && !lambda && (!is.finite(amplification) ||
            amplification*.Machine$double.eps>=sqrt(.Machine$double.eps))) {
          if (is.null(cache$condition)) cache$condition <- logical(nrow(e))
          cache$condition[j] <- TRUE
        }
        if (!is.finite(amplification) || amplification*.Machine$double.eps >= 1) {
          if (project && !lambda) {
            # Certify this row using the weighted design in the same
            # polynomial space, before any response action is applied.
            next
          }
          if (length(certify) && sensitive[j]) {
            # The raw Gram is unstable. Check the centered response weights
            # before using this zero-ridge row for levels or slopes.
            certify[j] <- TRUE
            next
          }
          .np_iv_unresolved("IV response weights are numerically unresolved at evaluation row ",
                            j, "; the selected local polynomial system is singular to working precision")
        }
        if (reuse.inverse) {
          if (!project) inv[,,j] <- factor$inverse
          else if (lambda>0) penalized[[j]] <- factor$inverse
        }
        C[j,] <- drop(factor$inverse %*% E[j,])
        if (!order && lambda > 0) {
          if (reuse.inverse && (certify.response || project)) {
            if (is.null(positive)) positive <- numeric(nrow(e))
            positive[j] <- lambda
          }
          share <- min(1,lambda)
          C[j,] <- (1-share)*C[j,]
          C[j,1L] <- C[j,1L] + share/NZD(G[1L,1L])
        }
      }
      if (reuse.inverse) {
        cache[[key]] <- list(inputs=inputs,W=W,bw=bw,inv=inv,sensitive=sensitive,certify=certify)
        if (!is.null(positive)) {
          # The adaptive affine stage asks for the conditional derivative.
          # Keep the exact factor, basis and mass behind the blended fit.
          idx <- which(positive>0)
          cache$level.ridge <- list(i=idx,lambda=positive[idx],mass=grams[1L,1L,idx],
            inverse=if (project) array(unlist(penalized[idx],use.names=FALSE),
              c(ncol(W),ncol(W),length(idx))) else inv[,,idx,drop=FALSE],
            X=W,level=E[idx,,drop=FALSE])
        }
        if (project) rm(penalized)
        rm(inv,saved)
      }
      rm(moments,grams,G,factor)
    } else if (streaming) {
      total <- do.call(npksum,c(list(txdat=x,exdat=e,bws=h,
                    tydat=rep(1,n),weights=W),kernel))$ksum
      C[,1L] <- 1/NZD(as.numeric(total))
      .np_iv_hat_pulse()
    }
    kernel.rows <- function(i) {
      kw <- npksum.default(txdat=x, exdat=e[i,,drop=FALSE], bws=bw,
        return.kernel.weights=TRUE, bandwidth.divide=divided,
        .np.internal.bandwidth.divide.weights=divided)$kw
      matrix(kw, nrow=n)
    }
    if (!is.null(positive)) cache$level.ridge$kernel <- kernel.rows
    if (project && !any(sensitive)) {
      basis <- cache$designs[[cache$role]]
      if (is.null(basis$frame)) {
        basis$frame <- .np_iv_glp_frame(W, scalar=ncol(x)==1L &&
          is.numeric(x[[1L]]) && ncol(W)==p+1L)
        cache$designs[[cache$role]] <- basis
      }
      symmetric <- all(numeric.cols) && identical(x,e) &&
        !length(setdiff(names(kernel),c("ukertype","okertype","bandwidth.divide")))
      cache$map <- .np_iv_glp_dual(x,e,p,if (order==2L) -variable else order*variable,
                                   W,E,kernel.rows,basis$frame,symmetric,cache,C)
      return(cache$map$rows)
    }
    rows <- function(i) {
      if (!p && !streaming) {
        out <- npksum.default(txdat=x, exdat=e[i,,drop=FALSE], bws=bw,
          tydat=W,weights=W,return.kernel.weights=TRUE,bandwidth.divide=divided,
          .np.internal.bandwidth.divide.weights=divided)
        return(t(matrix(out$kw,nrow=n)) / NZD(as.numeric(out$ksum)))
      }
      K <- kernel.rows(i)
      out <- tcrossprod(C[i,,drop=FALSE], W) * t(K)
      for (j in which(sensitive[i])) {
        row <- .np_iv_glp_centered_row(x[[1L]], e[[1L]][i[j]], K[, j])
        if (length(certify) && certify[i[j]] &&
            !.np_iv_glp_certified(row, x[[1L]], e[[1L]][i[j]]))
          .np_iv_unresolved(if (dense) "IV plot" else "IV",
                            " cannot resolve a bounded local-linear response row at evaluation row ", i[j])
        if (!is.null(row)) out[j, ] <- if (order) row$slope else row$level
      }
      out
    }
    if (streaming) {
      reverse <- .np_iv_row_stage(n,nrow(e),rows,cache)
      # On the same continuous training grid with the default symmetric
      # kernel, H = sum_k diag(C_k) K diag(W_k). Its transpose swaps the
      # two coefficient tables. Other kernel geometries retain exact rows.
      symmetric <- all(numeric.cols) && identical(x,e) &&
        !length(setdiff(names(kernel),c("ukertype","okertype","bandwidth.divide")))
      # Determine the replacement rows once for both directions. An
      # unresolvable kernel row keeps the original streamed contraction.
      # Charge any retained rows to the path-wide cache budget.
      candidates <- which(sensitive)
      saved <- NULL
      size <- max(1L, min(64L, floor(262144 / n)))
      if (length(candidates)) {
        if (length(candidates) * as.double(n) <= min(cache$remaining, 262144))
          saved <- matrix(0, length(candidates), n)
        for (first in seq.int(1L, length(candidates), by=size)) {
          k <- first:min(length(candidates), first+size-1L)
          i <- candidates[k]
          K <- kernel.rows(i)
          for (b in seq_along(i)) {
            row <- .np_iv_glp_centered_row(x[[1L]], e[[1L]][i[b]], K[,b])
            if (is.null(row)) sensitive[i[b]] <- FALSE
            else if (!is.null(saved)) saved[k[b],] <- row$level
          }
        }
        if (!is.null(saved)) {
          saved <- saved[sensitive[candidates],,drop=FALSE]
          cache$remaining <- cache$remaining - length(saved)
        }
      }
      affected <- which(sensitive)
      return(function(rhs,transpose=FALSE) {
        if (transpose && !symmetric) return(reverse(rhs,TRUE))
        weights <- if (transpose) C else W
        terms <- if (transpose) W else C
        rhs <- .np_iv_rhs(rhs,n)
        if (transpose && length(affected)) {
          tail.rhs <- rhs[affected, , drop=FALSE]
          rhs[affected, ] <- 0
        }
        width <- max(1L,floor(262144 / max(n,length(C))))
        result <- matrix(0,nrow(e),ncol(rhs))
        for (first in seq.int(1L,ncol(rhs),by=width)) {
          cols <- first:min(ncol(rhs),first+width-1L)
          values <- do.call(npksum,c(list(txdat=x,exdat=e,bws=h,
                       tydat=rhs[,cols,drop=FALSE],weights=weights),kernel))$ksum
          moments <- array(values,c(ncol(W),length(cols),nrow(e)))
          out <- matrix(0,nrow(e),length(cols))
          for (k in seq_len(ncol(W)))
            out <- out + terms[,k] * t(matrix(moments[k,,],nrow=length(cols)))
          result[,cols] <- out
          .np_iv_hat_pulse()
        }
        if (length(affected)) {
          for (first in seq.int(1L, length(affected), by = size)) {
            k <- first:min(length(affected), first + size - 1L)
            j <- affected[k]
            corrected <- if (is.null(saved)) rows(j) else saved[k,,drop=FALSE]
            if (transpose) {
              result <- result + crossprod(corrected, tail.rhs[k, , drop=FALSE])
            } else {
              result[j, ] <- corrected %*% rhs
            }
          }
        }
        result
      })
    }
  }
  if (rows.only) {
    if (p && !any(sensitive) && !identical(getOption("matprod"),"internal"))
      attr(rows,"multiply") <- function(i,rhs,columns)
        .Call(C_np_iv_weight_product,kernel.rows(i),W,C[i,,drop=FALSE],rhs,columns)
    return(rows)
  }
  if (dense) return(rows(seq_len(nrow(e))))
  .np_iv_row_stage(n, nrow(e), rows, cache)
}

.np_iv_glp_weights <- function(mydata.train, mydata.eval=NULL, bws, p=0L,
                               deriv=0L, deriv.index=1L, ...) {
  x <- as.data.frame(mydata.train)
  e <- if (is.null(mydata.eval)) x else as.data.frame(mydata.eval)
  degree <- if (length(p)) p[1L] else 0L
  # Preserve the historical LC arithmetic for continuous inputs.
  if (!degree && all(vapply(x,is.numeric,logical(1))) && !length(list(...)))
    return(.np_iv_tikh_rows(deriv,deriv.index,x,e,bws,0L))
  .np_iv_glp_stage(x,e,bws,degree,deriv,deriv.index,list(...),NULL,dense=TRUE)
}

.np_iv_repeat_mean <- function(x) {
  matrix(rep(colMeans(x), each=nrow(x)), nrow(x), ncol(x))
}

.np_iv_integrator <- function(z) {
  g <- .np_quadrature_prepare(z)
  function(rhs, transpose=FALSE) {
    if (!transpose) {
      v <- vapply(seq_len(ncol(rhs)), function(j)
        .np_quadrature_cumulative(rhs[,j], g), numeric(g$n))
      return(v - .np_iv_repeat_mean(v))
    }
    v <- rhs - .np_iv_repeat_mean(rhs)
    out <- matrix(0, nrow(rhs), ncol(rhs))
    first <- g$order[g$keep]
    for (j in seq_len(ncol(rhs))) {
      vals <- rowsum(v[g$order,j], g$map, reorder=FALSE)[,1L]
      edge <- rev(cumsum(rev(vals[-1L]))) * g$dx/2
      out[first,j] <- c(edge,0) + c(0,edge)
    }
    out
  }
}

# Integral of the linearly interpolated training slopes, anchored to zero
# training mean. Outside the training support the nearest slope stays fixed.
.np_iv_grid_integrator <- function(z, at) {
  geometry <- .np_quadrature_prepare(z)
  first <- geometry$order[geometry$keep]
  knots <- z[first]
  nr <- length(knots)
  if (nr < 2L || !is.numeric(at) || !length(at) || any(!is.finite(at)))
    stop("integrated IV levels need two distinct training knots and finite evaluation coordinates")
  left <- pmax.int(1L, findInterval(at, knots))
  right <- pmin.int(nr, left + 1L)
  dx <- at - knots[left]
  w.right <- numeric(length(at))
  inside <- at >= knots[1L] & left < nr
  w.right[inside] <- dx[inside]^2 / (2 * geometry$dx[left[inside]])
  w.left <- dx - w.right
  mass <- tabulate(geometry$map, nbins = nr) / geometry$n

  # rowsum retains the order of first occurrence when reorder is FALSE.
  group <- function(value, index) {
    out <- numeric(nr)
    out[unique(index)] <- rowsum(value, index, reorder = FALSE)[, 1L]
    out
  }
  function(rhs, transpose = FALSE) {
    if (!transpose) {
      out <- matrix(0, length(at), ncol(rhs))
      for (j in seq_len(ncol(rhs))) {
        v <- .np_quadrature_values(rhs[, j], geometry)
        area <- c(0, cumsum(geometry$dx * (head(v, -1L) + tail(v, -1L)) / 2))
        out[, j] <- area[left] + w.left*v[left] + w.right*v[right] -
          mean(area[geometry$map])
      }
      return(out)
    }
    out <- matrix(0, geometry$n, ncol(rhs))
    for (j in seq_len(ncol(rhs))) {
      weights <- rhs[, j]
      prefix <- group(weights, left) - sum(weights)*mass
      edge <- rev(cumsum(rev(prefix[-1L]))) * geometry$dx / 2
      out[first, j] <- c(edge, 0) + c(0, edge) +
        group(weights*w.left, left) + group(weights*w.right, right)
    }
    out
  }
}

.np_iv_integrated_operator <- function(tuning, z, at) {
  slope <- .np_iv_prepare(tuning, "npregivderiv", NULL, NULL, 1L, 1L)
  integrate <- .np_iv_grid_integrator(z, at)
  n <- slope$n
  m <- length(at)
  forward <- function(rhs) {
    rhs <- .np_iv_rhs(rhs, n)
    value <- sweep(integrate(slope$apply(rhs)), 2L, colMeans(rhs), "+")
    if (!is.null(colnames(rhs))) colnames(value) <- colnames(rhs)
    value
  }
  backward <- function(rhs) {
    rhs <- .np_iv_rhs(rhs, m)
    value <- sweep(slope$transpose(integrate(rhs, TRUE)), 2L, colSums(rhs)/n, "+")
    if (!is.null(colnames(rhs))) colnames(value) <- colnames(rhs)
    value
  }
  offset <- function() drop(integrate(matrix(slope$offset(), n, 1L)))
  structure(list(apply=forward, transpose=backward, offset=offset,
                 n=n, m=m, family="npregivderiv"), class="npivoperator")
}

.np_iv_reg_stage <- function(bw, x, e, deriv, cache) {
  force(bw); force(deriv); force(e)
  rows <- function(i) unclass(npreghat(bw, txdat=x, exdat=e[i,,drop=FALSE], s=deriv))
  stream <- nrow(x) * as.double(nrow(e)) > cache$remaining
  stage <- .np_iv_row_stage(nrow(x), nrow(e), rows, cache)
  if (!stream || !.np_regression_precision_scope(bw)) return(stage)
  spec <- npConditionalRegEngineSpec(bw, ncon.field="ncon", where="IV regression stage")
  if (!identical(spec$reg.engine, "lp") || any(spec$degree.engine < 1L)) return(stage)
  # The fixed Gaussian LP owner applies one fitted projection across all
  # evaluation rows. Transposes retain their bounded row accumulation.
  function(rhs, transpose=FALSE) {
    if (transpose) return(stage(rhs, TRUE))
    rhs <- .np_iv_rhs(rhs, nrow(x))
    value <- npreghat(bw, txdat=x, exdat=e, s=deriv, output="apply", y=rhs)
    .np_iv_hat_pulse()
    matrix(value, nrow=nrow(e), ncol=ncol(rhs))
  }
}

.np_iv_deriv_adjoint <- function(z, e, h, dots, cache) {
  n <- nrow(z)
  # The direct fit uses a fixed Gaussian marginal in both terms, including
  # when the instrument regression uses a different kernel.
  marginal <- function(operator) {
    sums <- npksum(txdat = z, exdat = e, bws = h, operator = operator,
                   bandwidth.divide = TRUE)$ksum
    .np_iv_hat_pulse()
    as.numeric(sums) / n
  }
  f <- marginal("normal")
  Fz <- marginal("integral")
  kernel <- .np_iv_deriv_adjoint_dots(dots)
  rows <- function(i) {
    op <- do.call(npksum,c(list(txdat=z, exdat=e[i,,drop=FALSE], bws=h,
      operator="integral", return.kernel.weights=TRUE, bandwidth.divide=TRUE,
      .np.internal.bandwidth.divide.weights=TRUE, ukertype="liracine",
      okertype="liracine"),kernel))
    (Fz[i] - t(op$kw)) / (n * NZD(f[i]))
  }
  if (n * as.double(nrow(e)) > cache$remaining) {
    reverse <- .np_iv_row_stage(n,nrow(e),rows,cache)
    return(function(rhs,transpose=FALSE) {
      if (transpose) return(reverse(rhs,TRUE))
      rhs <- .np_iv_rhs(rhs,n)
      sums <- do.call(npksum,c(list(txdat=z,exdat=e,tydat=rhs,bws=h,
        operator="integral",bandwidth.divide=TRUE,ukertype="liracine",
        okertype="liracine"),kernel))$ksum
      average <- matrix(sums,nrow=nrow(e),ncol=ncol(rhs)) / n
      .np_iv_hat_pulse()
      (outer(as.numeric(Fz),colMeans(rhs)) - average) / NZD(f)
    })
  }
  .np_iv_row_stage(n,nrow(e),rows,cache)
}

.np_iv_identity <- function(rhs, transpose=FALSE) rhs

# Forward and reverse passes through the selected path. The direct derivative
# state is a slope; its contribution to each residual is a centered integral.
.np_iv_lf_operator <- function(stages, constant, smooth, nested, fixed, direct,
                               integrate, target.level, same.target, n, m) {
  initial <- stages$initial.w
  start <- stages$start
  start.eval <- stages$start.eval
  W <- stages$residual.w
  Z <- stages$update.z
  G <- stages$update.eval
  N <- length(W)
  state.level <- if (direct) integrate else .np_iv_identity
  forward <- function(rhs) {
    rhs <- .np_iv_rhs(rhs,n)
    meanpart <- if (direct) .np_iv_repeat_mean(rhs) else 0
    initial.y <- if (nested || !smooth) initial(rhs) else NULL
    source <- if (nested) initial.y else rhs
    state <- if (fixed) matrix(0,n,ncol(rhs)) else start(source)
    if (!same.target)
      value <- if (fixed) matrix(0,m,ncol(rhs)) else start.eval(source)
    for (j in seq_len(N)) {
      level <- state.level(state) + meanpart
      residual <- if (smooth) W[[j]](rhs-level) else initial.y-W[[j]](level)
      state <- state + constant*Z[[j]](residual)
      if (!same.target) value <- value + constant*G[[j]](residual)
    }
    if (target.level) return(integrate(state) + meanpart)
    if (same.target) state else value
  }
  backward <- function(rhs) {
    rhs <- .np_iv_rhs(rhs,m)
    v <- if (target.level) integrate(rhs,TRUE) else if (same.target) rhs else matrix(0,n,ncol(rhs))
    result <- if (target.level) .np_iv_repeat_mean(rhs) else matrix(0,n,ncol(rhs))
    initial.adj <- matrix(0,n,ncol(rhs))
    for (j in rev(seq_len(N))) {
      a <- Z[[j]](v,TRUE)
      if (!same.target) a <- a + G[[j]](rhs,TRUE)
      a <- constant*a
      t <- W[[j]](a,TRUE)
      if (smooth) result <- result+t else initial.adj <- initial.adj+a
      if (direct) result <- result-.np_iv_repeat_mean(t)
      v <- v - state.level(t,TRUE)
    }
    if (!fixed) {
      b <- start(v,TRUE)
      if (!same.target) b <- b + start.eval(rhs,TRUE)
      if (nested) initial.adj <- initial.adj+b else result <- result+b
    }
    if (nested || !smooth) result <- result+initial(initial.adj,TRUE)
    result
  }
  list(apply=forward, transpose=backward, stages=stages)
}

# For categorical level fits, the Tikhonov system is alpha I + U B,
# where U indexes the observed instrument groups. The first-stage smoother
# has the same row for every observation in an instrument group.
.np_iv_tikh_factor_operator <- function(s, z, w, e, cache) {
  if (!npUseCategoricalCompress(ncon=0L, ncat=1L)) return(NULL)
  nz <- nlevels(z[[1L]])
  nw <- nlevels(w[[1L]])
  if (!(nz %in% 2:3) || !(nw %in% 2:3) ||
      !identical(class(z[[1L]]), class(e[[1L]])) ||
      !identical(levels(z[[1L]]), levels(e[[1L]])))
    return(NULL)
  # Unrecognized kernel controls keep their complete evaluation grid.
  if (length(s$dots) && (is.null(names(s$dots)) ||
      any(!names(s$dots) %in% c("ukertype", "okertype", "bandwidth.divide",
                                 "bwmethod", "debug", "bw.init"))))
    return(NULL)
  zgroup <- as.integer(z[[1L]])
  wgroup <- as.integer(w[[1L]])
  zrow <- match(seq_len(nz), zgroup)
  wrow <- match(seq_len(nw), wgroup)
  if (anyNA(zrow) || anyNA(wrow) || anyNA(zgroup) || anyNA(wgroup))
    return(NULL)
  path <- s$path
  alpha <- path$alpha.iter
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0)
    return(NULL)

  representative.rows <- function(x, i, h)
    do.call(.np_iv_tikh_rows, c(list(mydata.train=x, mydata.eval=x[i,,drop=FALSE],
                                     bws=h, p=0L), s$dots))
  group.columns <- function(x, group) unname(t(rowsum(t(x), group, reorder=TRUE)))
  W <- representative.rows(w, wrow, path$bw.E.phi.w)
  Z <- representative.rows(z, zrow, path$bw.E.E.phi.w.z)
  B <- group.columns(W, zgroup) %*% Z
  S <- group.columns(B, wgroup)
  diag(S) <- diag(S) + alpha
  # Allow fewer than four decimal digits of amplification before retaining
  # the original full-space factorization for close numerical agreement.
  tolerance <- .Machine$double.eps^0.25
  if (any(!is.finite(S))) return(NULL)
  small.reciprocal <- rcond(S)
  if (!is.finite(small.reciprocal) || small.reciprocal < tolerance)
    return(NULL)
  # A^{-1} = (I - U S^{-1} B) / alpha. Certify the full observation
  # system, including all directions outside the space spanned by U.
  counts <- tabulate(wgroup, nw)
  norm.bound <- alpha + max(crossprod(counts, abs(B)))
  inverse.bound <- (1 + max(crossprod(counts, abs(solve(S, B))))) / alpha
  reciprocal <- 1 / (norm.bound * inverse.bound)
  if (!is.finite(reciprocal) || reciprocal < tolerance)
    return(NULL)

  transfer <- t(solve(t(S), t(group.columns(Z, wgroup))))
  n <- nrow(z)
  m <- nrow(e)
  at <- as.integer(e[[1L]])
  # The original training smoother exceeds the cache here. Its forward
  # operation still streams the response columns through native kernel sums.
  cache$remaining <- 0
  initial <- .np_iv_glp_stage(w, w[wrow,,drop=FALSE], path$bw.E.y.w,
                              s$smoothing$degree, 0L, 1L, s$dots, cache)
  rm(W, Z, B, S)
  forward <- function(rhs)
    (transfer %*% initial(.np_iv_rhs(rhs, n)))[at,,drop=FALSE]
  backward <- function(rhs) {
    by.level <- rowsum(.np_iv_rhs(rhs, m), at, reorder=FALSE)
    group <- as.integer(rownames(by.level))
    initial(unname(crossprod(transfer[group,,drop=FALSE], by.level)), TRUE)
  }
  list(apply=forward, transpose=backward)
}

.np_iv_tikh_operator <- function(s, z, w, e, order, variable, cache) {
  if (ncol(w)==1L && (is.factor(w[[1L]]) || s$smoothing$degree==0L) &&
      ncol(z)==1L && is.numeric(z[[1L]])) {
    compact <- .np_iv_profile_operator(s,z,w,e,order,cache)
    if (!is.null(compact)) return(compact)
  }
  if (!order && ncol(z) == 1L && ncol(w) == 1L &&
      is.factor(z[[1L]]) && is.factor(w[[1L]]) &&
      as.double(nrow(w)) * nrow(w) > cache$remaining &&
      .npRmpi_autodispatch_active() && !.npRmpi_autodispatch_in_context() &&
      !.npRmpi_autodispatch_called_from_bcast()) {
    # The coordinator chooses the factorization before dispatching individual
    # kernel calls. An enclosing collective retains its original call sequence.
    grouped <- .np_iv_tikh_factor_operator(s, z, w, e, cache)
    if (!is.null(grouped)) return(grouped)
  }
  if (!order && ncol(z)==1L && is.factor(z[[1L]]) &&
      identical(class(z[[1L]]),class(e[[1L]])) &&
      identical(levels(z[[1L]]),levels(e[[1L]]))) {
    compact <- .np_iv_profile_operator(s,z,w,e,order,cache)
    if (!is.null(compact)) return(compact)
  }
  if (!order && (ncol(z)>1L || ncol(w)>1L) &&
      all(vapply(c(z,w),is.factor,logical(1))) &&
      all(vapply(seq_len(ncol(z)),function(j)
        identical(class(z[[j]]),class(e[[j]])) &&
        identical(levels(z[[j]]),levels(e[[j]])),logical(1)))) {
    compact <- .np_iv_profile_operator(s,z,w,e,order,cache)
    if (!is.null(compact)) return(compact)
  }
  if (.np_iv_mf_selected(s)) return(.np_iv_mf_operator(s,z,w,e,order,variable))
  path <- s$path
  p <- s$smoothing$degree
  owner <- if (.np_iv_ranked(s)) .np_iv_rank_owner(p)
  project.rows <- if (is.null(owner)) .np_iv_tikh_rows else owner$rows
  rows <- function(x, eval, bw, deriv=0L)
    do.call(project.rows,c(list(mydata.train=x,mydata.eval=eval,bws=bw,
      p=if (any(vapply(x,is.numeric,logical(1)))) p else 0L,
      deriv=deriv,deriv.index=variable),s$dots))
  A <- rows(w,w,path$bw.E.phi.w) %*% rows(z,z,path$bw.E.E.phi.w.z)
  diag(A) <- diag(A)+path$alpha.iter
  # Retain solve.default's reciprocal-condition threshold. Base R exposes
  # reusable pivoted QR solves in both directions. Check conditioning once
  # when preparing the system and never refactor for subsequent RHS blocks.
  if (!all(is.finite(A)) || rcond(A) < .Machine$double.eps)
    stop("the frozen Tikhonov system is computationally singular")
  factor <- qr(A,LAPACK=TRUE)
  # The triangular part of the packed QR already contains R.
  rm(A)
  target <- rows(z,e,path$bw.E.E.phi.w.z,order)
  initial <- if (!is.null(owner)) owner$stage(w,w,path$bw.E.y.w,0L,cache) else
    .np_iv_glp_stage(w,w,path$bw.E.y.w,p,0L,1L,s$dots,cache)
  forward <- function(rhs) target %*% qr.coef(factor,initial(rhs))
  backward <- function(rhs) {
    rhs <- crossprod(target,.np_iv_rhs(rhs,nrow(target)))
    q <- backsolve(factor$qr, rhs[factor$pivot,,drop=FALSE], transpose=TRUE)
    initial(qr.qy(factor,q),TRUE)
  }
  list(apply=forward, transpose=backward)
}

.np_iv_prepare <- function(s, family, zeval, xeval, order, variable) {
  if (inherits(s,family)) s <- .np_iv_tuning(s,family)
  if (!inherits(s,paste0(family,"bandwidth")) || !identical(s$version,1L))
    stop("supply a fitted ",family," or its frozen tuning object",call.=FALSE)
  z <- data.frame(s$design$z)
  w <- data.frame(s$design$w)
  x <- s$design$x
  external <- !is.null(zeval) || !is.null(xeval)
  e <- if (is.null(zeval)) z else as.data.frame(zeval)
  if (ncol(e) != ncol(z) || !(z %~% e))
    stop("zeval must match the structural predictor types",call.=FALSE)
  if (!is.null(x)) {
    ex <- if (is.null(xeval)) x else xeval
    if (NROW(ex)!=nrow(e) || !(as.data.frame(x) %~% as.data.frame(ex)))
      stop("xeval must supply matching exogenous columns for each evaluation row")
    z <- data.frame(z,x); w <- data.frame(w,x); e <- data.frame(e,ex)
  } else if (!is.null(xeval)) stop("xeval requires an exogenous training role")
  if (!nrow(e) || anyNA(e)) stop("the IV evaluation grid must contain complete rows")
  order <- .np_iv_validate_integer(order,"s",0)
  if (!is.null(s[["conditional"]]))
    return(.np_iv_ad_local(.np_iv_x_hat(s,zeval,xeval,order)))
  if (!is.null(s[["strata"]]))
    return(.np_iv_ad_local(.np_iv_strata_hat(s,zeval,xeval,order)))
  if (!is.null(s[["finite"]]))
    return(.np_iv_ad_local(.np_iv_fd_hat(s,z,e,order)))
  if (is.character(variable) && family == "npregiv" && !is.null(s[["effects"]])) {
    schema <- s[["effects"]]
    if (!identical(schema[["version"]], 1L) || length(variable) != 1L ||
        is.na(variable) || !nzchar(variable) || !variable %in% schema$labels)
      stop("variable must identify one fitted IV structural coordinate", call.=FALSE)
    j <- match(variable, schema$labels)
    if (j %in% schema$categorical) {
      if (order != 1L) stop("Use s=1 for an IV categorical first difference", call.=FALSE)
      names(e) <- schema$labels
      return(.np_iv_ad_local(.np_iv_effect_operator(s, e, j)))
    }
    variable <- match(j, setdiff(seq_along(schema$labels), schema$categorical))
  }
  variable <- .np_iv_validate_integer(variable,"variable",1)
  ncon <- sum(vapply(z,is.numeric,logical(1)))
  direct <- family == "npregivderiv"
  .np_iv_degree_check(s,order,variable)
  if ((order && variable > ncon) || order > 2L ||
      (order == 2L && (direct || max(s$smoothing$degree) < 2L)))
    stop("this fitted IV model does not supply the requested partial derivative")
  if (!is.null(s[["selection"]]))
    return(.np_iv_ad_local(.np_iv_ad_hat(s,e,if (order==2L) -variable else order*variable,!external)))
  if (direct && external && !order)
    return(.np_iv_integrated_operator(s, z[[1L]], e[[1L]]))
  fixed <- !is.null(s$controls$starting.values)
  if (direct && fixed && external && !identical(as.numeric(e[[1L]]),as.numeric(z[[1L]])))
    stop("starting.values with a separate zeval grid is not supported for npregivderiv")
  n <- nrow(z); m <- nrow(e)
  cache <- new.env(parent=emptyenv())
  cache$remaining <- 65536
  p <- s$smoothing$degree
  same <- !external && (direct || order==0L)
  path <- s$path
  initial <- start <- start.eval <- integrate <- NULL
  if (s$method=="Tikhonov") {
    op <- .np_iv_tikh_operator(s,z,w,e,order,variable,cache)
  } else {
    if (direct) {
      N <- path$num.iterations
      initial <- .np_iv_reg_stage(path$E.y.w,w,w,NULL,cache)
      if (!fixed) {
        start <- .np_iv_reg_stage(path$E.y.z,z,z,1L,cache)
        if (!same) start.eval <- .np_iv_reg_stage(path$E.y.z,z,e,1L,cache)
      }
      W <- rep(list(.np_iv_reg_stage(path$residual.w,w,w,NULL,cache)),N)
      Z <- rep(list(.np_iv_deriv_adjoint(z,z,path$marginal,s$dots,cache)),N)
      G <- if (same) Z else rep(list(.np_iv_deriv_adjoint(z,e,path$marginal,s$dots,cache)),N)
      integrate <- .np_iv_integrator(z[[1L]])
    } else {
      N <- path$norm.index
      stage <- function(x,e,h,order=0L,var=1L)
        .np_iv_glp_stage(x,e,h,p,order,var,s$dots,cache)
      initial <- stage(w,w,path$bw.E.y.w)
      if (!fixed) {
        start <- stage(z,z,path$bw.E.y.z)
        if (!same) start.eval <- stage(z,e,path$bw.E.y.z,order,variable)
      }
      series <- function(x,e,bw,order=0L,var=1L) {
        ops <- vector("list",nrow(bw))
        for (i in seq_len(nrow(bw))) {
          ops[[i]] <- if (i>1L && identical(bw[i,],bw[i-1L,])) ops[[i-1L]]
                      else stage(x,e,bw[i,],order,var)
        }
        ops
      }
      W <- series(w,w,path$bw.resid.w)
      Z <- series(z,z,path$bw.resid.fitted.w.z)
      G <- if (same) Z else series(z,e,path$bw.resid.fitted.w.z,order,variable)
    }
    stages <- list(initial.w=initial,start=start,start.eval=if(same) start else start.eval,
                   residual.w=W,update.z=Z,update.eval=G)
    op <- .np_iv_lf_operator(stages,s$controls$constant,s$controls$smooth.residuals,
      identical(s$controls$start.from,"EEywz"),fixed,direct,integrate,direct && !order,
      same,n,m)
  }
  op$offset <- function() {
    if (!fixed || s$method=="Tikhonov") return(numeric(m))
    # Propagate the supplied initial curve on the same homogeneous updates.
    if (direct) {
      state <- as.matrix(s$controls$starting.values)
      value <- state
    } else {
      state <- as.matrix(s$controls$starting.values)
      value <- if (same) state else stage(z,e,path$bw.E.y.z,order,variable)(state)
    }
    for (j in seq_len(N)) {
      residual <- -W[[j]](if (direct) integrate(state) else state)
      state <- state+s$controls$constant*Z[[j]](residual)
      if (!same) value <- value+s$controls$constant*G[[j]](residual)
    }
    drop(if (direct && !order) integrate(state) else if (same) state else value)
  }
  op$n <- n; op$m <- m; op$family <- family
  class(op) <- "npivoperator"
  op
}

# Materialize only the requested orientation. Keep y lazy until all
# operator evaluations have run, preserving error and warning order.
.np_iv_response_rows <- function(op, rows, constraint = FALSE, y = NULL) {
  m <- length(rows)
  H <- if (constraint) matrix(0, op$n, m) else matrix(0, m, op$n)
  for (first in seq.int(1L, m, by = 128L)) {
    i <- first:min(m, first + 127L)
    basis <- matrix(0, op$m, length(i))
    basis[cbind(rows[i], seq_along(i))] <- 1
    panel <- op$transpose(basis)
    if (constraint) H[, i] <- panel else H[i, ] <- t(panel)
    # Only the successful owner may report completion after response validation.
    if (i[length(i)] < m) .np_iv_hat_pulse(done = i[length(i)])
  }
  if (constraint) {
    y <- .np_iv_rhs(y, op$n)
    if (ncol(y) != 1L) stop("constraint output requires one training response")
    y <- as.numeric(y)
    for (first in seq.int(1L, m, by = 128L)) {
      i <- first:min(m, first + 127L)
      H[, i] <- H[, i, drop = FALSE] * y
    }
  }
  H
}

.np_iv_hat_result <- function(op, output, y) {
  if (output=="operator") {
    op$apply <- .np_iv_hat_action(op$apply, "Applying IV weights")
    op$transpose <- .np_iv_hat_action(op$transpose, "IV weight transpose")
    op$offset <- .np_iv_hat_action(op$offset, "IV offset")
    return(op)
  }
  if (output=="offset") {
    .np_iv_hat_pulse("IV offset")
    return(op$offset())
  }
  if (output %in% c("apply","transpose")) {
    if (is.null(y)) stop("supply the right-hand side in y")
    .np_iv_hat_pulse(if (output=="apply") "Applying IV weights" else "IV weight transpose")
    value <- op[[output]](.np_iv_rhs(y,if(output=="apply") op$n else op$m))
    return(if (is.null(dim(y))) drop(value) else value)
  }
  if (op$m > 128L) .np_iv_hat_pulse("IV weight rows", total = op$m)
  else .np_iv_hat_pulse("IV weights")
  .np_iv_response_rows(op, seq_len(op$m), constraint = output == "constraint", y = y)
}

npregivhat <- function(bws, zeval=NULL, xeval=NULL, y=NULL, s=0L, variable=1L,
                       output=c("matrix","apply","constraint","transpose","operator","offset")) {
  .np_profile_enabled()
  .np_iv_hat_run("Preparing IV weights", {
    op <- .np_iv_prepare(bws,"npregiv",zeval,xeval,s,variable)
    .np_iv_hat_result(op,match.arg(output),y)
  })
}

npregivderivhat <- function(bws, zeval=NULL, y=NULL, s=1L,
                            output=c("matrix","apply","constraint","transpose","operator","offset"),
                            xeval=NULL) {
  .np_profile_enabled()
  .np_iv_hat_run("Preparing IV weights", {
    op <- .np_iv_prepare(bws,"npregivderiv",zeval,xeval,s,1L)
    .np_iv_hat_result(op,match.arg(output),y)
  })
}
