# Each training row supplies one conditional Gaussian vector over all Y coordinates.
# The same vector is reused at every X and both fitted scales.
.np_conditional_density_factors <- function(x, y, gy, hx, hy, W, U, normal, rule, beta.plan=NULL, truncation=NULL) {
  n <- length(y)
  ny <- length(gy)
  nx <- ncol(W)
  p <- 2L * ny
  target <- rep(gy, 2L)
  width <- rep(c(hy / sqrt(2), hy), each=ny)
  pairs <- which(upper.tri(matrix(FALSE,p,p), diag=TRUE), arr.ind=TRUE)
  if (!is.null(truncation)) {
    moments <- .np_conditional_density_trunc_factors(y,hy,target,width,pairs,truncation)
    average <- moments$average
    within <- moments$within
  } else if (is.null(beta.plan)) {
    average <- vapply(seq_len(p), function(j)
      dnorm(target[j],y,sqrt(hy^2+width[j]^2)), numeric(n))
    within <- matrix(0,n,nrow(pairs))
    for (i in seq_len(n)) {
      deviation <- outer(y[i]+hy*rule$x,target,"-")
      density <- sweep(dnorm(sweep(deviation,2L,width,"/")),2L,width,"/")
      centered <- sweep(density,2L,average[i,],"-") * sqrt(rule$w)
      within[i,] <- crossprod(centered)[pairs]
    }
  } else {
    scale <- rep(c(2,1),each=ny)
    a <- rep(beta.plan$left,2L)*beta.plan$rate*scale
    b <- rep(beta.plan$right,2L)*beta.plan$rate*scale
    log.mass <- lbeta(1+a,1+b)
    average <- vapply(seq_len(p),function(j)
      .np_conditional_beta_density_product(beta.plan,a[j],b[j],log.mass[j],1L),numeric(n))
    within <- vapply(seq_len(nrow(pairs)),function(i) {
      j <- pairs[i,1L]
      k <- pairs[i,2L]
      product <- .np_conditional_beta_density_product(beta.plan,a[j]+a[k],b[j]+b[k],
                                                      log.mass[j]+log.mass[k],2L)
      product-average[,j]*average[,k]
    },numeric(n))
  }

  index <- matrix(0L,p,p)
  index[pairs] <- seq_len(nrow(pairs))
  index[lower.tri(index)] <- t(index)[lower.tri(index)]
  means <- matrix(0,n,p)
  roots <- vector("list",n)
  for (first in seq.int(1L,n,by=32L)) {
    ids <- seq.int(first,min(n,first+31L))
    logs <- -.5 * (outer(x,x[ids],"-")/hx)^2
    logs[cbind(ids,seq_along(ids))] <- -Inf
    prob <- sweep(exp(sweep(logs,2L,normal[ids,1L],"-")),2L,normal[ids,2L],"/")
    means[ids,] <- crossprod(prob,average)
    mixture <- crossprod(prob,within)
    for (k in seq_along(ids)) {
      i <- ids[k]
      centered <- sweep(average,2L,means[i,],"-") * sqrt(prob[,k])
      gram <- crossprod(centered) + matrix(mixture[k,index],p,p)
      e <- eigen(gram,symmetric=TRUE)
      tol <- 128 * p * .Machine$double.eps * max(abs(e$values))
      if (any(!is.finite(e$values)) || min(e$values) < -tol)
        stop("smoothed-density conditional covariance is not positive semidefinite",call.=FALSE)
      roots[[i]] <- sweep(e$vectors,2L,sqrt(pmax(0,e$values)),"*")
    }
  }
  # Design variation is independent of the standardized conditional response.
  design <- matrix(0,n,nx*ny)
  for (j in seq_len(ny)) {
    first <- means[,j]
    second <- means[,ny+j]
    z1 <- outer(first,drop(crossprod(W,first)),"-")
    z2 <- outer(second,drop(crossprod(U,second)),"-")
    design[,(j-1L)*nx+seq_len(nx)] <- 2*W*z1-U*z2
  }
  list(roots=roots,design=design,fine=2*W,main=-U,n=n,nx=nx,ny=ny)
}

# Integrate each query column and each pair against a single truncated donor.
# Scale ratios stay in units of the fitted bandwidth; query and donor masses differ.
.np_conditional_density_trunc_factors <- function(y, hy, target, width, pairs, truncation) {
  mass <- function(at,w) .np_nn_radial_support_mass("gaussian",truncation$bounds,at,w)
  moment <- function(at,ratio) {
    scale <- sqrt(1+ratio^2)
    mean <- y+(at-y)/scale^2
    dnorm(at,y,hy*scale)*mass(mean,hy*ratio/scale)/truncation$donor.mass
  }
  ratio <- width/hy
  query.mass <- vapply(seq_along(target),function(j)mass(target[j],width[j]),0)
  if (any(!is.finite(query.mass) | query.mass<=0))
    stop("smoothed-density response query normalization is unresolved",call.=FALSE)
  average <- vapply(seq_along(target),function(j)
    moment(target[j],ratio[j])/query.mass[j],numeric(length(y)))
  within <- vapply(seq_len(nrow(pairs)),function(i) {
    j <- pairs[i,1L]
    k <- pairs[i,2L]
    scale <- sqrt(ratio[j]^2+ratio[k]^2)
    at <- target[j]+(target[k]-target[j])*(ratio[j]/scale)^2
    product <- dnorm(target[j],target[k],hy*scale)*moment(at,ratio[j]*ratio[k]/scale)
    product/(query.mass[j]*query.mass[k])-average[,j]*average[,k]
  },numeric(length(y)))
  list(average=average,within=within)
}

.np_conditional_density_max_block <- function(task, plan) {
  n <- plan$n; nx <- plan$nx; ny <- plan$ny
  p <- ny*2L; count <- task$bsz
  .np_bias_stream(task$state, {
    z <- array(rnorm(as.double(p+1L)*n*count),c(p+1L,n,count))
    response <- array(0,c(n,count,p))
    for (i in seq_len(n))
      response[i,,] <- t(plan$roots[[i]] %*% matrix(z[seq_len(p),i,],p,count))
    values <- crossprod(plan$design,matrix(z[p+1L,,],n,count))
    for (j in seq_len(ny)) {
      rows <- (j-1L)*nx+seq_len(nx)
      values[rows,] <- values[rows,,drop=FALSE] +
        crossprod(plan$fine,matrix(response[,,j],n,count)) +
        crossprod(plan$main,matrix(response[,,ny+j],n,count))
    }
    matrix(apply(abs(values[plan$rows,,drop=FALSE]/plan$sd),2L,max),ncol=1L)
  })$value
}

.np_conditional_density_tasks <- function(draws) {
  starts <- seq.int(1L,draws,by=32L)
  # A fixed block partition gives identical paths for every worker count.
  seeds <- sample.int(.Machine$integer.max,length(starts),replace=FALSE)
  lapply(seq_along(starts),function(i) {
    state <- .np_with_seed(seeds[i],get(".Random.seed",.GlobalEnv,inherits=FALSE))
    list(start=starts[i],bsz=min(32L,draws-starts[i]+1L),state=state)
  })
}

.np_conditional_density_maxima <- function(plan,draws) {
  label <- "Conditional density Gaussian maxima"
  .npRmpi_bootstrap_fanout_enabled(B=draws,chunk.size=32L,what=label)
  if (.npRmpi_has_active_slave_pool()) {
    # Admit all RNG states before any rank starts its normal draws.
    failure <- .npRmpi_bcast_cmd_expr(quote(base::local({
      capture <- get(".np_rng_scope_capture",asNamespace("npRmpi"))
      scope <- capture(collective=TRUE,deferred=TRUE)
      if(inherits(scope,"np_rng_scope_refusal")) conditionMessage(scope) else ""
    })),comm=1L,caller.execute=TRUE)
    if(length(failure)==1L && nzchar(failure)) stop(failure,call.=FALSE)
  }
  tasks <- .np_conditional_density_tasks(draws)
  drop(.npRmpi_bootstrap_run_fanout(tasks,.np_conditional_density_max_block,ncol.out=1L,
    what=label,progress.label=label,profile.where="conditional:density-max",plan=plan))
}
