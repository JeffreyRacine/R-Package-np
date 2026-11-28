# Use the complete re-ranked deletion at each observation. The fitted
# response support stays fixed, including when it was the sample range.
.np_conditional_bounded_gaussian <- function(plan,grid,response,h,B,alpha,band,gnn,empirical,beta.bounds=NULL) {
  n <- length(response)
  m <- nrow(grid)
  beta.range <- !is.null(beta.bounds)
  bounds <- if (beta.range) beta.bounds else plan$response.bounds
  faces <- plan$cdf & grid$y %in% bounds
  upper <- as.numeric(grid$y == bounds[2L])
  if (beta.range && plan$cdf) {
    plan$time.pivot <- median(plan$y)
    if (gnn) plan$response$tail.pivot <- plan$time.pivot
    shift <- as.numeric(plan$gy[plan$index[,2L]]>plan$time.pivot)
  }
  exact <- faces & !empirical
  active <- which(!exact)
  size <- nrow(unique(grid[active,,drop=FALSE]))
  simulate <- size > 0L && band != "pointwise"
  budget <- 256*1024^2
  fixed <- 8*(40*as.double(n)+44*as.double(m))
  if (!is.null(plan[["delete.request"]])) fixed <- fixed + 8*16*as.double(n)
  if (simulate) fixed <- fixed + 8*(12*as.double(B)+8*as.double(n)*min(128L,B))
  per.target <- 8*(76*as.double(n)+if (simulate) 12*as.double(B) else 0)
  if (!is.null(plan[["x2"]])) {
    # The two-axis deletion stores the separate conditioning states at both
    # pilot scales, their products, and a joint local reference for each tile.
    fixed <- fixed + 8 * (24 * as.double(n) + 16 * as.double(m))
    per.target <- per.target + 8 * (24 * as.double(n) + 4 * min(128L, m))
  }
  tile <- as.integer(min(128L,m,floor((budget-fixed)/per.target)))
  if (is.na(tile) || tile < 1L)
    stop("bounded conditional jackknife exceeds the 256 MiB per-process workspace",call.=FALSE)

  donor <- if (gnn) .np_conditional_gnn_donors else .np_conditional_ann_donors
  layer <- if (gnn) .np_conditional_gnn_layer else .np_conditional_ann_layer
  cache <- if (gnn) .np_conditional_gnn_delete_layers else .np_conditional_ann_delete_layers
  factor <- if (gnn) .np_conditional_gnn_delete_factor else .np_conditional_ann_delete_factor
  orig <- mu <- gap <- se <- numeric(m)
  point <- panel <- matrix(0,m,2L)
  mu[exact] <- orig[exact] <- upper[exact]
  point[exact,] <- panel[exact,] <- upper[exact]
  maximum <- if (simulate) numeric(B)
  end <- NULL
  if (simulate) {
    start <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
    .np_bias_replay_check("gaussian",1L,length(active)>tile,seed=start)
  }
  for (first in if (length(active)) seq.int(1L,length(active),by=tile) else integer()) {
    at <- active[seq.int(first,min(length(active),first+tile-1L))]
    p <- .np_conditional_range_tile(plan,at,gnn)
    d <- donor(p,rep.int(1L,n))
    a <- layer(p,d,1)
    orig[at] <- a
    mu[at] <- 2*a-layer(p,d,sqrt(2))
    gap[at] <- abs(2*layer(p,d,1/sqrt(2))-a-mu[at])
    if (beta.range && plan$cdf) {
      orig[at] <- orig[at]+shift[at]
      mu[at] <- mu[at]+shift[at]
    }
    boundary <- at[faces[at]]
    orig[boundary] <- mu[boundary] <- upper[boundary]
    gap[boundary] <- 0
    F <- matrix(0,length(at),n)
    inside <- which(!faces[at])
    if (length(inside)) {
      # Beta rows directly evaluate signed survival above their pivot.
      flip <- !beta.range & plan$cdf & orig[at[inside]] > .5
      for (tail in unique(flip)) {
        i <- inside[flip==tail]
        q <- .np_conditional_range_tile(plan,at[i],gnn)
        if (tail) q <- .np_conditional_reflected_response(q,gnn)
        state <- cache(q,donor(q,rep.int(1L,n)))
        rows <- factor(q,state,seq_along(i))
        F[i,] <- if (tail) -rows else rows
        rm(state,rows)
      }
    }
    se[at] <- sqrt(rowSums(F^2))
    live <- which(se[at]>0)
    if (simulate) {
      stream <- .np_bias_stream(start,.np_bias_process_draws(F,B,"gaussian",1L))
      if (!is.null(end) && !identical(end,stream$end))
        stop("bounded conditional Gaussian streams differ between grid tiles",call.=FALSE)
      end <- stream$end
      if (length(live)) maximum <- pmax(maximum,
        apply(abs(stream$value[live,,drop=FALSE]/se[at[live]]),2L,max))
    }
    if (beta.range && !is.null(p[["x2"]])) {
      ref <- .np_conditional_pair_profile_reference(p, response, unique(grid$y[at]), alpha,
                                                    size, empirical, beta.bounds)
    } else if (beta.range && !plan$cdf) {
      ref <- .np_conditional_density_spacing(p$x,response,p$gx,unique(grid$y[at]),
        p$index[,1L],p$index[,2L],beta.bounds,alpha,size,TRUE,estimated.hull=TRUE)
    } else ref <- .np_conditional_range_reference(p,response,unique(grid$y[at]),alpha,size,empirical)
    point[at,] <- ref$point
    panel[at,] <- ref$joint
  }
  if (simulate) assign(".Random.seed",end,.GlobalEnv)
  if (plan$cdf) {
    panel[,1L] <- pmax(0,pmin(point[,1L],panel[,1L]))
    panel[,2L] <- pmin(1,pmax(point[,2L],panel[,2L]))
  }
  crit <- if (simulate) unname(quantile(maximum,1-alpha,type=1L)) else 0
  p <- pmax(qnorm(1-alpha/2)*se,mu-point[,1L],point[,2L]-mu)+gap
  j <- pmax(p,crit*se+gap,mu-panel[,1L]+gap,panel[,2L]-mu+gap)
  b <- pmax(j,qnorm(1-alpha/(2*max(1L,size)))*se+gap)
  widths <- list(pointwise=p,simultaneous=j,bonferroni=b)
  bands <- lapply(widths,function(width)cbind(lower=mu-width,upper=mu+width))
  list(center=mu,original=orig,se=se,bands=bands,critical=crit,critical.units="standard deviations",
       alpha=alpha,B=if(simulate) B else 0L,physical.bandwidth=h,grid=grid,law="gaussian",
       correction="nearest-jackknife",calibration="symmetric-sd",
       conditioning="fitted response support and ranks held fixed during complete observation deletion",
       endpoint.construction=if (beta.range) "Gaussian delete-one factors, local response reference and pilot displacement" else "Gaussian delete-one factors, bounded-response and conditioning-tail references and pilot displacement",
       scope=if (beta.range) "experimental empirical-range beta conditional level on the finite grid" else "experimental bounded radial conditional level on the finite grid",
       structural.endpoints=which(exact),resolution.limited=FALSE,
       estimated.numerical.bytes=fixed+tile*per.target)
}
