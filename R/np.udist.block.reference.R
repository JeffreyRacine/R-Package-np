# Compare the paired block bootstrap with the empirical CDF of consecutive
# time groups. The reference needs weak dependence and sufficiently long groups.
.np_udist_block_reference <- function(state, grid, alpha, B, bands) {
  density <- isTRUE(state[["time.group.density", exact = TRUE]])
  calibration <- state[["plot.calibration", exact=TRUE]]
  sd.band <- isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd"))
  bounded.reference <- density && isTRUE(state[["bounded.reference",exact=TRUE]])
  use.spacing <- density && (sd.band || bounded.reference)
  bounded.cdf <- isTRUE(state[["block.fixed.cdf",exact=TRUE]])
  bounded.nn.cdf <- isTRUE(state[["block.nn.cdf",exact=TRUE]])
  higher.nn.cdf <- !density && !is.null(state[["block.kernel.order",exact=TRUE]])
  joint.density <- density && isTRUE(state[["time.joint.density",exact=TRUE]])
  joint.cdf <- isTRUE(state[["block.joint.cdf",exact=TRUE]])
  bounded.time <- bounded.cdf || bounded.nn.cdf
  asymmetric <- identical(calibration,"asymmetric-sd")
  nearest.density <- isTRUE(state[["time.group.nn", exact=TRUE]])
  nearest <- nearest.density || isTRUE(state[["nn.percentile", exact = TRUE]])
  joint.nn <- joint.cdf && isTRUE(state[["joint.nn.cdf",exact=TRUE]])
  if (joint.cdf) {
    faces <- .np_udist_orthant_faces(state,grid,alpha)
    if (joint.nn && any(vapply(1:2,function(j) any(grid[[j]]<state$lower[j] | grid[[j]]>state$upper[j]),logical(1))))
      stop("joint NN CDF targets must lie inside the fitted support",call.=FALSE)
  } else if (joint.density) {
    if (!is.data.frame(grid) || !nrow(grid) || !identical(names(grid),names(state$x)))
      stop("invalid joint density evaluation grid",call.=FALSE)
  } else if (nearest || density || bounded.cdf) {
    if (!is.data.frame(grid) || !identical(names(grid), names(state$x)) || !nrow(grid) ||
        !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
        (!is.null(state$bounds) && any(grid[[1L]] < state$bounds[1L] | grid[[1L]] > state$bounds[2L])))
      stop("invalid nearest-neighbour block CDF targets", call. = FALSE)
  } else .np_udist_bc_grid(state,grid)
  B <- .np_plot_gaussian_integer(B,"block reference draws")
  if (B<2L || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid CDF block count or confidence level",call.=FALSE)
  n <- state$n; m <- nrow(grid); grid.x <- grid[[1L]]; x <- state$x[[1L]]
  bounds <- if (bounded.time) {
    if (state$known) state$bounds
  } else if (nearest) state$bounds else if (identical(state$metadata$kernel,"beta2"))
    c(state$beta$lower,state$beta$upper)
  edge <- if (joint.cdf) faces$edge else if (!density && length(bounds)) grid.x %in% bounds else rep(FALSE,m)
  size <- if (joint.cdf || joint.density) nrow(unique(grid[!edge,,drop=FALSE])) else length(unique(grid.x[!edge]))
  if (joint.nn) {
    work <- .np_marginal_nn_workspace(n,min(25L,m),B)
    required <- work$budget
    limit <- 256*1024^2
    ones <- rep.int(1L,n)
  } else if (nearest) {
    work <- .np_marginal_nn_workspace(n,min(25L,m),B)
    required <- work$budget
    limit <- 256*1024^2
    plan <- list(sorted=x[state$order], order=state$order, kernel=state$kernel, rank=state$rank,
                 ann=state$ann, bounds=bounds)
    if (bounded.nn.cdf) {
      plan$bounded <- TRUE
      plan$bounds <- state$bounds
    }
    if (higher.nn.cdf) plan$kernel.order <- state$block.kernel.order
    if (bounded.nn.cdf || higher.nn.cdf) plan$tail.pivot <- median(x)
    if(nearest.density) {
      plan$density <- TRUE
      plan$two.scale <- TRUE
    }
    ones <- rep.int(1L,n)
  } else if (density || bounded.cdf || joint.cdf) {
    # Includes three donor matrices, block counts, tiled draws and group references.
    required <- 8*(20*as.double(m)+20*as.double(B)+18*as.double(n)*min(25L,m)+
                     12*as.double(B)*min(25L,m)+8*as.double(n)*min(B,128L))
    limit <- 256*1024^2
  } else {
    required <- .np_udist_bc_budget(state,m,B,25L)$bytes
    limit <- state$max.bytes
  }
  if (joint.density) required <- required+8*(8*as.double(n)+4*as.double(m)+4*as.double(B))
  if (sd.band) required <- required+8*(10*as.double(m)+12*as.double(B)+2*as.double(n))
  if (required+8*(32*as.double(m)+12*n+128L*25L)>limit)
    stop("CDF block reference exceeds the memory budget",call.=FALSE)
  groups <- split(seq_len(n),cut(seq_len(n),breaks=8L,labels=FALSE))
  if (length(groups)!=8L || any(lengths(groups)<2L))
    stop("CDF block reference requires eight time groups with two or more observations",call.=FALSE)
  sign <- cbind(1L,as.matrix(expand.grid(rep(list(c(-1,1)),7L))))
  span <- as.integer(floor(n^(2/3))); index <- seq_len(n-span+1L)
  q <- function(v,p) unname(quantile(v,p,type=1L))
  law <- state$plot.law; len <- state$plot.block.selection$length
  if (nearest || joint.nn) draw <- .np_block_counts_drawer(n,B,len,law)
  if (size) {
    start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    .np_bias_replay_check(law,len,m>25L,retained=FALSE,seed=start)
    end <- NULL
  }
  center <- original <- se <- fn <- group.mean <- group.se <- numeric(m)
  roots <- numeric(B); subset.max <- numeric(length(index)); sign.max <- numeric(nrow(sign))
  adjusted <- alpha/(2*max(1L,size))
  if (sd.band) {
    scales <- cuts <- matrix(0,m,2L)
    window.radius <- numeric(m)
  } else tails <- matrix(0,m,4L)
  if (joint.density) {
    spacing <- .np_udens_profile_window(state,grid,alpha,list(groups=groups,span=span,index=index))
    window.scale <- numeric(m)
    if (sd.band) raw.max <- numeric(B)
  } else if (use.spacing) spacing <- matrix(0,m,2L)
  for (i in seq.int(1L,m,by=25L)) {
    ii <- seq.int(i,min(m,i+24L)); g <- grid[ii,,drop=FALSE]
    live <- which(!edge[ii]); at <- ii[live]
    if (joint.nn) {
      if (!length(live)) next
      plan <- .np_udist_joint_nn_plan(state,g[live,,drop=FALSE])
      offset <- as.numeric(plan$upper[,1L] & plan$upper[,2L])
      main <- .np_udist_joint_nn_value(plan,ones)
      center[at] <- offset+main
      original[at] <- offset+.np_udist_joint_nn_value(plan,ones,corrected=FALSE)
    } else if (nearest) {
      plan$grid <- grid.x[ii]
      if(nearest.density) {
        center[ii] <- .np_udens_nn_two_scale(plan,ones)
        original[ii] <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE)
        if (bounded.reference) {
          # Use the exact fitted radius in the pilot's wide term. A rounded
          # scale round-trip can include the kth donor of an open uniform kernel.
          fine <- .np_udens_nn_two_scale(plan,ones,scale=1/sqrt(2),corrected=FALSE,donor.rows=TRUE)
          fitted.rows <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE,donor.rows=TRUE)
          rows <- list(pilot=2*fine-fitted.rows)
        } else rows <- list(pilot=.np_udens_nn_two_scale(plan,ones,scale=1/sqrt(2),donor.rows=TRUE))
      } else {
        center[ii] <- .np_udist_nn_pairs_value(plan,ones,observed=TRUE)
        original[ii] <- .np_udist_nn_pairs_value(plan,ones,corrected=FALSE,observed=TRUE)
      }
    } else if (density) {
      rows <- .np_udens_time_group_rows(state,g)
      center[ii] <- rows$center; original[ii] <- rows$original.center
    } else if (joint.cdf) {
      first <- .np_udist_orthant_donors(state,g,1L)
      mid <- .np_udist_orthant_donors(state,g,2L)
      A <- 2*mid-first
      center[ii] <- rowMeans(A)
      original[ii] <- rowMeans(first)
      rows <- list(factor=(A-center[ii])/n)
    } else if (bounded.cdf) {
      upper <- g[[1L]] > state$pivot
      first <- .np_udist_block_cdf_layer(x,g[[1L]],state$bandwidth,state$kernel,state$bounds,upper)
      wide <- .np_udist_block_cdf_layer(x,g[[1L]],sqrt(2)*state$bandwidth,state$kernel,state$bounds,upper)
      mu <- rowMeans(first)
      contrast <- first-wide
      delta <- rowMeans(contrast)
      original[ii] <- upper+mu
      center[ii] <- upper+(mu+delta)
      rows <- list(factor=((first-mu)+(contrast-delta))/n)
    } else {
      rows <- .np_udist_bc_rows(state,g)
      center[ii] <- rows$center; original[ii] <- rows$original.center
    }
    if (!length(at)) next
    stream <- if (joint.nn) {
      checked <- .np_udist_joint_nn_check_draw(state,plan,draw)
      .np_bias_stream(start,.np_marginal_nn_pairs_draws(plan,B,work,block.draw=checked,n=n)-main)
    } else if (nearest) {
      plan$grid <- grid.x[at]
      .np_bias_stream(start, .np_marginal_nn_pairs_draws(plan,B,work,block.draw=draw)-center[at])
    } else .np_bias_stream(start,.np_bias_process_draws(rows$factor[live,,drop=FALSE],B,law,len))
    if (!is.null(end) && !identical(end,stream$end)) stop("CDF block streams diverged between tiles",call.=FALSE)
    end <- stream$end; root <- stream$value
    if (sd.band) {
      z <- .np_plot_ordered_pairs_sd(root,alpha,size,asymmetric,TRUE,"marginal block")
      se[at] <- z$se; scales[at,] <- z$scales; cuts[at,] <- z$cuts
      roots <- pmax(roots,z$maximum)
      if (joint.density) raw.max <- pmax(raw.max,apply(abs(root),2L,max))
    } else {
      se[at] <- apply(root,1L,sd)
      if (bounded.time || joint.nn || identical(state$metadata$kernel, "beta2")) {
        for (i in which(se[at] < sqrt(.Machine$double.xmin))) {
          v <- root[i, ]
          peak <- max(abs(v))
          if (peak > 0) se[at[i]] <- peak * sd(v / peak)
        }
      }
      roots <- pmax(roots,apply(abs(root),2L,max))
    }
    for (j in seq_along(at)) {
      z <- at[j]
      if (!sd.band) tails[z,] <- q(root[j,],c(adjusted,alpha/2,1-alpha/2,1-adjusted))
      H <- if (joint.cdf) {
        inside <- rep(TRUE,n)
        for (coord in seq_along(grid)) inside <- inside & state$x[[coord]]<=grid[[coord]][z]
        as.integer(inside)
      } else if (density) rows$pilot[live[j],] else as.integer(x<=grid.x[z])
      fn[z] <- mean(H)
      means <- vapply(groups,function(k) mean(H[k]),0.)
      group.mean[z] <- mean(means)
      group.se[z] <- sd(means)/sqrt(8.)
      cs <- c(0,cumsum(as.double(H)))
      windows <- (cs[index+span]-cs[index])/span
      deviations <- abs(windows-fn[z])
      if (joint.density) {
        peak <- max(deviations)
        if (peak>0) {
          window.scale[z] <- peak*sqrt(mean((deviations/peak)^2))
          if (window.scale[z]==0) stop("unrepresentable joint density window scale",call.=FALSE)
          subset.max <- pmax(subset.max,deviations/window.scale[z])
        }
      } else subset.max <- pmax(subset.max,deviations)
      if (sd.band) window.radius[z] <- q(deviations,1-alpha)*sqrt(span/(n-span))
      if (use.spacing && !joint.density)
        spacing[z,] <- .np_udens_ordered_spacing(x,grid.x[z],state$bounds,groups,index,span,alpha,
          empirical=isTRUE(state[["empirical.bounds",exact=TRUE]]))
      if (group.se[z]>0) {
        dev <- means-group.mean[z]; sq <- sum(dev^2)
        total <- drop(sign%*%dev)
        den <- sqrt(pmax(0,(8*sq-total^2)/7))
        ok <- den>1e-10*sqrt(sq)
        pivot <- numeric(length(total))
        pivot[ok] <- abs(total[ok])/den[ok]
        pivot[!ok & abs(total)>1e-10*sqrt(sq)] <- Inf
        sign.max <- pmax(sign.max,pivot)
      }
    }
  }
  if (joint.cdf && any(edge))
    center[edge] <- original[edge] <- as.numeric(faces$one[edge])
  if (bounded.nn.cdf || higher.nn.cdf) {
    upper <- grid.x>plan$tail.pivot
    center[upper] <- 1+center[upper]
    original[upper] <- 1+original[upper]
  }
  if (size) assign(".Random.seed",end,envir=.GlobalEnv)
  crit <- q(roots,1-alpha)
  subsample <- q(subset.max,1-alpha)*sqrt(span/(n-span))
  if (joint.density) subsample <- window.scale*subsample
  # An infinite sign pivot has its defined multiplicity-adjusted t cap.
  qt.point <- qt(1-alpha/2,7)
  qt.bonf <- qt(1-adjusted,7)
  qt.joint <- min(qt.bonf,max(qt.point,q(sign.max,1-alpha)))
  if (!density && (sd.band || bounded.time || joint.cdf)) {
    # This Wilson reference approximates independent blocks under weak dependence.
    neff <- n/len
    normal <- qnorm(1-alpha/2)
    norm <- 1+normal^2/neff
    mid <- (fn+normal^2/(2*neff))/norm
    rad <- normal*sqrt(fn*(1-fn)/neff+normal^2/(4*neff^2))/norm
  }
  if (sd.band && density) {
    dl <- pmin(0,fn-center); du <- pmax(0,fn-center)
    point <- cbind(pmin(center-scales[,1L]*cuts[,1L]+dl,group.mean-qt.point*group.se,
                        fn-window.radius,spacing[,1L]),
                   pmax(center+scales[,2L]*cuts[,1L]+du,group.mean+qt.point*group.se,
                        fn+window.radius,spacing[,2L]))
    left <- scales[,1L]*crit
    right <- scales[,2L]*crit
    if (joint.density) {
      raw.critical <- q(raw.max,1-alpha)
      left <- pmax(left,raw.critical)
      right <- pmax(right,raw.critical)
    }
    joint <- cbind(pmin(point[,1L],center-left+dl,fn-subsample,group.mean-qt.joint*group.se),
                   pmax(point[,2L],center+right+du,fn+subsample,group.mean+qt.joint*group.se))
    bonf <- cbind(pmin(joint[,1L],center-scales[,1L]*cuts[,2L]+dl,group.mean-qt.bonf*group.se),
                  pmax(joint[,2L],center+scales[,2L]*cuts[,2L]+du,group.mean+qt.bonf*group.se))
  } else if (sd.band) {
    point <- cbind(pmin(center-scales[,1L]*cuts[,1L],pmax(0,group.mean-qt.point*group.se),
                        pmax(0,fn-window.radius),mid-rad),
                   pmax(center+scales[,2L]*cuts[,1L],pmin(1,group.mean+qt.point*group.se),
                        pmin(1,fn+window.radius),mid+rad))
    joint <- cbind(pmin(point[,1L],center-crit*scales[,1L],pmax(0,fn-subsample),pmax(0,group.mean-qt.joint*group.se)),
                   pmax(point[,2L],center+crit*scales[,2L],pmin(1,fn+subsample),pmin(1,group.mean+qt.joint*group.se)))
    bonf <- cbind(pmin(joint[,1L],center-scales[,1L]*cuts[,2L],pmax(0,group.mean-qt.bonf*group.se)),
                  pmax(joint[,2L],center+scales[,2L]*cuts[,2L],pmin(1,group.mean+qt.bonf*group.se)))
  } else if (density) {
    dl <- pmin(0,fn-center); du <- pmax(0,fn-center)
    point <- cbind(pmin(center+pmin(0,tails[,2])+dl,group.mean-qt.point*group.se),
                   pmax(center+pmax(0,tails[,3])+du,group.mean+qt.point*group.se))
    if (bounded.reference) {
      point[,1L] <- pmin(point[,1L],spacing[,1L])
      point[,2L] <- pmax(point[,2L],spacing[,2L])
    }
    joint <- cbind(pmin(point[,1],center+dl-crit,fn-subsample,group.mean-qt.joint*group.se),
                   pmax(point[,2],center+du+crit,fn+subsample,group.mean+qt.joint*group.se))
    bonf <- cbind(pmin(joint[,1],center+tails[,1],group.mean-qt.bonf*group.se),
                  pmax(joint[,2],center+tails[,4],group.mean+qt.bonf*group.se))
  } else {
    point <- cbind(pmin(center,center+tails[,2],pmax(0,group.mean-qt.point*group.se)),
                   pmax(center,center+tails[,3],pmin(1,group.mean+qt.point*group.se)))
    if (bounded.time || joint.cdf) {
      point[,1L] <- pmin(point[,1L],mid-rad)
      point[,2L] <- pmax(point[,2L],mid+rad)
    }
    joint <- cbind(pmin(point[,1],center-crit,pmax(0,fn-subsample),pmax(0,group.mean-qt.joint*group.se)),
                   pmax(point[,2],center+crit,pmin(1,fn+subsample),pmin(1,group.mean+qt.joint*group.se)))
    bonf <- cbind(pmin(joint[,1],center+tails[,1],pmax(0,group.mean-qt.bonf*group.se)),
                  pmax(joint[,2],center+tails[,4],pmin(1,group.mean+qt.bonf*group.se)))
  }
  pack <- function(z) {
    if (sd.band && !asymmetric) {
      half <- pmax(center-z[,1L],z[,2L]-center)
      z <- cbind(center-half,center+half)
    }
    if (any(edge)) z[edge,] <- cbind(center[edge],center[edge])
    array(z,c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  }
  result <- list(center=center,original.center=original,se=se,
       intervals=lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],pack),
       resolution=.np_marginal_nn_resolution(B,size,alpha,bands,"CDF"),
       settings=list(construction="time-group empirical CDF and block pairs",calibration="pairs-percentile",
         law=law,block.selection=state$plot.block.selection,alpha=alpha,B=B,draws=if(size)B else 0L,
         corrected=TRUE,critical=crit,critical.units="CDF",sign.critical=qt.joint,
         subsample.radius=subsample,subsample.length=span,stochastic.family.size=size,
         structural.endpoints=which(edge),
         endpoint.construction="paired block roots with time-group t and overlapping subsample references"))
  if (density) {
    result$bands <- result$intervals
    result$resolution <- .np_marginal_nn_resolution(B,size,alpha,bands,"density")
    result$settings$construction <- "time-group pilot density and block pairs"
    result$settings$critical.units <- "density"
    result$settings$endpoint.construction <- "literal block pairs, bandwidth sensitivity, time-group t and overlapping density subsamples"
  }
  if (sd.band) {
    if (size) {
      result$resolution <- .np_band_resolution(B,rep(if(density)"density" else "CDF",size),alpha,rep(TRUE,size),bands)
      result$resolution$calibration <- calibration
    }
    result$settings$calibration <- calibration
    result$settings$critical.units <- "standardized block resampling error"
    result$settings$endpoint.construction <- if(density)
      "standardized ordered pairs, bandwidth sensitivity, density spacing and overlapping windows"
      else "standardized ordered pairs, local block-length Wilson and overlapping-window reference"
  }
  if (bounded.time) {
    result$settings$center.construction <- "twice the fitted CDF minus the wider-bandwidth CDF"
    result$settings$endpoint.construction <- "ordered pairs, consecutive time groups, overlapping windows and a block-length Wilson reference"
  }
  if (higher.nn.cdf) {
    result$settings$center.construction <- if (state$block.kernel.order==8L)
      "signed two-scale eighth-order CDF" else "next even-order CDF at fitted radii"
  }
  if (joint.cdf) {
    result$settings$construction <- "time-group lower-orthant CDF and block pairs"
    result$settings$endpoint.construction <- "whole-row block pairs, lower-orthant time groups, block-length Wilson and overlapping windows"
    result$settings$center.construction <- if (joint.nn) "twice the fitted product CDF minus its wider-radius CDF"
      else "twice the finer product CDF minus the fitted CDF"
  }
  if (joint.density) {
    result$settings$construction <- "joint density pilot and ordered whole-row pairs"
    result$settings$endpoint.construction <- "whole-row blocks, joint profile mass per physical volume and standardized overlapping windows"
    result$settings$window.scale <- window.scale
    if (sd.band) result$settings$raw.critical <- raw.critical
  }
  if (nearest || joint.nn) result$settings$bandwidth.procedure <- list(
    rule="fitted neighbour count, physical radii recomputed on each block pairs sample")
  result
}

# Center lower-tail probabilities or negative survival probabilities while the
# relevant tail is still representable. Adding one later recovers a CDF level.
.np_udist_block_cdf_layer <- function(x, grid, h, kernel, bounds, upper) {
  lo <- bounds[1L]
  hi <- bounds[2L]
  if (identical(kernel, "beta")) {
    span <- hi-lo
    precision <- (span/h)^2
    if (!is.finite(precision))
      stop("unrepresentable beta concentration in ordered CDF rows", call. = FALSE)
    a <- 1+(x-lo)/span*precision
    b <- 1+(hi-x)/span*precision
    return(t(vapply(seq_along(grid), function(i) {
      if (upper[i]) -pbeta((hi-grid[i])/span,b,a)
      else pbeta((grid[i]-lo)/span,a,b)
    }, numeric(length(x)))))
  }
  lower <- switch(kernel,
    gaussian = pnorm,
    uniform = function(u) pmin(1,pmax(0,(1+u)/2)),
    epanechnikov = function(u) {
      t <- pmin(1,pmax(-1,u/sqrt(5)))
      (1+t)^2*(2-t)/4
    })
  left <- lower((lo-x)/h)
  right <- lower((x-hi)/h)
  mass <- (1-right)-left
  if (any(!is.finite(mass) | mass<=0))
    stop("unrepresentable truncated donor mass in ordered CDF rows", call. = FALSE)
  t(vapply(seq_along(grid), function(i) {
    if (upper[i]) -(lower((x-grid[i])/h)-right)/mass
    else (lower((grid[i]-x)/h)-left)/mass
  },numeric(length(x))))
}
