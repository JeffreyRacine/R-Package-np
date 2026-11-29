# Fixed ranks, two marginal radii and a common resampled row index.
.np_udist_joint_nn_prepare <- function(bws, x, calibration, measure="CDF", dimension.pairs=FALSE) {
  d <- ncol(x)
  ann <- identical(bws$type, "adaptive_nn")
  if (!is.data.frame(x) || !(d %in% (if (dimension.pairs) 3:5 else 2L)) || nrow(x) < 3L ||
      !all(vapply(x, function(v) is.numeric(v) && all(is.finite(v)) && !anyDuplicated(v), logical(1))) ||
      !isTRUE(bws$ckerorder == 2L) || !bws$ckertype %in% c("gaussian","uniform","epanechnikov","beta") ||
      !bws$ckerbound %in% c("none","fixed","range"))
    stop(sprintf("joint nearest-neighbour %s pairs require %s untied continuous coordinates and a second-order kernel",
                 measure,if (dimension.pairs) "three through five" else "two"), call.=FALSE)
  lo <- bws[["ckerlb",exact=TRUE]]
  hi <- bws[["ckerub",exact=TRUE]]
  known <- identical(bws$ckerbound,"fixed")
  if (length(lo)!=d || length(hi)!=d || anyNA(c(lo,hi)) || any(lo>=hi) ||
      (identical(bws$ckertype,"beta") && any(!is.finite(hi-lo))) ||
      any(vapply(seq_len(d),function(j) any(x[[j]]<lo[j] | x[[j]]>hi[j]) ||
        (known && any(x[[j]]==lo[j] | x[[j]]==hi[j])),logical(1))))
    stop(sprintf("invalid fitted support for a joint nearest-neighbour %s",measure),call.=FALSE)
  n <- nrow(x)
  pkg <- getNamespaceName(environment(.np_physical_bandwidth))
  h <- .np_physical_bandwidth(bws)
  if (length(h)!=d) stop(sprintf("joint NN %s requires %s",measure,
    if (dimension.pairs) "one fitted rank per coordinate" else "two fitted ranks"),call.=FALSE)
  rank <- vapply(h,function(b) {
    value <- .Call("C_np_plot_ann_rank_decode",as.double(b),as.integer(n),PACKAGE=pkg)
    if (value$extended || value$distance.scale!=1 || value$lookup<1L || value$lookup+ann>n)
      stop(sprintf("joint NN %s requires an unscaled interior rank in %s",measure,if (dimension.pairs) "each coordinate" else "both coordinates"),call.=FALSE)
    as.integer(value$lookup+ann)
  },integer(1))
  list(joint.nn.cdf=TRUE,x=x,n=n,rank=rank,ann=ann,kernel=bws$ckertype,
       numeric.coordinate=rep(TRUE,d),lower=lo,upper=hi,known=known,
       plot.law="inid",plot.calibration=calibration)
}

.np_udist_joint_nn_value <- function(plan, counts, scale=1, corrected=TRUE) {
  active <- which(counts>0L)
  weights <- counts[active]
  density <- isTRUE(plan[["joint.density",exact=TRUE]])
  # An extra categorical donor row uses the same observation counts and
  # half-bandwidth steps as the existing continuous-plus-factor correction.
  grouped <- !is.null(plan[["ordinal",exact=TRUE]])
  if (grouped) {
    group.layer <- if (!corrected) 1L else if (scale==1) 2L else if (scale==1/sqrt(2)) 3L
    if (is.null(group.layer)) stop("unrecognized mixed density correction scale",call.=FALSE)
  }
  layers <- vector("list",length(plan$axis))
  for (j in seq_along(layers)) {
    axis <- plan$axis[[j]]
    lookup <- axis$order[counts[axis$order]>0L]
    sample <- rep.int(axis$x[lookup],counts[lookup])
    x <- axis$x[active]
    at <- if (axis$ann) x else axis$grid
    radius <- .np_marginal_nn_radius(sample,at,axis$rank)
    h <- radius*scale
    if (any(!is.finite(h)) || any(h<=0))
      stop("zero or undefined literal joint nearest-neighbour ",if(density)"density" else "CDF"," radius",call.=FALSE)
    delta <- outer(axis$grid,x,"-")
    rows <- if (density) function(r) .np_udens_joint_nn_rows(axis,x,delta,r)
            else function(r) .np_udist_nn_kernel_rows(axis,x,delta,r,FALSE)
    if (grouped && corrected) {
      # Keep the fitted radius exact at compact-kernel discontinuities.
      narrow <- if (group.layer==2L) radius/sqrt(2) else radius/2
      layers[[j]] <- list(main=rows(narrow),wide=rows(h))
    } else {
      layers[[j]] <- list(main=rows(h))
      if (corrected) layers[[j]]$wide <- rows(sqrt(2)*h)
    }
  }
  product <- function(which) {
    if (length(layers)>2L) {
      residual <- 0
      unit <- 1L
      for (j in seq_along(layers)) {
        axis <- layers[[j]][[which]][plan$axis[[j]]$map,,drop=FALSE]
        upper <- plan$upper[,j]
        residual <- residual*(upper+axis) + unit*axis
        unit <- unit*upper
      }
      return(drop(residual %*% weights)/sum(weights))
    }
    a <- layers[[1L]][[which]][plan$axis[[1L]]$map,,drop=FALSE]
    b <- layers[[2L]][[which]][plan$axis[[2L]]$map,,drop=FALSE]
    if (density) {
      product <- a*b
      if (grouped) {
        i <- group.layer-as.integer(which=="wide")
        product <- product*plan$ordinal[[i]][plan$group.map,plan$group[active],drop=FALSE]
      }
      return(drop(product %*% weights)/sum(weights))
    }
    # Each upper coordinate stores minus its survival. Expand the product
    # with the known unit term removed to retain very small upper-tail errors.
    residual <- a*b+plan$upper[,1L]*b+plan$upper[,2L]*a
    if (grouped) {
      i <- group.layer-as.integer(which=="wide")
      ordered <- plan$ordinal[[i]][plan$group.map,plan$group[active],drop=FALSE]
      residual <- residual*(plan$upper[,3L]+ordered) + (plan$upper[,1L]*plan$upper[,2L])*ordered
    }
    drop(residual %*% weights)/sum(weights)
  }
  main <- product("main")
  if (corrected) 2*main-product("wide") else main
}

.np_udist_joint_nn_plan <- function(state,g) {
  axis <- lapply(seq_along(state$x),function(j) {
    x <- state$x[[j]]; eval <- unique(g[[j]]); pivot <- median(x)
    list(x=x,grid=eval,map=match(g[[j]],eval),order=order(x),ann=state$ann,rank=state$rank[j],
         bounds=c(state$lower[j],state$upper[j]),bounded=TRUE,kernel=state$kernel,tail.pivot=pivot)
  })
  if (isTRUE(state[["joint.nn.density",exact=TRUE]]))
    return(list(joint.density=TRUE,grid=g,axis=axis))
  upper <- do.call(cbind,lapply(seq_along(axis),function(j) g[[j]]>axis[[j]]$tail.pivot))
  list(joint.orthant=TRUE,grid=g,axis=axis,upper=upper)
}

# Detect undefined radii on the draw owner before MPI dispatch.
.np_udist_joint_nn_check_draw <- function(state,plan,counts) {
  hits <- lapply(plan$axis, function(axis) {
    if (state$ann) seq_len(state$n) else which(axis$x %in% axis$grid)
  })
  function(start,end) {
    ct <- counts(start,end)
    for (j in seq_along(hits)) {
      if (length(hits[[j]]) && any(ct[hits[[j]],,drop=FALSE]>=state$rank[j]))
        stop("a resampled row gives a zero literal joint nearest-neighbour ",
             if (isTRUE(plan[["joint.density",exact=TRUE]])) "density" else "CDF"," radius",call.=FALSE)
    }
    ct
  }
}

.np_udist_joint_nn_inference <- function(state,grid,alpha,B,bands) {
  face <- .np_udist_orthant_faces(state,grid,alpha)
  m <- nrow(grid); n <- state$n
  mixed <- isTRUE(state[["mixed.nn.cdf",exact=TRUE]])
  multidimensional <- ncol(grid)>2L
  if (mixed && identical(state$kernel, "beta") && !state$known) {
    numeric.grid <- grid[state$numeric.coordinate]
    outside <- vapply(seq_along(numeric.grid), function(j)
      any(numeric.grid[[j]] < state$lower[j] | numeric.grid[[j]] > state$upper[j]), logical(1L))
    if (any(outside)) stop("mixed beta CDF targets must lie inside the fitted support", call. = FALSE)
  }
  joint.gaussian <- isTRUE(state[["gaussian.joint.nn",exact=TRUE]])
  gaussian <- (mixed || joint.gaussian) && identical(state$plot.law,"gaussian")
  domain <- state[["normal.domain",exact=TRUE]]
  if (!is.null(domain) && multidimensional) {
    continuous <- grid[state$numeric.coordinate]
    inside <- vapply(seq_along(continuous), function(j)
      all(is.finite(continuous[[j]]) & continuous[[j]] >= domain$continuous[1L,j] &
          continuous[[j]] <= domain$continuous[3L,j]), logical(1L))
    at.median <- vapply(seq_along(continuous), function(j)
      all(continuous[[j]] == domain$continuous[2L,j]), logical(1L))
    ordered <- grid[[which(!state$numeric.coordinate)]]
    if (!identical(bands, "pointwise") || !all(inside) ||
        sum(!at.median) + any(as.character(ordered) != domain$ordered) > 1L)
      stop("mixed uniform adaptive normal-SD requires a central pointwise median slice; use xq=.5 and xtrim=.1",
           call. = FALSE)
  } else if (!is.null(domain)) {
    targets <- grid[[which(state$numeric.coordinate)]]
    if (!identical(bands,"pointwise") || any(!is.finite(targets)) ||
        any(targets < domain[1L] | targets > domain[2L]))
      stop("mixed nearest-neighbour normal-SD bands require pointwise targets between the 5th and 95th sample percentiles of the continuous variable; use xtrim=.05 for an interior plot",call.=FALSE)
  }
  simulate <- !gaussian || any(bands != "pointwise")
  if (!mixed && any(vapply(seq_along(grid),function(j) any(grid[[j]]<state$lower[j]|grid[[j]]>state$upper[j]),logical(1))))
    stop("joint NN CDF targets must lie inside the fitted support",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"joint NN CDF draws")
  if (B<2L) stop("joint NN CDF needs at least two draws",call.=FALSE)
  edge <- face$edge; take <- which(!edge); size <- nrow(unique(grid[take,,drop=FALSE]))
  mu <- original <- as.numeric(face$one); se <- numeric(m)
  if (mixed && any(face$one)) {
    group <- state$x[[which(!state$numeric.coordinate)]]
    last <- nlevels(group)
    original[face$one] <- 1+mean(.np_udist_mixed_nn_ordered(last,as.integer(group),state$lambda,TRUE))
  }
  intervals <- lapply(bands,function(b) array(rep(mu,2L),c(m,2L,1L)))
  names(intervals) <- bands
  crit <- 0
  if (size) {
    g <- grid[take,,drop=FALSE]
    if (joint.gaussian || (gaussian && multidimensional)) {
      values <- .np_udist_joint_nn_gaussian_values(state,g,if (simulate) B else 1L)
      main <- values$main
      pilot <- values$pilot
      offset <- if (mixed) values$offset else
        as.numeric(g[[1L]]>median(state$x[[1L]]) & g[[2L]]>median(state$x[[2L]]))
      original[take] <- values$first+offset
      mu[take] <- main+offset
      se[take] <- values$se
      if (any(!is.finite(c(values$first,main,pilot,values$se))))
        stop("nonfinite joint nearest-neighbour Gaussian CDF",call.=FALSE)
      maximum <- .np_udist_joint_nn_gaussian_maximum(values$factor,values$se,if (simulate) B else 0L,
                                                       values$wave,alpha)
    } else {
      workspace <- .np_marginal_nn_workspace(n,nrow(g),if (simulate) B else 1L)
      if (multidimensional) {
        extra <- 8*as.double(n)*(ncol(g)-2L)*(4*nrow(g)+8)
        if (!is.finite(extra) || workspace$budget+extra>256*1024^2)
          stop("joint CDF pairs workspace exceeds 256 MiB per process",call.=FALSE)
      }
      plan <- if (mixed) .np_udist_mixed_nn_plan(state,g) else .np_udist_joint_nn_plan(state,g)
      evaluate <- if (mixed && !multidimensional) .np_udist_mixed_nn_value else .np_udist_joint_nn_value
      offset <- if (multidimensional) as.numeric(rowSums(plan$upper)==ncol(g)) else as.numeric(plan$upper[,1L] & plan$upper[,2L])
      ones <- rep.int(1L,n)
      first <- evaluate(plan,ones,corrected=FALSE)
      main <- evaluate(plan,ones)
      pilot <- evaluate(plan,ones,scale=1/sqrt(2))
      original[take] <- first+offset; mu[take] <- main+offset
      if (gaussian) {
        factor <- .np_udist_mixed_nn_jackknife(plan)
        se[take] <- sqrt(rowSums(factor^2))
        Z <- if (simulate) .np_bias_process_draws(factor,B,"gaussian",NULL) else matrix(numeric(),nrow(g),0L)
      } else {
        # Check native zero-radius refusals on the manager before dispatching a draw.
        counts <- function(start,end) rmultinom(end-start+1L,n,rep.int(1/n,n))
        draw <- .np_udist_joint_nn_check_draw(state,plan,counts)
        draws <- .np_marginal_nn_pairs_draws(plan,B,workspace,block.draw=draw,n=n)
        Z <- draws-main
      }
      if (any(!is.finite(c(first,main,pilot,Z))))stop("nonfinite joint NN CDF process",call.=FALSE)
    }
    if (multidimensional) {
      k <- vapply(seq_len(nrow(g)),function(i) {
        sum(Reduce(`&`,lapply(seq_along(g),function(j) state$x[[j]]<=g[[j]][i])))
      },integer(1L))
      local <- .np_orthant_count_limits(k,n,alpha/2)
      if (mixed) {
        levels <- nlevels(state$x[[which(!state$numeric.coordinate)]])
        family <- .np_udist_dimension_gnn_bracket(k,n,2L,alpha,ordered.levels=levels)
      } else {
        local <- .np_udist_orthant_extreme_limits(local,state$x,g,alpha)
        family <- .np_udist_dimension_gnn_bracket(k,n,ncol(g),alpha)
      }
      local <- local-offset
      guard <- global <- family-offset
    } else {
      k <- vapply(seq_len(nrow(g)),function(i) sum(state$x[[1L]]<=g[[1L]][i] & state$x[[2L]]<=g[[2L]][i]),integer(1))
      local <- .np_orthant_count_limits(k,n,alpha/2)-offset
      global <- .np_orthant_count_limits(k,n,alpha/(2*size))-offset
      # At selected marginal extremes use the exact marginal order statistics.
      # The union bound needs no independence between the two coordinates.
      if (mixed) {
        j <- which(state$numeric.coordinate)
        bottom <- g[[j]] == min(state$x[[j]])
        top <- g[[j]] == max(state$x[[j]]) & as.integer(g[[3L-j]]) == nlevels(state$x[[3L-j]])
        u <- -expm1(log(alpha/2)/n)
      } else {
        bottom <- g[[1L]]==min(state$x[[1L]]) | g[[2L]]==min(state$x[[2L]])
        top <- g[[1L]]==max(state$x[[1L]]) & g[[2L]]==max(state$x[[2L]])
        u <- -expm1(log(alpha/4)/n)
      }
      guard <- global
      guard[bottom,1L] <- pmin(guard[bottom,1L],-offset[bottom])
      guard[bottom,2L] <- pmax(guard[bottom,2L],u-offset[bottom])
      upper.floor <- if (mixed) 1-u else max(0,1-2*u)
      guard[top,1L] <- pmin(guard[top,1L],upper.floor-offset[top])
      guard[top,2L] <- pmax(guard[top,2L],1-offset[top])
      # At a measured marginal extreme the pointwise threshold is sample-selected.
      # These order-statistic limits also enclose the fixed-threshold count interval.
      if (!mixed && (joint.gaussian || identical(state$plot.law, "inid"))) {
        local[bottom,1L] <- pmin(local[bottom,1L], -offset[bottom])
        local[bottom,2L] <- pmax(local[bottom,2L], u-offset[bottom])
        local[top,1L] <- pmin(local[top,1L], upper.floor-offset[top])
        local[top,2L] <- pmax(local[top,2L], 1-offset[top])
      }
    }
    q <- function(x,p) unname(quantile(x,p,type=1L))
    directional <- identical(state$plot.calibration,"asymmetric-sd")
    if (gaussian) {
      if (joint.gaussian) {
        reference <- .np_udist_joint_nn_probability_reference(state,g,k,alpha,size)
        if (!is.null(reference$point)) {
          selected <- reference$point - offset
          # Marginal order statistics already bound the two lower faces and joint upper corner.
          interior <- !(bottom | top)
          local[interior,1L] <- pmin(local[interior,1L], selected[interior,1L])
          local[interior,2L] <- pmax(local[interior,2L], selected[interior,2L])
        }
        family <- reference$family - offset
        gap <- abs(main-pilot)
        point <- pmax(qnorm(1-alpha/2)*se[take]+gap,main-local[,1L],local[,2L]-main)
        envelope <- .np_udist_nn_gaussian_envelope(main,se[take],point,gap,maximum[["raw"]],
          maximum[["standardized"]],guard,family[,1L],family[,2L],alpha,size)
      } else if (multidimensional) {
        gap <- abs(main-pilot)
        point <- pmax(qnorm(1-alpha/2)*se[take]+gap,main-local[,1L],local[,2L]-main)
        envelope <- .np_udist_nn_gaussian_envelope(main,se[take],point,gap,maximum[["raw"]],
          maximum[["standardized"]],guard,global[,1L],global[,2L],alpha,size)
      } else envelope <- .np_udist_mixed_nn_gaussian(plan,main,pilot,se[take],Z,k,n,local,guard,alpha,size)
      pts <- envelope$point
      joint <- envelope$joint
      bf <- envelope$bonf
      crit <- envelope$critical
    } else if (identical(state$plot.calibration,"pairs-percentile")) {
      cuts <- vapply(seq_len(nrow(g)),function(i) q(draws[i,],c(alpha/(2*size),alpha/2,1-alpha/2,1-alpha/(2*size))),numeric(4L))
      crit <- q(apply(abs(Z),2L,max),1-alpha)
      zz <- .np_marginal_nn_pairs_limits(main,pilot,cuts,crit,c("pointwise","simultaneous","bonferroni"),alpha,local)
      se[take] <- apply(Z,1L,sd)
      pts <- matrix(zz$pointwise,ncol=2L)
      joint <- matrix(zz$simultaneous,ncol=2L)
      bf <- matrix(zz$bonferroni,ncol=2L)
    } else {
      s <- .np_plot_ordered_pairs_sd(Z,alpha,size,directional,TRUE,"joint NN CDF")
      se[take] <- s$se
      crit <- q(s$maximum,1-alpha)
      make <- function(critical,lo,hi) {
        gap <- abs(main-pilot)
        l <- pmin(main-critical*s$scales[,1L]-gap,lo)
        h <- pmax(main+critical*s$scales[,2L]+gap,hi)
        if (!directional) {r <- pmax(main-l,h-main);l <- main-r; h <- main+r}
        cbind(l,h)
      }
      pts <- make(s$cuts[,1L],local[,1L],local[,2L])
      joint <- make(crit,pmin(pts[,1L],guard[,1L]),pmax(pts[,2L],guard[,2L]))
      bf <- make(s$cuts[,2L],pmin(joint[,1L],global[,1L]),pmax(joint[,2L],global[,2L]))
    }
    joint[,1L] <- pmin(joint[,1L],guard[,1L]); joint[,2L] <- pmax(joint[,2L],guard[,2L])
    bf[,1L] <- pmin(joint[,1L],bf[,1L],global[,1L]);bf[,2L] <- pmax(joint[,2L],bf[,2L],global[,2L])
    values <- list(pointwise=pts,simultaneous=joint,bonferroni=bf)
    for(b in bands)intervals[[b]][take,,1L] <- values[[b]]+offset
  }
  resolution <- if(size && simulate) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),
    if (gaussian) "simultaneous" else bands)
  if (size && identical(state$plot.calibration,"pairs-percentile"))
    resolution <- .np_marginal_nn_resolution(B,size,alpha,bands,"CDF")
  list(center=mu,original.center=original,se=se,intervals=intervals,resolution=resolution,
       settings=list(construction=if (mixed) "continuous and ordered nearest-neighbour lower-orthant envelope"
                               else if (multidimensional) "multivariate generalized-neighbour lower-orthant envelope"
                               else "bivariate nearest-neighbour lower-orthant envelope",
         law=state$plot.law,calibration=state$plot.calibration,B=B,draws=if(size && simulate)B else 0L,alpha=alpha,
         critical=crit,sample.size=n,stochastic.family.size=size,structural.endpoints=which(edge),
         endpoint.construction=if (joint.gaussian && isTRUE(state[["extrema.surface",exact=TRUE]]) && n>4L)
           "Gaussian delete-one process with marginal extremes and extrema-conditional orthant bounds"
         else if (joint.gaussian && isTRUE(state[["extrema.pointwise", exact=TRUE]]) && n>4L)
           "Gaussian delete-one process with marginal extremes, extrema-conditional pointwise and uniform simultaneous and Bonferroni orthant bounds"
         else if (joint.gaussian)
           "Gaussian delete-one process with local pointwise counts and marginal extreme limits; simultaneous and Bonferroni bands include uniform orthant bounds"
         else if (gaussian && multidimensional) "Gaussian two-radius delete-one process with pilot displacement and uniform lower-orthant bounds across ordered thresholds"
         else if (gaussian) "Gaussian delete-one process, pilot displacement and uniform empirical CDF limits across ordered cutoffs"
         else if (multidimensional) "joint pairs with fitted sample-specific radii, pilot displacement and uniform orthant bounds"
                               else "joint pairs with pilot displacement, orthant counts and marginal extreme bounds"))
}
