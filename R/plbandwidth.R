.np_plbandwidth_child_degree <- function(bw, engine = FALSE) {
  field <- if (isTRUE(engine)) "degree.engine" else "degree"
  deg <- bw[[field]]
  if ((is.null(deg) || !length(deg)) && !is.null(bw$regtype)) {
    ncon <- if (is.null(bw$ncon) || !length(bw$ncon)) 0L else as.integer(bw$ncon[1L])
    if (identical(bw$regtype, "lc") && ncon > 0L)
      return(rep.int(0L, ncon))
    if (identical(bw$regtype, "ll") && ncon > 0L)
      return(rep.int(1L, ncon))
  }
  if (is.null(deg) || !length(deg))
    return(integer(0L))
  as.integer(deg)
}

.np_plbandwidth_format_degree <- function(degree) {
  degree <- as.integer(degree)
  if (!length(degree))
    return("none")
  paste(degree, collapse = ", ")
}

.np_plbandwidth_child_degree_block <- function(bw) {
  paste0("\nDegree: ", .np_plbandwidth_format_degree(
    .np_plbandwidth_child_degree(bw)
  ))
}

plbandwidth <-
  function(bws = stop("plbandwidth: bws missing"),
           regtype = c("lc","ll","lp"),
           basis = c("glp","additive","tensor"),
           degree = NULL,
           bernstein.basis = FALSE,
           bwmethod = c("cv.ls","cv.aic"),
           bwscaling = FALSE,
           bwtype = c("fixed","generalized_nn","adaptive_nn"),
           ckertype = c("gaussian","epanechnikov","uniform"),
           ckerorder = c(2,4,6,8),
           ckerbound = c("none","range","fixed"),
           ckerlb = NULL,
           ckerub = NULL,
           ukertype = c("aitchisonaitken", "liracine"),
           okertype = c("liracine","wangvanryzin","racineliyan"),
           xdati, ydati, zdati,
           xnames, ynames, znames,
           nobs = NA,
           fval = NA,
           ifval = NA,
           num.feval = NA,
           num.feval.fast = NA,
           rows.omit = NA,
           bandwidth.compute = TRUE,
           total.time = NA,...){

    npRejectLegacyLpArgs(names(list(...)), where = "plbandwidth")
    spec <- npCanonicalConditionalRegSpec(
      regtype = regtype,
      basis = basis,
      degree = degree,
      bernstein.basis = bernstein.basis,
      ncon = sum(zdati$icon),
      where = "plbandwidth"
    )
    regtype <- spec$regtype
    basis <- spec$basis
    degree <- spec$degree
    bernstein.basis <- spec$bernstein.basis
    bwmethod = match.arg(bwmethod)
    bwtype = match.arg(bwtype)
    ckertype = match.arg(ckertype)
    ckerbound = match.arg(ckerbound)

    if(missing(ckerorder))
      ckerorder = 2
    else if (ckertype == "uniform")
      .np_warning("ignoring kernel order specified with uniform kernel type")
    else {
      kord = c(2,4,6,8) 
      if (!any(kord == ckerorder))
        stop("ckerorder must be one of ", paste(kord,collapse=" "))
    }

    ukertype = match.arg(ukertype)
    okertype = match.arg(okertype)
    cbounds <- npKernelBoundsResolve(
      dati = zdati,
      varnames = znames,
      kerbound = ckerbound,
      kerlb = ckerlb,
      kerub = ckerub,
      argprefix = "cker")
    bounded_nonfixed_supported <- bwtype %in% c("generalized_nn", "adaptive_nn")
    if (bwtype != "fixed" && cbounds$bound != "none" && !bounded_nonfixed_supported)
      stop("finite continuous kernel bounds require bwtype = \"fixed\"")
    ncon <- sum(zdati$icon)
    if (identical(spec$regtype.engine, "lp") && ncon > 0L && is.finite(nobs))
      npValidateLpBasisAdmission(
        basis = spec$basis.engine,
        degree = spec$degree.engine,
        nobs = nobs,
        where = "plbandwidth"
      )

    porder = switch( ckerorder/2, "Second-Order", "Fourth-Order", "Sixth-Order",
      "Eighth-Order" )
    ## chug chug
    sfactor <- lapply(seq_along(bws), function(i) { unlist(bws[[i]]$sfactor) })
    bandwidth <- lapply(seq_along(bws), function(i) { unlist(bws[[i]]$bandwidth) })
    sumNum <- lapply(seq_along(bws), function(i) { unlist(bws[[i]]$sumNum) })
    child.degree <- lapply(bws, .np_plbandwidth_child_degree)
    child.degree.engine <- lapply(bws, .np_plbandwidth_child_degree, engine = TRUE)
    degree.keys <- vapply(child.degree, paste, collapse = ",", character(1L))
    child.degree.common <- length(unique(degree.keys)) <= 1L

    names(sfactor) <- names(bandwidth) <- names(sumNum) <- rep("z", length(bws))

    if (length(rows.omit) == 0)
      rows.omit <- NA

    mybw = list(
      bw=bws,
      plmethod = "robinson",
      regtype = regtype,
      pregtype = switch(regtype,
        lc = "Local-Constant",
        ll = "Local-Linear",
        lp = "Local-Polynomial"),
      basis = basis,
      degree = degree,
      child.degree = child.degree,
      child.degree.engine = child.degree.engine,
      child.degree.common = child.degree.common,
      bernstein.basis = bernstein.basis,
      regtype.engine = spec$regtype.engine,
      basis.engine = spec$basis.engine,
      degree.engine = spec$degree.engine,
      bernstein.basis.engine = spec$bernstein.basis.engine,
      method = bwmethod,
      pmethod = bwmToPrint(bwmethod),
      scaling = bwscaling,
      pscaling = npBandwidthSummaryLabel(bwtype = bwtype, bwscaling = bwscaling),
      type = bwtype,
      ptype = bwtToPrint(bwtype),
      ckertype = ckertype,    
      ckerorder = ckerorder,
      ckerbound = cbounds$bound,
      ckerlb = cbounds$lb,
      ckerub = cbounds$ub,
      pckertype = cktToPrint(ckertype, order = porder, kerbound = cbounds$bound),
      ukertype = ukertype,
      pukertype = uktToPrint(ukertype),
      okertype = okertype,
      pokertype = oktToPrint(okertype),
      nobs = nobs,
      zndim = bws$yzbw$ndim,
      xndim = length(bws)-1,
      ncon = ncon,
      nuno = sum(zdati$iuno),
      nord = sum(zdati$iord),
      icon = zdati$icon,
      iuno = zdati$iuno,
      iord = zdati$iord,
      xdati = xdati,
      ydati = ydati,
      zdati = zdati,
      xnames = xnames,
      ynames = ynames,
      znames = znames,
      fval = fval,
      ifval = ifval,
      num.feval = num.feval,
      num.feval.fast = num.feval.fast,
      sfactor = sfactor,
      bandwidth = bandwidth,
      sumNum = sumNum,
      varnames = list(x = xnames, y = ynames, z = znames),
      vartitle = list(x = "Explanatory", y = "Dependent", z = "Explanatory"),
      vartitleabb = list(x = "Exp.", y = "Dep.", z = "Exp."),
      dati = list(x = xdati, y = ydati, z = zdati),
      rows.omit = rows.omit,
      nobs.omit = if (identical(rows.omit, NA)) 0 else length(rows.omit),
      total.time = total.time)

    mybw$klist = list(z = list(ckertype = ckertype,
                        ckerbound = cbounds$bound,
                        ckerlb = cbounds$lb,
                        ckerub = cbounds$ub,
                        pckertype = mybw$pckertype,
                        ukertype = ukertype,
                        pukertype = mybw$pukertype,
                        okertype = okertype,
                        pokertype = mybw$pokertype))

    if(!bandwidth.compute)
      mybw$pmethod <- "Manual"

    # Child descriptions follow the same declared response roles as the
    # outer object. This does not change their retained samples or bandwidths.
    for (i in seq_along(mybw$bw))
      mybw$bw[[i]] <- updateBwNameMetadata(list(ynames = c(ynames, xnames)[[i]]), mybw$bw[[i]])
    class(mybw) = "plbandwidth"
    mybw <- .np_ordered_bandwidth_contract(mybw)
    if(!any(is.na(mybw$bandwidth)))
      validateBandwidth(mybw)
    mybw
    
  }

.np_plbandwidth_header <- function(x) {
  joint <- inherits(x, "pljointbandwidth")
  cat("\nPartially Linear Model",
      "\nRegression data (", x$nobs, " observations,\n",
      if (joint) length(x$xnames) else x$xndim, " linear parametric variable(s) ",
      if (joint) length(x$znames) else x$zndim, " nonparametric variable(s)):\n",
      "Partially Linear Method (plmethod): ", if (joint) "joint.cv" else "robinson", "\n", sep = "")
}

# The joint criterion selects one regression smoother for all residualizations.
# Build its reporting metadata from the saved winner, without evaluating CV.
.np_pljoint_bw_report <- function(x, detail = FALSE) {
  s <- x$smoother
  s$formula <- x$formula
  s[["profile.counts"]] <- x[["profile.counts", exact = TRUE]]
  s$total.time <- x$total.time
  if (!is.null(x$search)) {
    s$pmethod <- bwmToPrint("cv.ls")
    s$fval <- x$search$objective
    s$num.feval <- sum(x$search$evaluations, x$search$polish$evaluations)
  }
  if (s$type != "fixed")
    s$nobs <- x$nobs - 1L  # NN counts are assessed in each deleted sample.
  if (detail) {
    # Older saved bandwidth objects predate the retained unit conversion.
    physical <- s$bandwidth$x
    display <- numeric(length(physical))
    if (s$type == "fixed") {
      if (isTRUE(s$scaling)) {
        display[s$icon] <- s$bw[s$icon]
      } else {
        scale <- x$bandwidth.scale[s$icon]
        if (is.null(scale))
          scale <- .npregbw_nomad_bw_setup(x$training$z, s)$cont_scale
        display[s$icon] <- ifelse(scale > 0, physical[s$icon] / scale, NA_real_)
      }
    }
    for (i in which(s$iuno))
      display[i] <- uMaxL(s$xdati$all.nlev[[i]], s$ukertype)
    for (i in which(s$iord))
      display[i] <- oMaxL(s$xdati$all.nlev[[i]], s$okertype)
    s$sumNum$x <- display
  }
  s
}

print.plbandwidth <- function(x, digits = NULL, ...) {
  .np_plbandwidth_header(x)
  joint <- inherits(x, "pljointbandwidth")
  if (joint) {
    info <- .np_pljoint_bw_report(x)
    print(matrix(info$bw, nrow = 1L,
                 dimnames = list(paste0(info$pscaling, ":"), x$znames)), digits = digits)
    children <- list("Joint smoother" = info)
  } else {
    info <- x
    children <- setNames(x$bw, c(x$ynames, x$xnames))
    bwmat <- do.call(rbind, lapply(children, function(bw) bw$bw))
    for (rows in list(1L, seq_along(children)[-1L])) {
      headers <- c(if (rows[1L] == 1L) "y(z)" else "x(z)", rep("", x$zndim - 1L))
      mat <- bwmat[rows, , drop = FALSE]
      dimnames(mat) <- list(c(paste0(x$pscaling, ":"), rep("", length(rows) - 1L)), headers)
      print(mat, digits = digits)
      cat("\n")
    }
  }
  degrees <- vapply(children, function(bw)
    .np_plbandwidth_format_degree(.np_plbandwidth_child_degree(bw)), character(1L))
  print(matrix(degrees, ncol = 1L, dimnames = list(names(children), "Degree")))
  cat(genBwSelStr(info, nn.reference = if (joint) "n-2 (deleted sample)" else "n-1"))
  cat(genBwKerStrs(info))
  cat("\n\n")
  if (!missing(...))
    print(..., digits = digits)
  invisible(x)
}

predict.plbandwidth <- function(object, ...) { npplreg(bws = object, ...) }

summary.plbandwidth <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.plbandwidth")
  .np_plbandwidth_header(object)
  joint <- inherits(object, "pljointbandwidth")
  if (joint) {
    info <- .np_pljoint_bw_report(object, detail = TRUE)
    children <- list("Joint smoother" = info)
    omitted <- if (length(object$omit)) as.integer(object$omit) else which(!object$training$keep)
    if (length(omitted))
      cat(genOmitStr(list(rows.omit = omitted, nobs.omit = length(omitted), nobs = object$nobs)))
  } else {
    info <- object
    children <- setNames(object$bw, paste(c(object$ynames, object$xnames), "on z"))
    cat(genOmitStr(object))
  }
  cat(genBwSelStr(info, nn.reference = if (joint) "n-2 (deleted sample)" else "n-1"))
  for (i in seq_along(children)) {
    bw <- children[[i]]
    cat("\n\n", names(children)[i], ":", .np_plbandwidth_child_degree_block(bw),
        genBwScaleStrs(bw), sep = "")
  }
  cat(genBwKerStrs(info))
  cat(genTimingStr(info))
  cat("\n\n")
  if (joint)
    invisible(list(bandwidth = setNames(object$smoother$bw, object$znames),
                   degree = object$smoother$degree, search = object$search))
}

# Retain distinct fitting/prediction classes and use the same reporting methods.
print.pljointbandwidth <- print.plbandwidth
summary.pljointbandwidth <- summary.plbandwidth
