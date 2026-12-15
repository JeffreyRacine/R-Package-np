.np_iv_predictor_frame <- function(data,key) {
  if (is.null(data)) return(NULL)
  ans <- as.data.frame(data)
  if (is.null(dim(data))) names(ans) <- key
  ans
}

# A scalar retains the original IV interpretation. A vector is keyed
# by the continuous coordinates, with X shared by both stages.
.np_iv_degree_map <- function(degree, z, w, x, basis=NULL) {
  if (length(degree)<=1L) return(NULL)
  if (!is.numeric(degree) || !is.null(dim(degree)) || is.null(names(degree)) ||
      anyNA(names(degree)) || any(!nzchar(names(degree))) || anyDuplicated(names(degree)))
    stop("Supply one scalar degree or name each continuous IV predictor exactly once",call.=FALSE)
  coords <- function(data,key) {
    if (is.null(data)) return(character())
    d <- .np_iv_predictor_frame(data,key)
    names(d)[vapply(d,is.numeric,logical(1L))]
  }
  other <- coords(x,"x")
  structural <- c(coords(z,"z"),other)
  instrument <- c(coords(w,"w"),other)
  keys <- union(structural,instrument)
  if (anyDuplicated(structural) || anyDuplicated(instrument) ||
      length(keys)!=length(degree) || !setequal(names(degree),keys))
    stop("degree must name exactly the continuous IV coordinates in z, w and x. Expected ",
         paste(keys,collapse=", "),call.=FALSE)
  d <- vapply(degree[keys],.np_iv_validate_scalar_degree,integer(1L))
  for (axes in list(structural,instrument))
    .np_iv_check_terms(d[axes],basis,NROW(z))
  list(input=d,z=unname(d[structural]),w=unname(d[instrument]))
}

.np_iv_check_terms <- function(degree,basis,n) {
  if (!length(degree)) return(invisible(NULL))
  k <- as.double(npLpBasisNcol(npValidateLpBasis("lp",basis),unname(degree)))
  if (k>n || k*(k+1)*n>.Machine$integer.max)
    stop("The requested IV basis exceeds the sample rank or representable local moment size",call.=FALSE)
  invisible(k)
}

.np_iv_degree_spec <- function(spec, map, controls=list()) {
  if (length(controls)) spec$polynomial <- controls
  if (is.null(map)) return(spec)
  spec$requested$degree <- map$input
  spec$effective <- list(regtype="lp",degree=map$input)
  spec$degrees <- map[c("z","w")]
  spec
}

# The historical fixed level owner uses W.lp's Bernstein GLP default.
# Pass explicit choices to that same design, never to a kernel constructor.
.np_iv_level_basis <- function(dots) {
  bern <- dots[["bernstein.basis"]]
  list(basis=npValidateLpBasis("lp",dots[["basis"]]),
       bernstein.basis=if (is.null(bern)) TRUE else
         npValidateScalarLogical(bern,"bernstein.basis"))
}

.np_iv_level_design <- function(dots,...) {
  opt <- .np_iv_level_basis(dots)
  W.lp(...,basis=opt$basis,bernstein.basis=opt$bernstein.basis)
}

.np_iv_kernel_dots <- function(dots)
  dots[setdiff(names(dots),c("bwmethod","debug","bw.init","basis","bernstein.basis"))]

.np_iv_stage_degree <- function(spec, role, ncon) {
  if (is.null(spec[["degrees"]])) return(rep.int(spec$effective$degree,ncon))
  d <- spec$degrees[[role]]
  if (length(d)!=ncon) stop("Inconsistent IV stage coordinate count",call.=FALSE)
  d
}

.np_iv_axis_orders <- function(s) {
  d <- s$smoothing.spec[["degrees"]][["z"]]
  if (length(d) && any(d>0L)) d
}

.np_iv_degree_check <- function(s, order, variable) {
  if (order) {
    d <- .np_iv_axis_orders(s)
    if (!is.null(d) && (variable>length(d) || d[variable]<order))
      stop("The requested derivative order exceeds the local polynomial degree for this IV coordinate",call.=FALSE)
  }
  invisible(NULL)
}

# Called only if every original multistart returned the invalid penalty.
# Hold categorical smoothing and the objective fixed. No new random starts.
.np_iv_recover_bw <- function(start,continuous,explicit,evaluate,attempts,
                              penalty,method,control,stage) {
  fail <- function(why)
    stop("No feasible IV bandwidth for ",stage,". ",why,
         " Check the local support or use a feasible bandwidth start.",call.=FALSE)
  if (explicit) fail("The supplied start was left unchanged.")
  if (!any(continuous) || !attempts) fail("No wider automatic search is available.")
  trial <- start
  for (j in seq_len(min(8L,attempts))) {
    trial[continuous] <- 2*trial[continuous]
    if (any(!is.finite(trial)) || any(trial[continuous]<=0)) break
    score <- evaluate(trial)
    if (!is.finite(score) || score>=penalty) next
    # Keep the first valid point if refinement cannot improve it.
    fit <- suppressWarnings(optim(trial,evaluate,method=method,control=control))
    if (fit$convergence!=0L) .np_warning(" optim failed to converge")
    improved <- is.finite(fit$value) && fit$value<score
    return(list(stage=stage,doublings=j,initial=start,feasible=trial,
                search.status=fit$convergence,criterion=if(improved)fit$value else score,
                bw=if(improved)fit$par else trial))
  }
  fail("The bounded automatic search found no valid objective.")
}

# A single vector may describe both regressions when the variables on
# the two sides have different supports. Keep the ordinary positional
# rules for any vector that already has a valid length in both stages.
.np_iv_bound_map <- function(dots,z,w) {
  if (!identical(dots[["ckerbound"]],"fixed")) return(NULL)
  keys <- c("ckerlb","ckerub")
  candidates <- keys[vapply(keys,function(k) {
    value <- dots[[k]]
    length(value)>1L && !is.null(names(value))
  },logical(1L))]
  if (!length(candidates)) return(NULL)
  axes <- lapply(list(z=z,w=w),function(d) names(d)[vapply(d,is.numeric,logical(1L))])
  names.all <- union(axes$z,axes$w)
  valid <- function(n,cols,d) !length(cols) || n %in% c(length(cols),ncol(d))
  map <- NULL
  for (key in candidates) {
    a <- dots[[key]]
    if (valid(length(a),axes$z,z) && valid(length(a),axes$w,w)) next
    if (!is.numeric(a) || !is.null(dim(a)) || anyNA(names(a)) ||
        anyDuplicated(names(a)) || any(!nzchar(names(a))) ||
        !setequal(names(a),names.all))
      stop("Name each continuous IV coordinate once in ",key,". Expected ",
           paste(names.all,collapse=", "),call.=FALSE)
    if (is.null(map)) map <- list(z=list(),w=list())
    for (role in names(axes)) map[[role]][[key]] <- unname(a[axes[[role]]])
  }
  map
}

.np_iv_bound_args <- function(args,bounds) {
  for (key in names(bounds)) args[[key]] <- bounds[[key]]
  args
}

.np_iv_bound_calibration <- function(fun,predictors,map,structural,instruments) {
  force(fun)
  force(predictors)
  force(map)
  force(structural)
  force(instruments)
  function(...) {
    a <- list(...)
    cols <- names(a[[predictors]])
    bounds <- if (identical(cols,structural)) map$z else
      if (identical(cols,instruments)) map$w else
        stop("Unrecognized IV regression coordinates for fixed bounds",call.=FALSE)
    do.call(fun,.np_iv_bound_args(a,bounds))
  }
}
