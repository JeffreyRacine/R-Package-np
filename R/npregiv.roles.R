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
