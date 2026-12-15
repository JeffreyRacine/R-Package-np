# A single scalar retains the original IV interpretation. A vector is
# keyed by the actual continuous coordinates, with X shared by both stages.
.np_iv_degree_map <- function(degree, z, w, x) {
  if (length(degree)<=1L) return(NULL)
  if (!is.numeric(degree) || !is.null(dim(degree)) || is.null(names(degree)) ||
      anyNA(names(degree)) || any(!nzchar(names(degree))) || anyDuplicated(names(degree)))
    stop("Supply one scalar degree or name each continuous IV predictor exactly once",call.=FALSE)
  coords <- function(data,key) {
    if (is.null(data)) return(character())
    d <- as.data.frame(data)
    if (is.null(dim(data))) names(d) <- key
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
  # Count GLP monomials before constructing any basis or Gram array.
  # The level owner needs an estimable basis and integer moment dimensions.
  for (axes in list(structural,instrument)) {
    q <- d[axes]
    counts <- c(1,numeric(max(0L,q)))
    for (p in q) {
      previous <- counts
      for (j in seq_len(p))
        counts[(j+1L):length(counts)] <- counts[(j+1L):length(counts)] +
          previous[seq_len(length(counts)-j)]
      if (sum(counts)>100000L)
        stop("LP basis dimension exceeds supported term capacity (100000)",call.=FALSE)
    }
    terms <- sum(counts)
    if (terms>NROW(z) || terms*(terms+1)*NROW(z)>.Machine$integer.max)
      stop("The requested IV basis exceeds the sample rank or representable local moment size",call.=FALSE)
  }
  list(input=d,z=unname(d[structural]),w=unname(d[instrument]))
}

.np_iv_degree_spec <- function(spec, map) {
  if (is.null(map)) return(spec)
  spec$requested$degree <- map$input
  spec$effective <- list(regtype="lp",degree=map$input)
  spec$degrees <- map[c("z","w")]
  spec
}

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
