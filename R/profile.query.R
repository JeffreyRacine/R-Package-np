# Keys are compared within one validated evaluation frame. Never change
# the training observations, deletion identities or their multiplicities.
.np_profile_query <- function(n, continuous, ..., eligible) {
  if (!eligible || continuous < 1L || n < 4L ||
      !.np_profile_enabled()) return(NULL)
  columns <- do.call(c, lapply(list(...), unclass))
  if (!length(columns) || as.double(n)*length(columns)>1048576 ||
      (continuous < length(columns) &&
       !npStrictLogicalOption("np.categorical.compress",TRUE))) return(NULL)
  part <- .np_exact_profiles(columns, n %/% 2L)
  if (is.list(part)) part
}

.np_profile_gather <- function(x, map) {
  if (is.null(x) || !length(x)) return(x)
  k <- map$id
  if (!is.null(dim(x))) {
    stopifnot(NROW(x)==map$G)
    if (length(dim(x)) == 3L) return(x[k,,,drop=FALSE])
    stopifnot(length(dim(x)) == 2L)
    return(x[k,,drop=FALSE])
  }
  stopifnot(length(x)%%map$G == 0L)
  if (length(x)==map$G) x[k] else
    as.vector(matrix(x,map$G)[k,,drop=FALSE])
}

.np_profile_hat <- function(H, map) {
  stopifnot(is.matrix(H),nrow(H)==map$G)
  value <- H[map$id,,drop=FALSE]
  for (name in c("ridge.used",".np.empty.rows",".np.empty.base.rows")) {
    v <- attr(H,name,exact=TRUE)
    if (!is.null(v)) attr(value,name) <- .np_profile_gather(v,map)
  }
  value
}

.np_profile_report <- function(x, map, n, role = "Evaluation") {
  if (is.null(map)) return(x)
  .np_profile_store(x, .np_profile_stat(role, n, map$G, TRUE))
}

# Keep every donor and its original index. Only external repeated targets
# are exchangeable for NN radii. A conditional key includes the response.
.np_profile_density_sites <- function(type, training) {
  identical(type, "fixed") ||
    (!training && type %in% c("generalized_nn", "adaptive_nn"))
}

.np_profile_density <- function(result, map, conditional, density) {
  if (is.null(map)) return(result)
  fields <- if (conditional) c("condens","conderr","congrad","congerr") else c("dens","derr")
  for (name in fields) {
    x <- result[[name]]
    if (length(x)) result[[name]] <- .np_profile_gather(x,map)
  }
  for (name in c(".np.empty.rows",".np.empty.base.rows")) {
    x <- attr(result,name,exact=TRUE)
    if (length(x)) attr(result,name) <- .np_profile_gather(x,map)
  }
  # The raw likelihood includes every evaluation row, even duplicates.
  if (density && !is.na(result[["log_likelihood"]]))
    result[["log_likelihood"]] <- .Call("C_np_profile_likelihood",result[[if (conditional) "condens" else "dens", exact = TRUE]],PACKAGE="npRmpi")
  result
}

.np_profile_sums <- function(out, map, ntrain, block.size, operators) {
  restore <- function(value, width, blocks) {
    stopifnot(width > 0L, blocks > 0L, length(value) == width*map$G*blocks)
    dim(value) <- c(width,map$G,blocks)
    as.vector(value[,map$id,,drop=FALSE])
  }
  # C_np_kernelsum and C_np_kernelsum_power12 have different carriers.
  for (field in c("ksum", "ksum.power2", "kernel.weights", "p.ksum", "p.kernel.weights")) {
    value <- out[[field, exact = TRUE]]
    if (!length(value)) next
    width <- if (field %in% c("kernel.weights", "p.kernel.weights")) ntrain else block.size
    blocks <- if (field %in% c("p.ksum", "p.kernel.weights")) operators else 1L
    out[[field]] <- restore(value, width, blocks)
  }
  out
}

.np_profile_quantiles <- function(values, map, gradients) {
  take <- function(x) {
    if (is.null(x)) return(NULL)
    out <- .np_profile_gather(x, map)
    for (key in c("npqreg.clamp",".np.empty.rows",".np.empty.base.rows")) {
      field <- attr(x,key,exact=TRUE)
      if (!is.null(field)) attr(out,key) <- .np_profile_gather(field, map)
    }
    out
  }
  for (name in c("yq","yqerr",if (gradients) c("yqgrad","yqgerr")))
    if (!is.null(values[[name]])) values[[name]] <- take(values[[name]])
  values
}
