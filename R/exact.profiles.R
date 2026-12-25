# Complete, exact within-frame partition or a scalar structural reason.
# A class that requires the original representation stays with its owner.
.np_exact_profiles <- function(cols, limit) {
  .Call("C_np_exact_profiles", cols, if (!is.null(limit)) as.integer(limit), PACKAGE = "np")
}

.np_profile_enabled <- function() {
  npStrictLogicalOption("np.profile.compress", FALSE)
}

.np_expand_profile_result <- function(result, part, width) {
  expand <- function(x) {
    stopifnot(length(x) == as.double(width)*part$G)
    as.vector(matrix(x,part$G,width)[part$id,,drop=FALSE])
  }
  for (field in c("mean","merr"))
    if (!is.null(result[[field]])) result[[field]] <- result[[field]][part$id]
  for (field in c("g","gerr"))
    if (!is.null(result[[field]])) result[[field]] <- expand(result[[field]])
  empty <- attr(result,".np.empty.rows",exact=TRUE)
  zero <- attr(result,".np.gradient.structural.zero",exact=TRUE)
  if (!is.null(empty)) attr(result,".np.empty.rows") <- empty[part$id]
  if (!is.null(zero)) attr(result,".np.gradient.structural.zero") <- expand(zero)
  result
}

# An unrestricted query asks for all repeated targets. Only a completed
# distinct scan can establish that there is no row to reuse.
.np_regression_profiles <- function(cols) {
  part <- .Call("C_np_exact_profiles", cols, NULL, PACKAGE = "np")
  if (is.list(part) || identical(part, "limit")) return(part)
  stop(sprintf("npreg: np.profile.compress=TRUE cannot partition regression targets (%s). Check for finite numeric or factor columns. Set np.profile.compress=FALSE to request full evaluation.", part), call. = FALSE)
}
