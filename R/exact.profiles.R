# Complete, exact within-frame partition or a scalar structural reason.
# A class that requires the original representation stays with its owner.
.np_exact_profiles <- function(cols, limit) {
  .Call("C_np_exact_profiles", cols, if (!is.null(limit)) as.integer(limit), PACKAGE = "npRmpi")
}

# The root's scalar travels with the existing command. A bad setting is
# diagnosed only on entering a participating operation, never at transport.
.np_profile_command <- new.env(parent = emptyenv())

.np_profile_message <- function() {
  value <- .np_profile_command$current
  if (!is.null(value)) return(value)
  value <- getOption("np.profile.compress", FALSE)
  if (typeof(value) != "logical" || length(value) != 1L) return(NA)
  .subset2(value, 1L)
}

.np_profile_enabled <- function() {
  value <- .np_profile_message()
  if (is.na(value))
    stop("option 'np.profile.compress' must be a single non-missing logical value",
         call. = FALSE)
  value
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
  part <- .Call("C_np_exact_profiles", cols, NULL, PACKAGE = "npRmpi")
  if (is.list(part) || identical(part, "limit")) return(part)
  stop(sprintf("npreg: np.profile.compress=TRUE cannot partition regression targets (%s). Check for finite numeric or factor columns. Set np.profile.compress=FALSE to request full evaluation.", part), call. = FALSE)
}
