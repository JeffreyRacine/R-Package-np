# These counts describe a design. The sample and the number of independent
# contributions are unchanged. Only a completed query map certifies execution.
.np_profile_stat <- function(role, n, g, used = FALSE) {
  if (!length(n) || n < 2L || g >= n || g < 1L) return(NULL)
  list(role = role, rows = as.integer(n), distinct = as.integer(g),
       used = if (used) TRUE else NA)
}

.np_profile_design <- function(role, ..., n) {
  if (!isTRUE(n >= 2L) || n > 1048576L) return(NULL)
  cols <- list()
  for (v in list(...)) {
    if (is.null(v)) next
    if (NROW(v) != n) return(NULL)
    if (is.data.frame(v)) {
      cols <- c(cols, unclass(v))
    } else if (is.matrix(v) && !is.object(v)) {
      if (ncol(v) > 256L || as.double(n)*ncol(v) > 1048576) return(NULL)
      for (j in seq_len(ncol(v))) cols[[length(cols)+1L]] <- v[, j]
    } else if (is.atomic(v) && is.null(dim(v))) {
      cols[[length(cols)+1L]] <- v
    } else return(NULL)
  }
  if (!length(cols) || length(cols) > 256L ||
      as.double(n)*length(cols) > 1048576 || any(lengths(cols) != n)) return(NULL)
  map <- .np_exact_profiles(cols, n-1L)
  if (is.list(map)) .np_profile_stat(role, n, map$G)
}

.np_profile_store <- function(x, ...) {
  items <- Filter(Negate(is.null), list(...))
  x[["profile.counts"]] <- if (length(items)) items
  x
}

.np_profile_lines <- function(x) {
  rec <- x[["profile.counts", exact = TRUE]]
  if (!is.list(rec) || !length(rec)) return(character())
  vapply(rec, function(a) {
    n <- a[["rows"]]
    g <- a[["distinct"]]
    paste0(a[["role"]], " profiles: ", g, " distinct among ", n, " rows (",
           sprintf("%.1f", 100 * (1 - g/n)), "% redundant rows)",
           if (!is.null(a[["evaluations"]]))
             paste0(" [", a[["evaluations"]], " grouped ", a[["loss"]], " evaluations]")
           else if (isTRUE(a[["used"]])) " [primary evaluation reused]"
           else " [design count only]")
  }, "", USE.NAMES = FALSE)
}

.np_profile_text <- function(x) {
  s <- .np_profile_lines(x)
  if (length(s)) paste0("\n", paste(s, collapse = "\n")) else ""
}

.np_profile_bw <- function(bws, x, usage = NULL) {
  if (!.np_profile_enabled()) return(bws)
  if (!is.null(usage)) {
    rec <- .np_profile_stat("Training", bws[["nobs"]], usage[1L], TRUE)
    rec[["evaluations"]] <- usage[2L]
    rec[["loss"]] <- c("CVLS", "MAE", "AICc")[usage[3L]]
    return(.np_profile_store(bws, rec))
  }
  if (!is.null(bws[["profile.counts", exact = TRUE]])) return(bws)
  .np_profile_store(bws, .np_profile_design("Training", x, n = bws[["nobs"]]))
}

.np_profile_describe <- function(x, role, dat, ...) {
  if (!.np_profile_enabled()) return(x)
  .np_profile_store(x, .np_profile_design(role, dat, ..., n = NROW(dat)))
}

.np_profile_print <- function(x) {
  lines <- .np_profile_lines(x)
  if (length(lines)) cat(lines, sep = "\n")
  invisible(NULL)
}

.np_profile_bw_inputs <- function(bws, role, x, y = NULL) {
  if (!.np_profile_enabled()) return(bws)
  n <- bws[["nobs", exact = TRUE]]
  if (!isTRUE(n >= 2L)) return(bws)
  if (NROW(x) != n) {
    omit <- bws[["rows.omit", exact = TRUE]]
    if (!is.numeric(omit) || anyNA(omit) || !length(omit) ||
        length(omit) != NROW(x)-n || any(omit<1 | omit>NROW(x)) ||
        anyDuplicated(omit) || (!is.null(y) && NROW(y) != NROW(x))) return(bws)
    keep <- seq_len(NROW(x))[-omit]
    x <- .np_data_rows(x, keep, frame = !is.null(dim(x)))
    if (!is.null(y)) y <- .np_data_rows(y, keep, frame = !is.null(dim(y)))
  }
  .np_profile_store(bws, .np_profile_design(role, x, y, n = n))
}

.np_profile_samples <- function(x, a, b) {
  if (!.np_profile_enabled()) return(x)
  .np_profile_store(x, .np_profile_design("Sample X", a, n = NROW(a)),
                    .np_profile_design("Sample Y", b, n = NROW(b)))
}

.np_profile_iv <- function(object, record) {
  if (!isTRUE(record[["profile.enabled", exact = TRUE]])) return(object)
  d <- record[["design"]]
  n <- NROW(record[["response"]])
  x <- d[["x"]]
  .np_profile_store(object,
    .np_profile_design(if (is.null(x)) "Z" else "(Z, X)", d[["z"]], x, n = n),
    .np_profile_design(if (is.null(x)) "W" else "(W, X)", d[["w"]], x, n = n))
}
