# One pair of external requests defines a categorical effect. In particular
# both endpoints use the same interpolant for a supplied starting function.
.np_iv_effect_schema <- function(design) {
  role <- function(data, key) {
    if (is.null(data)) return(NULL)
    ans <- as.data.frame(data)
    if (is.null(dim(data))) names(ans) <- key
    ans
  }
  data <- c(as.list(role(design$z, "z")), as.list(role(design$x, "x")))
  factor <- vapply(data, is.factor, logical(1))
  if (!any(factor)) return(NULL)
  labels <- names(data)
  list(version=1L, labels=make.unique(labels), categorical=unname(which(factor)))
}

.np_iv_effect_stage <- function(upper, lower, same) {
  if (is.null(upper)) return(NULL)
  force(upper)
  force(lower)
  force(same)
  # Two separately compressed stages may round differently. The difference
  # of a frame with itself is the zero functional, including its case score.
  difference <- function(a, b, tied) {
    out <- a - b
    if (any(tied)) out[tied,] <- 0
    out
  }
  list(n=upper$n, m=upper$m,
       rows=function(i) difference(upper$rows(i), lower$rows(i), same[i]),
       panel=function(cases) {
         plus <- upper$panel(cases)
         minus <- lower$panel(cases)
         function(v) difference(plus(v), minus(v), same)
       })
}

.np_iv_effect_target <- function(o, at, j) {
  if (!is.factor(at[[j]]) || !identical(levels(at[[j]]), levels(o$z[[j]])))
    stop("IV effect evaluation must preserve the fitted factor levels and order",
         call.=FALSE)
  frames <- npCategoricalFirstDifferenceFrames(at, j, "IV categorical effect")
  upper <- .np_iv_ad_target(o, frames$upper, 0L, FALSE)
  lower <- .np_iv_ad_target(o, frames$lower, 0L, FALSE)
  same <- frames$upper[[j]] == frames$lower[[j]]
  stage <- function(name) .np_iv_effect_stage(upper[[name]], lower[[name]], same)
  b <- if (!is.null(upper$b)) {
    delta <- upper$b - lower$b
    delta[same] <- 0
    delta
  }
  list(integral=FALSE, training=FALSE,
       C=stage("C"), P=stage("P"), b=b, interpolant=stage("interpolant"))
}

.np_iv_effect_operator <- function(s, at, j) {
  o <- .np_iv_ad_build(s)
  target <- .np_iv_effect_target(o, at, j)
  .np_iv_ad_operator(s, o, target, nrow(at))
}

# Compute the additional columns on request only. Reuse the existing
# replay owner and its donor partition, diagnostics and MPI reduction.
.np_iv_effect_columns <- function(s, o, se, cases) {
  schema <- s[["effects"]]
  targets <- lapply(schema$categorical, function(j) .np_iv_effect_target(o, o$z, j))
  path <- .np_iv_ad_selected(s, o)
  combine <- function(cols) {
    x <- do.call(cbind, unname(cols))
    colnames(x) <- schema$labels[schema$categorical]
    x
  }
  if (se)
    return(list(contrast.se=sqrt(combine(.np_iv_ad_variance(o, path, targets, cases)))))
  list(contrast=combine(lapply(targets, function(e)
    drop(.np_iv_ad_evaluate(o, path$inputs, path$states[[1L]]$u, e)))))
}

.np_iv_effect_gradients <- function(x, se, gradient.order) {
  spec <- x[["iv.record"]]
  schema <- spec[["effects"]]
  if (!identical(schema[["version"]], 1L)) stop("Unknown IV effect schema")
  if (se && !isTRUE(x[["se"]]))
    stop("Standard errors for the reported IV effects are unavailable for this fit.", call.=FALSE)
  continuous <- setdiff(seq_along(schema$labels), schema$categorical)
  order <- npValidateGlpGradientOrder("lp", gradient.order, length(continuous))
  if (any(order > 2L)) stop("IV fits store at most second-order partials", call.=FALSE)
  value <- matrix(NA_real_, length(spec$response), length(schema$labels),
                  dimnames=list(NULL, schema$labels))
  for (j in seq_along(continuous)) {
    field <- paste0("phi.deriv.", order[j], if (se) ".se" else "")
    col <- x[[field]]
    if (is.null(col))
      stop("The requested IV partial derivative or its standard error is unavailable for column ",
           j, call.=FALSE)
    value[,continuous[j]] <- as.matrix(col)[,j]
  }
  more <- .np_iv_hat_run("IV categorical effects",
    .np_iv_ad_replay(spec, NULL, list(se=se, .effects=TRUE)))
  value[,schema$categorical] <- more[[if (se) "contrast.se" else "contrast"]]
  .np_iv_restore_omit(x, value)
}
