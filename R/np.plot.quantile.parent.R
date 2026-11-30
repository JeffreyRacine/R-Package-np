# Generalized inversion uses a simultaneous CDF event at all response ordinates
# involved in the search. A missing crossing gives the known support endpoint.
.np_plot_quantile_parent_rows <- function(ordinates, center, lower, upper, tau, support) {
  vapply(seq_len(ncol(center)), function(i) {
    mu <- center[, i]
    if (any(!is.finite(c(mu, lower[,i], upper[,i]))) || any(lower[, i] > upper[, i]))
      stop("the parent CDF band has invalid coordinates", call. = FALSE)
    hit <- mu >= tau
    rise <- which(diff(as.integer(hit)) == 1L)
    if (length(rise) != 1L || hit[1L] || !hit[length(hit)] ||
        any(diff(as.integer(hit)) < 0L) || any(mu[-1L] == tau & mu[-length(mu)] == tau))
      stop("the corrected CDF center lacks a unique interior quantile crossing", call. = FALSE)
    j <- rise[[1L]]
    estimate <- ordinates[j] + diff(ordinates[j + 0:1]) * (tau-mu[j])/(mu[j+1L]-mu[j])
    L <- max(c(support[1L], ordinates[upper[, i] < tau]))
    U <- min(c(support[2L], ordinates[lower[, i] >= tau]))
    if (L > U) stop("the parent CDF band implies an empty quantile set", call. = FALSE)
    c(lower=estimate-L, upper=U-estimate, center=estimate)
  }, numeric(3L))
}

.np_plot_quantile_parent <- function(bws, x, y, grid, tau, method, B, alpha, band, control, law, blocklen, block.automatic) {
  choice <- control[["construction", exact=TRUE]]
  if (!identical(control, np_conditional_bias_control(choice)))
    stop("CDF inversion requires the standard controls for the explicitly selected parent", call. = FALSE)
  calibration <- if (choice == "nearest-pairs") "symmetric-sd" else "default"
  if (!.np_conditional_control(control, bws, TRUE, method, "bias-corrected", calibration,
        law, FALSE, FALSE, FALSE, band="simultaneous"))
    stop("the requested parent does not supply a corrected simultaneous CDF band", call. = FALSE)
  bound <- c(bws$cykerlb, bws$cykerub)
  support <- if (bws$cykerbound == "fixed") bound else c(-Inf, Inf)
  ry <- range(y[[1L]])
  limits <- c(max(bound[1L], ry[1L] - .2*diff(ry)), min(bound[2L], ry[2L] + .2*diff(ry)))
  if (bws$cykerbound == "fixed") limits[is.finite(bound)] <- bound[is.finite(bound)]
  ordinates <- seq(limits[1L], limits[2L], length.out=25L)
  m <- nrow(grid)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  one <- function(g, level) {
    ex <- g[rep(seq_len(nrow(g)), each=length(ordinates)), , drop=FALSE]
    ey <- y[rep(1L, nrow(ex)), , drop=FALSE]
    ey[[1L]] <- rep(ordinates, nrow(g))
    p <- .np_conditional_plot_interval(bws, x, y, ex, ey, TRUE, method, calibration, B,
       level, "simultaneous", construction=choice, law=law, blocklen=blocklen,
       block.automatic=block.automatic)
    if (is.null(p$err) || !identical(nrow(p$err), nrow(ex)))
      stop("the selected conditional CDF parent did not return its simultaneous band", call. = FALSE)
    tab <- function(v) matrix(v, length(ordinates), nrow(g))
    mu <- tab(p$inference$center)
    lo <- mu - tab(p$err[,1L])
    hi <- mu + tab(p$err[,2L])
    lapply(tau, function(t) t(.np_plot_quantile_parent_rows(ordinates, mu, lo, hi, t, support)))
  }
  # Match a stand-alone scope and the corresponding component of band="all".
  # Each marginal family sees the same draws at every predictor coordinate.
  saved <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(saved), add=TRUE)
  one.replay <- function(g, level) {
    .np_rng_scope_restore(saved)
    one(g, level)
  }
  by.scope <- lapply(setNames(scopes, scopes), function(scope) {
    if (scope == "simultaneous") return(one.replay(grid, alpha))
    level <- if (scope == "bonferroni") alpha/m else alpha
    by.site <- lapply(seq_len(m), function(i) one.replay(grid[i,,drop=FALSE], level))
    lapply(seq_along(tau), function(j) do.call(rbind, lapply(by.site, "[[", j)))
  })
  inf <- list(construction="conditional-CDF-band-inversion", calibration.method="cdf-inversion",
         law=law, draws=B, scope="displayed predictors and response grid within each quantile panel",
         endpoint.construction="outer response-grid brackets from a simultaneous CDF band",
         target="conditional quantile", conditioning="selected tuning parameters",
         settings=list(critical.components=list(parent=choice, ordinates=ordinates,
           support=support, parent.calibration=calibration,
           block.length=if (choice == "block-reference") blocklen)), coverage.status="experimental")
  .np_plot_quantile_parent_pack(by.scope,band,tau,m,inf)
}

.np_plot_quantile_parent_pack <- function(by.scope, band, tau, m, inf) {
  labels <- .npqreg_tau_labels(tau)
  primary <- if (band == "all") "simultaneous" else band
  err <- by.scope[[primary]][[1L]]
  all.err <- lapply(by.scope, function(v) v[[1L]][,1:2,drop=FALSE])
  if (length(tau) > 1L) {
    err <- array(unlist(by.scope[[primary]], use.names=FALSE), c(m,3L,length(tau)),
                 list(NULL,colnames(err),labels))
    all.err <- lapply(setNames(seq_along(tau),labels), function(j)
      lapply(by.scope, function(v) v[[j]][,1:2,drop=FALSE]))
  }
  list(err=err, all.err=all.err, se=NULL, inference=inf)
}
