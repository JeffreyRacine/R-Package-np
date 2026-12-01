# Structural confidence variables are population component values and nuisance
# coefficients. They are free real numbers, independently of fitted weights.
.np_shape_component_design <- function(s, z, X, gradient.index = NULL) {
  nodes <- s$nodes
  nodes <- nodes[is.finite(nodes$lower) | is.finite(nodes$upper), , drop = FALSE]
  slopes <- length(s$constraint) && length(s$derivatives[["1"]])
  d1 <- if (slopes) s$derivatives[["1"]]
  grid <- sort(unique(c(z, nodes$x, d1$x)))
  m <- length(grid)
  nz <- match(z, grid)
  p <- ncol(X)
  pl <- identical(s$family, "npplreg")
  k <- if (pl) m + p else m * (p + 1L)
  if (slopes) k <- k + m
  rows <- length(z)
  bytes <- 8 * as.double(k) * (4 * rows + 4 * m * (3 + length(s$constraint)))
  if (bytes > .np_shape_byte_limit()) stop("component confidence geometry exceeds np.shape.max.bytes", call. = FALSE)
  select <- if (pl) seq_len(m) else m * (s$index - 1L) + seq_len(m)
  H <- matrix(0, rows, k)
  if (pl) {
    H[cbind(seq_len(rows), nz)] <- 1
    H[, m + seq_len(p)] <- X
  } else if (!is.null(gradient.index)) {
    H[cbind(seq_len(rows), gradient.index * m + nz)] <- 1
  } else {
    H[cbind(seq_len(rows), nz)] <- 1
    for (j in seq_len(p)) H[cbind(seq_len(rows), j * m + nz)] <- X[, j]
  }
  component <- matrix(0, m, k)
  component[cbind(seq_len(m), select)] <- 1
  A <- matrix(0, 0L, k)
  n <- match(nodes$x, grid)
  lower <- which(is.finite(nodes$lower))
  upper <- which(is.finite(nodes$upper))
  A <- rbind(A, component[n[lower], , drop = FALSE], -component[n[upper], , drop = FALSE])
  rhs <- c(nodes$lower[lower], -nodes$upper[upper])
  if (slopes) {
    D <- matrix(0, m, k)
    D[cbind(seq_len(m), k - m + seq_len(m))] <- 1
    support <- .np_shape_support_rows(grid, component, D, d1, s$constraint)
    return(list(H = H, A = rbind(A, support$A), rhs = c(rhs, support$rhs), nodes = grid, selected = select))
  }
  for (shape in s$constraint) {
    curvature <- shape %in% c("concave", "convex")
    if (m < 2L + as.integer(curvature)) next
    difference <- diff(component)
    if (curvature) difference <- diff(difference / diff(grid))
    if (shape %in% c("concave", "nonincreasing")) difference <- -difference
    A <- rbind(A, difference)
  }
  list(H = H, A = A, rhs = c(rhs, numeric(nrow(A) - length(rhs))), nodes = grid, selected = select)
}

# Cache the basis across objectives. The dual and primal must reproduce each
# endpoint before it can be published. A positive phase-I optimum supplies a
# separating certificate for an empty confidence set.
.np_shape_component_extrema <- function(A, rhs, H) {
  if (!requireNamespace("lpSolveAPI", quietly = TRUE)) {
    stop("install lpSolveAPI for joint component and nuisance confidence limits", call. = FALSE)
  }
  n <- ncol(H)
  if (!nrow(A)) {
    return(list(lower = rep(-Inf, nrow(H)), upper = rep(Inf, nrow(H)), status = "available"))
  }
  scale <- pmax(apply(abs(A), 1L, max), abs(rhs), .Machine$double.xmin)
  A <- A / scale
  rhs <- rhs / scale
  lp <- lpSolveAPI::make.lp(nrow(A), n + 1L, verbose = "neutral")
  # The full grid can contain nearly parallel constraints. Solve more
  # accurately than the independent primal/dual certification threshold.
  invisible(lpSolveAPI::lp.control(lp,
    epsb = 1e-11, epsd = 1e-11, epsel = 1e-12,
    improve = c("solution", "dualfeas", "thetagap")
  ))
  # make.lp registers its external-pointer finalizer.
  for (j in seq_len(n)) lpSolveAPI::set.column(lp, j, A[, j])
  lpSolveAPI::set.column(lp, n + 1L, rep(1, nrow(A)))
  lpSolveAPI::set.rhs(lp, rhs)
  lpSolveAPI::set.constr.type(lp, rep(">=", nrow(A)))
  lpSolveAPI::set.bounds(lp, lower = rep(-Inf, n), columns = seq_len(n))
  lpSolveAPI::set.objfn(lp, 1, indices = n + 1L)
  if (solve(lp) != 0L) stop("component confidence feasibility solve failed", call. = FALSE)
  slack <- lpSolveAPI::get.objective(lp)
  tolerance <- 1e-8
  if (slack > tolerance) {
    dual <- lpSolveAPI::get.dual.solution(lp)[1L + seq_len(nrow(A))]
    if (min(dual) < -tolerance || max(abs(crossprod(A, dual))) > tolerance ||
      sum(dual * rhs) <= tolerance) {
      stop("could not certify an empty component confidence region", call. = FALSE)
    }
    return(list(status = "empty"))
  }
  # The dual support problem has one equality per coefficient. Its size
  # depends on the model dimension even for a dense surface grid. Changing
  # the objective coordinate changes only the right-hand side.
  dual.lp <- lpSolveAPI::make.lp(n, nrow(A), verbose = "neutral")
  invisible(lpSolveAPI::lp.control(dual.lp, scaling = "none", epsb = 1e-11, epsd = 1e-11))
  for (j in seq_len(nrow(A))) {
    entries <- which(A[j, ] != 0)
    if (length(entries)) lpSolveAPI::set.column(dual.lp, j, A[j, entries], entries)
  }
  lpSolveAPI::set.constr.type(dual.lp, rep("=", n))
  lpSolveAPI::set.objfn(dual.lp, -rhs)
  extreme <- function(objective) {
    if (!any(objective != 0)) {
      return(0)
    }
    lpSolveAPI::set.rhs(dual.lp, objective)
    if (solve(dual.lp) != 0L) stop("could not certify an extremum of the component confidence region", call. = FALSE)
    theta <- -lpSolveAPI::get.dual.solution(dual.lp)[1L + seq_len(n)]
    dual <- lpSolveAPI::get.variables(dual.lp)
    primal <- sum(objective * theta)
    bound <- sum(rhs * dual)
    tol <- tolerance * max(1, abs(primal), abs(bound))
    if (any(!is.finite(c(theta, dual))) || min(A %*% theta - rhs) < -tol || min(dual) < -tol ||
      max(abs(crossprod(A, dual) - objective)) > tolerance * max(1, abs(objective)) ||
      abs(primal - bound) > tol) {
      stop("component confidence extremum failed primal-dual certification", call. = FALSE)
    }
    bound - 32 * .Machine$double.eps * max(1, abs(primal), abs(bound))
  }
  low <- high <- numeric(nrow(H))
  progress <- .np_plot_bootstrap_progress_begin(total = nrow(H), label = "Computing component confidence extrema")
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  for (i in seq_len(nrow(H))) {
    low[i] <- extreme(H[i, ])
    high[i] <- -extreme(-H[i, ])
    progress <- .np_plot_progress_tick(progress, i)
  }
  list(status = "available", lower = low, upper = high)
}

.np_shape_component_limits <- function(tab, z, X, s, gradient.index) {
  scope <- unique(tab$band)
  # For an identified coefficient panel use its own scalar coordinate directly.
  if (!is.null(gradient.index)) {
    if (s$index != gradient.index + 1L) {
      return(tab)
    }
    return(.np_shape_band_limits(tab, z, list(nodes = s$nodes, shapes = s$constraint, cross = .np_shape_cross_request(s, FALSE))))
  }
  finite <- is.finite(tab$lower) & is.finite(tab$upper) & tab$status == "available"
  if (scope == "simultaneous" && !all(finite)) {
    tab$status[] <- "unavailable"
    tab$lower[] <- tab$upper[] <- NA_real_
    return(tab)
  }
  if (!any(finite)) {
    return(tab)
  }
  g <- .np_shape_component_design(s, z, X)
  H <- g$H[tab$row_id[finite], , drop = FALSE]
  if (scope == "pointwise") {
    # Any free nuisance with nonzero loading can translate a single target
    # arbitrarily. Only the selected component alone can bound that target.
    nuisance <- setdiff(seq_len(ncol(H)), g$selected)
    free <- if (length(nuisance)) rowSums(abs(H[, nuisance, drop = FALSE])) > 0 else rep(FALSE, nrow(H))
    if (all(free)) {
      return(tab)
    }
    i <- which(finite)[!free]
    mapped <- tab[i, , drop = FALSE]
    mapped <- .np_shape_band_limits(mapped, z, list(nodes = s$nodes, shapes = s$constraint, cross = .np_shape_cross_request(s, FALSE)))
    tab[i, ] <- mapped
    return(tab)
  }
  rx <- .np_shape_component_extrema(
    rbind(g$A, H, -H),
    c(g$rhs, tab$lower[finite], -tab$upper[finite]), H
  )
  if (rx$status == "empty") {
    tab$status[finite] <- "empty"
    tab$lower[finite] <- tab$upper[finite] <- NA_real_
  } else {
    tab$lower[finite] <- pmax(tab$lower[finite], rx$lower)
    tab$upper[finite] <- pmin(tab$upper[finite], rx$upper)
    if (any(tab$lower[finite] > tab$upper[finite])) {
      stop("component confidence limits cross after certification", call. = FALSE)
    }
  }
  tab
}

.np_shape_semiparametric_band <- function(value, object, s, wild, blocklen = NULL) {
  n <- length(s$y)
  nr <- vapply(value$panels, function(p) nrow(p$grid), integer(1))
  if (8 * (12 * as.double(n)^2 + 14 * as.double(n) * (max(nr) + nrow(s$nodes)) +
    6 * n * sum(lengths(s$comparison.grids))) > .np_shape_byte_limit()) {
    stop("corrected component projection exceeds np.shape.max.bytes", call. = FALSE)
  }
  pl <- identical(s$family, "npplreg")
  full <- function(x, z) {
    args <- list(bws = object$bws, txdat = s$x, exdat = x, output = "matrix")
    if (!is.null(s$z)) {
      args$tzdat <- s$z
      args$ezdat <- z
    }
    if (pl) {
      do.call(npplreghat, args)
    } else {
      args$iterate <- FALSE
      do.call(npscoefhat, args)
    }
  }
  is.wild <- identical(value$request$bootstrap, "wild")
  S <- if (is.wild) full(s$x, s$z)
  component <- .np_shape_matrix(object, s, s$nodes$x)
  gradient.index <- if (isTRUE(value$request$gradients)) {
    if (is.null(value$request$coef_index)) 1L else as.integer(value$request$coef_index)
  }
  evidence <- list()
  value <- .np_with_seed(value$request$random_seed, {
    for (i in seq_along(value$panels)) {
      panel <- value$panels[[i]]
      at <- panel$grid
      x <- at[panel$variables$role == "X"]
      names(x) <- names(s$x)
      z <- if (is.null(s$z)) {
        x
      } else {
        frame <- at[panel$variables$role == "Z"]
        names(frame) <- names(s$z)
        frame
      }
      H <- if (is.null(gradient.index)) {
        full(x, z)
      } else {
        state <- s
        state$index <- gradient.index + 1L
        .np_shape_matrix(object, state, z[[1L]])
      }
      derivatives <- list()
      if (is.wild) {
        v <- .np_shape_wild_average(n, value$request$B, wild)
        derivatives <- .np_shape_corrected_derivatives(object, s, S, v)
        node.rows <- .np_shape_wild_rows(component, S, v)
        F <- .np_shape_wild_rows(H, S, v)
      } else {
        pilot <- .np_shape_component_pilot_rows(object, s, x, z, gradient.index, value$request, blocklen)
        derivatives <- pilot$derivatives
        node.rows <- 2 * component - pilot$nodes
        F <- 2 * H - pilot$evaluation
      }
      projection <- .np_shape_response_projection(node.rows, s, derivatives)
      index <- panel$values$row_id
      corrected <- drop(F %*% s$y)[index]
      if (!isTRUE(all.equal(corrected, panel$values$bias_corrected, tolerance = 1e-8, check.attributes = FALSE))) {
        stop("component correction rows disagree with the public bias-corrected plot", call. = FALSE)
      }
      panel$display$shape$corrected <- drop(F %*% (s$y * projection$weights))[index]
      X <- if (pl) .np_plreg_numeric_x_matrix(s$x, x, object$bws)$eval else toMatrix(x)
      original <- panel$intervals
      scopes <- unique(original$band)
      id <- unique(panel$values$target_id)
      if (length(id) != 1L) stop("component confidence panel requires one identified target", call. = FALSE)
      owner <- value$targets$inference_id[match(id, value$targets$target_id)]
      for (scope in scopes) {
        j <- which(original$band == scope)
        tab <- .np_shape_component_limits(original[j, , drop = FALSE], z[[1L]], X, s, gradient.index)
        panel$intervals[j, ] <- tab
        value$inference[[owner]]$components[[scope]]$status <- if (length(unique(tab$status)) == 1L) tab$status[1L] else "partial"
      }
      label <- if (is.null(gradient.index)) "mean under the component restriction" else "slope coefficient under the component restriction"
      alpha <- 100 * (1 - value$request$alpha)
      panel$display$shape$interval_owner <- "constrained"
      panel$display$shape$band_labels <- stats::setNames(sprintf("%s%% %s band for the %s", alpha, scopes, label), scopes)
      panel$display$shape$band_label <- if (length(scopes) == 1L) unname(panel$display$shape$band_labels) else sprintf("%s%% bands for the %s", alpha, label)
      panel$display$shape$corrected_label <- "Bias-corrected constrained fit"
      if (any(panel$intervals$status == "empty")) warning("The shape-constrained component confidence set is empty at the affected coordinates.", call. = FALSE)
      value$inference[[owner]]$projection <- list(
        method = "grid-band intersection with component and nuisance coordinates",
        requested = s$constraint, component = s$coefficient, target = id
      )
      value$inference[[owner]]$target <- label
      value$panels[[i]] <- panel
      evidence[[names(value$panels)[i]]] <- list(
        unrestricted_intervals = original,
        corrected_weights = projection$weights, corrected_restrictions = projection$restrictions
      )
    }
    value
  })
  value$request$band.target <- "constrained"
  value$diagnostics$shape$band <- list(panels = evidence)
  value
}
