# Post-fit restrictions on a scalar target. Rows in the optimization problem
# address retained observations; rows in the certificate address distinct nodes.
npshape <- function(object, constraint = NULL, lower = NULL, upper = NULL,
                    at = c("sample+grid", "sample", "grid"), grid = NULL,
                    ngrid = NULL, target = NULL, ...,
                    distance = c("weights", "fits"), bounds = NULL, mode = NULL) UseMethod("npshape")

npshape.default <- function(object, ...)
  stop("npshape requires a supported fitted estimator", call. = FALSE)

.np_shape_names <- function(x) {
  aliases <- c(nondecreasing = "nondecreasing", isotonic = "nondecreasing",
    "monotonic increasing" = "nondecreasing", "mono.incr" = "nondecreasing",
    nonincreasing = "nonincreasing", antitonic = "nonincreasing",
    "monotonic decreasing" = "nonincreasing", "mono.decr" = "nonincreasing",
    convex = "convex", concave = "concave",
    "log-concave" = "log-concave", unimodal = "unimodal")
  if (is.null(x)) return(character())
  if (!is.character(x) || anyNA(match(x, names(aliases))))
    stop("unknown constraint; see ?npshape for the supported names", call. = FALSE)
  unique(unname(aliases[x]))
}

.np_shape_coordinates <- function(x) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)))
    stop("grid must be a nonempty vector of finite scalar coordinates", call. = FALSE)
  as.double(x)
}

.np_shape_bounds <- function(spec, parts, side) {
  by.part <- is.list(spec)
  if (by.part && (is.null(names(spec)) || anyDuplicated(names(spec)) ||
                  !all(names(spec) %in% names(parts))))
    stop("bound lists must name the applicable sample or grid", call. = FALSE)
  if (!by.part && length(parts) > 1L && is.numeric(spec) && length(spec) > 1L)
    stop("name sample and grid vector bounds separately", call. = FALSE)
  lapply(names(parts), function(part) {
    x <- parts[[part]]
    b <- if (by.part) spec[[part]] else spec
    kind <- if (is.null(b)) "absent" else if (is.function(b)) "function" else
      if (length(b) == 1L) "scalar" else "vector"
    value <- switch(kind, absent = if (side == "lower") -Inf else Inf,
                    "function" = b(x), b)
    if (!is.numeric(value) || !is.null(dim(value)) || !length(value) ||
        !(length(value) %in% c(1L, length(x))) || anyNA(value) ||
        any(value == if (side == "lower") Inf else -Inf))
      stop(sprintf("invalid %s bound on %s coordinates", side, part), call. = FALSE)
    list(part = part, kind = kind, x = x, value = rep_len(as.double(value), length(x)))
  })
}

.np_shape_envelope <- function(parts, records, order = 0L, ordinal = NULL) {
  x <- sort(unique(unlist(parts, use.names = FALSE)))
  aggregate.side <- function(group, lower) {
    vals <- rep(if (lower) -Inf else Inf, length(x))
    for (r in group) {
      idx <- match(r$x, x)
      if (anyDuplicated(idx)) {
        reduced <- tapply(r$value, idx, if (lower) max else min)
        idx <- as.integer(names(reduced))
        v <- as.double(reduced)
      } else v <- r$value
      vals[idx] <- if (lower) pmax(vals[idx], v) else pmin(vals[idx], v)
    }
    vals
  }
  lo <- aggregate.side(records$lower, TRUE)
  hi <- aggregate.side(records$upper, FALSE)
  if (!is.null(ordinal) && order > 0L) {
    lo[x <= order] <- -Inf
    hi[x <= order] <- Inf
  }
  bad <- which(lo > hi)
  if (length(bad)) stop(sprintf("incompatible lower and upper bounds at %.16g (s = %d)",
                                x[bad[1L]], order), call. = FALSE)
  data.frame(x = x, lower = lo, upper = hi)
}

# Keep diagnostics in the units of the requested levels or adjacent slopes.
.np_shape_slacks <- function(values, env, constraint, mode = NULL, scale, order = 0L) {
  out <- list()
  add <- function(type, gap, x, units, exact = FALSE, arithmetic = 0) {
    if (!length(gap)) return()
    units <- rep_len(units, length(gap))
    out[[type]] <<- data.frame(type = type, x = x, slack = gap,
      tolerance = .np_shape_allowance(scale, units, exact),
      roundoff = pmax(arithmetic, ifelse(exact,2048,128) * .Machine$double.eps * units))
  }
  for (side in c("lower", "upper")) {
    i <- which(is.finite(env[[side]]))
    gap <- values[i] - env[[side]][i]
    add(side, if (side == "lower") gap else -gap, env$x[i],
        .np_shape_units(scale, order, env[[side]][i]), env$lower[i] == env$upper[i])
  }
  for (shape in setdiff(constraint, "log-concave")) {
    curvature <- shape %in% c("convex", "concave")
    v <- if (curvature) diff(values) / diff(env$x) else values
    index <- seq_along(v)[-1L]
    direction <- if (shape == "unimodal") .np_shape_mode_sign(env$x, mode) else
      if (shape %in% c("convex", "nondecreasing")) 1 else -1
    # Propagate the rounding of the public double-precision fitted levels
    # through the two subtractions and (for curvature) their actual spacings.
    error <- 64*.Machine$double.eps*pmax(scale$level,abs(values))
    edge <- head(error,-1L) + tail(error,-1L)
    if (curvature) {
      edge <- edge / diff(env$x)
      edge <- head(edge,-1L) + tail(edge,-1L)
    }
    add(shape, direction * diff(v), env$x[index + as.integer(curvature)],
        .np_shape_units(scale, as.integer(curvature)), arithmetic = edge)
  }
  if (!length(out)) return(data.frame(type=character(), x=numeric(), slack=numeric(),
                                       tolerance=numeric(), roundoff=numeric()))
  do.call(rbind, unname(out))
}

.np_shape_solve <- function(A, env, constraint, density, reference = NULL, derivatives = list(),
                            mode = NULL, log.geometry = NULL, polish = FALSE, scale, groups, reproduced = NULL, hat = NULL, candidate = NULL, mass = NULL) {
  n <- ncol(A)
  eq <- list(if (is.null(mass)) matrix(1, 1L, n) else matrix(mass, 1L)); be <- list(if (is.null(mass)) n else 1)
  ge <- bg <- list()
  alternate <- !is.null(reference) && !density && !is.null(hat) && scale$level > 0
  if (alternate) {
    origin <- attr(hat,"response") / scale$level
    # Extremely small or zero responses are handled in the original weights.
    alternate <- all(is.finite(origin) & abs(origin) > sqrt(.Machine$double.xmin))
  }
  ue <- if (alternate) list(matrix(1/origin,1L,n)) else list()
  ug <- list()
  re <- list(1); rg <- list()
  label <- list(eq = "weight normalization", ge = character())
  add <- function(mat, b, equality = FALSE, type = NULL, x = NULL, unweighted = NULL, factor = 1) {
    if (!nrow(mat)) return()
    if (alternate) {
      if (equality) re[[length(re)+1L]] <<- factor else rg[[length(rg)+1L]] <<- factor
      if (equality) ue[[length(ue)+1L]] <<- unweighted
      else ug[[length(ug)+1L]] <<- unweighted
    }
    side <- if (equality) "eq" else "ge"
    label[[side]] <<- c(label[[side]], paste(type, "at", sprintf("%.17g",x)))
    if (equality) {
      eq[[length(eq) + 1L]] <<- mat
      be[[length(be) + 1L]] <<- b
    } else {
      ge[[length(ge) + 1L]] <<- mat
      bg[[length(bg) + 1L]] <<- b
    }
  }
  add.restriction <- function(matrix, target, units, type, x, exact = FALSE, H = NULL) {
    # Express every row in its natural units before the numerical solve.
    units <- rep_len(units, nrow(matrix))
    divisor <- ifelse(units > 0, units, 1)
    add(matrix/divisor, (target - .np_shape_allowance(scale, units, exact))/divisor,
        exact, type, x, if (alternate) H, divisor/scale$level)
  }
  add.bounds <- function(A, env, order, H) {
    fixed <- env$lower == env$upper
    for (side in c("lower", "upper")) {
      sign <- if (side == "lower") 1 else -1
      i <- is.finite(env[[side]]) & !fixed
      add.restriction(sign * A[i,,drop = FALSE], sign * env[[side]][i],
          .np_shape_units(scale, order, env[[side]][i]),
          type = paste0(side, "(s=", order, ")"), x = env$x[i], H = if (alternate) sign*H[i,,drop=FALSE])
    }
    add.restriction(A[fixed,,drop = FALSE], env$lower[fixed], .np_shape_units(scale, order, env$lower[fixed]),
        paste0("equality(s=", order, ")"), env$x[fixed], TRUE, if (alternate) H[fixed,,drop=FALSE])
  }
  add.bounds(A, env, 0L, hat)
  for (d in derivatives) add.bounds(d$A, d$env, d$s, d$hat)
  for (nodes in groups) {
    index <- match(nodes, env$x)
    levels <- A[index,,drop=FALSE]
    for (shape in setdiff(constraint, "log-concave")) {
      curvature <- shape %in% c("convex", "concave")
      if (!is.null(reproduced)) {
        U <- .np_shape_differences(reproduced$hat[index,,drop=FALSE],rep(1,n),
                                   nodes, curvature, reproduced$train,reproduced$affine[index])
        # Three verified global-linear rows have exactly zero curvature.
        global <- attr(reproduced$hat,"shape.global.row",exact=TRUE)[index]
        if (curvature && length(global)>=3L) {
          start <- seq_len(length(global)-2L)
          U[global[start] & global[start+1L] & global[start+2L],] <- 0
        }
        D <- sweep(U,2L,reproduced$response,"*")
      } else {
        D <- diff(levels)
        if (curvature) D <- diff(D/diff(nodes))
        if (alternate) {
          U <- diff(hat[index,,drop=FALSE])
          if (curvature) U <- diff(U/diff(nodes))
        }
      }
      sign <- if (shape == "unimodal") .np_shape_mode_sign(nodes, mode) else
        if (shape %in% c("convex", "nondecreasing")) 1 else -1
      add.restriction(sign*D, numeric(nrow(D)), .np_shape_units(scale, as.integer(curvature)),
                      shape, tail(nodes, nrow(D)), H = if (alternate) sign*U)
    }
  }
  if (density) add(diag(n), numeric(n), type = "mixture weight", x = seq_len(n))
  E <- do.call(rbind, eq)
  M <- if (length(ge)) rbind(E, do.call(rbind, ge)) else E
  target <- c(unlist(be), unlist(bg))
  if (!is.null(candidate)) {
    residual <- drop(M %*% candidate)-target
    arithmetic <- 64*.Machine$double.eps*pmax(1,abs(target),drop(abs(M) %*% abs(candidate)))
    return(all(residual >= -arithmetic) &&
           all(abs(residual[seq_len(nrow(E))]) <= arithmetic[seq_len(nrow(E))]))
  }
  B <- if (!is.null(reference)) {
    A[reference,,drop=FALSE] / if (scale$level > 0) scale$level else 1
  }
  labels <- unlist(label, use.names = FALSE)
  if (!is.null(mass))
    return(.np_shape_slice_project(M, target, nrow(E), labels, B, mass, log.geometry, polish))
  if (!is.null(log.geometry))
    return(.np_shape_log_solve(log.geometry, M, target, nrow(E), labels, B))
  coordinates <- if (alternate) list(M=do.call(rbind,c(ue,ug)),factor=unlist(c(re,rg)),origin=origin,
    C=hat[reference,,drop=FALSE],order=order(attr(hat,"train"),origin))
  .np_shape_project(M, target, nrow(E), labels, B, density, polish = polish, coordinates=coordinates)
}

.np_shape_project <- function(M, target, n.equal, labels, B, density, dual = FALSE, polish = FALSE, coordinates = NULL, mass = NULL) {
  n <- ncol(M)
  eq.rows <- seq_len(nrow(M)) <= n.equal
  failure <- function(message) {
    if (length(labels)) {
      separation <- if (is.null(mass)) M else sweep(M, 2L, n * mass, "/")
      finite <- is.null(mass) || all(is.finite(separation))
      if (dual && finite && .np_shape_log_separate(separation, target, n.equal))
        stop(structure(simpleError(message), class = c("np_shape_empty_region", "error", "condition")))
      witness <- if (finite) .np_shape_conflict(separation, target, n.equal, labels, simplex = dual)
      if (!is.null(witness)) {
        if (dual) stop(structure(simpleError(witness), class = c("np_shape_empty_region", "error", "condition")))
        stop("joint constraints are numerically infeasible; conflicting rows include ",
             witness, call. = FALSE)
      }
      if (dual)
        stop(structure(simpleError(message), class = c("np_shape_unresolved_region", "error", "condition")))
      stop(message, call. = FALSE)
    }
    stop(message, call. = FALSE)
  }
  if (!dual) {
    fixed <- rowSums(abs(M))==0
    impossible <- which(fixed & ifelse(eq.rows, target!=0, target>0))
    if (length(impossible))
      stop("infeasible zero response operator for ",labels[impossible[1L]],call.=FALSE)
    margin <- numeric(nrow(M))
    if (is.numeric(polish) && length(polish)) {
      mapped <- match(labels,names(polish))
      apply <- !eq.rows & !is.na(mapped)
      margin[apply] <- polish[mapped[apply]]
    }
    projection <- .np_shape_linear_projection(M,target,n.equal,B,density,margin,coordinates)
    if (is.null(projection)) failure("a feasible minimum-distance projection could not be certified")
    return(projection)
  }
  # A binding zero mixture coefficient has an exact representation. Eliminate
  # that coordinate and re-solve the original objective on its active face
  # when floating-point arithmetic returns a tiny negative coefficient.
  free <- seq_len(n)
  repeat {
    m <- M[,free,drop = FALSE]
    rhs <- target - rowSums(m)
    if (!is.null(B)) {
      # With w[pinned] = 0, their displacement from unit weights is -1.
      # QR of the augmented component operator keeps the Gallery penalty
      # even when the unregularized component rows are rank deficient.
      pinned <- setdiff(seq_len(n), free)
      k <- length(free)
      design <- rbind(B[,free,drop = FALSE], diag(.Machine$double.eps^0.25, k))
      metric <- qr(design, LAPACK = TRUE)
      upper <- qr.R(metric)
      if (length(pinned)) {
        offset <- c(rowSums(B[,pinned,drop = FALSE]), numeric(k))
        center <- drop(qr.coef(metric, offset))
        rhs <- rhs - drop(m %*% center)
      }
      # z = R (delta - center)[pivot] has an identity Hessian.
      m <- t(forwardsolve(t(upper), t(m[,metric$pivot,drop = FALSE])))
    }
    norm <- sqrt(rowSums(m^2))
    zero <- norm == 0
    impossible <- which(zero & ifelse(eq.rows, abs(rhs) > 1e-12, rhs > 1e-12))
    if (length(impossible)) {
      if (dual) failure("incompatible zero row in a log-concavity relaxation")
      if (length(labels))
        stop("infeasible zero response operator for ",
             labels[impossible[1L]], call. = FALSE)
      stop("constraint has a zero response operator and an incompatible bound", call. = FALSE)
    }
    m <- m[!zero,,drop = FALSE] / norm[!zero]
    rhs <- rhs[!zero] / norm[!zero]
    neq <- sum(eq.rows[!zero])
    decomp <- qr(t(m[seq_len(neq),,drop = FALSE]), tol = 1e-12)
    basis <- decomp$pivot[seq_len(decomp$rank)]
    inequalities <- which(seq_len(nrow(m)) > neq)
    active <- if (n <= 64L) inequalities else integer()
    repeat {
      keep <- c(basis, active)
      rows <- m[keep,,drop = FALSE]
      # The minimum-distance displacement lies in the span of the active
      # normals. Reduce the identity Hessian when that span is small.
      Q <- if (nrow(rows) * 2L < ncol(rows))
        qr.Q(qr(t(rows), LAPACK = TRUE)) else NULL
      reduced <- if (is.null(Q)) rows else rows %*% Q
      k <- ncol(reduced)
      result <- tryCatch(quadprog::solve.QP(diag(k), numeric(k),
        t(reduced), rhs[keep], meq = length(basis), factorized = TRUE),
        error = function(e) failure(paste0("could not certify a solution to the shape constraints: ",
                                         conditionMessage(e))))
      delta <- if (is.null(Q)) result$solution else drop(Q %*% result$solution)
      gap <- drop(m %*% delta) - rhs
      if (any(abs(gap[seq_len(neq)]) > 1e-8))
        failure("dependent shape equalities could not be satisfied")
      missing <- setdiff(inequalities, active)
      violated <- missing[gap[missing] < -1e-12]
      if (!length(violated)) break
      add <- head(violated[order(gap[violated])], 16L)
      active <- c(active, add)
    }
    if (!is.null(B)) {
      delta[metric$pivot] <- backsolve(upper, delta)
      if (length(pinned)) delta <- delta + center
    }
    w <- numeric(n)
    w[free] <- 1 + delta
    negative <- which(w < 0)
    if (!density || !length(negative)) {
      multipliers <- numeric(nrow(M))
      idx <- which(!zero)[keep]
      lambda <- result$Lagrangian
      # solve.QP reports equality multiplier magnitudes. Recover their
      # signs from stationarity in the whitened coordinates.
      equal <- seq_along(basis)
      stationary <- result$solution
      if (length(active))
        stationary <- stationary - drop(crossprod(reduced[-equal, , drop = FALSE], lambda[-equal]))
      lambda[equal] <- qr.coef(qr(t(reduced[equal, , drop = FALSE]), LAPACK = TRUE), stationary)
      multipliers[idx] <- lambda / norm[idx]
      multipliers[!eq.rows] <- pmax(0, multipliers[!eq.rows])
      return(.np_shape_log_bound(w, M, target, multipliers, B, mass))
    }
    if (any(w[negative] < -1e-8)) stop("mixture nonnegativity could not be certified", call. = FALSE)
    free <- setdiff(free, negative)
  }
}

.np_shape_certify <- function(level, env, shapes, mode, scale, groups, plotting = FALSE) {
  bad <- which(!is.finite(level))
  if (!plotting && length(bad)) stop(sprintf("undefined target at %.16g; narrow the grid or refit",
                                env$x[bad[1L]]), call. = FALSE)
  d <- .np_shape_slacks(level, env, character(), scale=scale)
  for (nodes in groups) {
    i <- match(nodes,env$x)
    shape.env <- data.frame(x=nodes, lower=-Inf, upper=Inf)
    d <- rbind(d, .np_shape_slacks(level[i], shape.env, shapes, mode, scale))
  }
  d
}

.np_shape_fit <- function(object, state, parts, bounds, initial = NULL) {
  records <- state[["envelopes", exact = TRUE]]
  if (length(records)) {
    state$shorthand <- bounds
    bounds <- .np_shape_collect(records, 0L, bounds)
  }
  coordinates <- if (is.null(state$mode)) parts else c(parts, list(mode = state$mode))
  env <- .np_shape_envelope(coordinates, bounds)
  orders <- sort(unique(vapply(records, "[[", integer(1L), "s")))
  derivatives <- lapply(orders[orders > 0L], function(order) {
    band <- .np_shape_envelope(parts, .np_shape_collect(records, order), order, state$ordinal)
    list(s = order, env = band[is.finite(band$lower) | is.finite(band$upper), , drop = FALSE])
  })
  shape <- state$constraint
  if (!is.null(state$ordinal) && !length(shape) && !any(is.finite(env$lower) | is.finite(env$upper)) &&
      length(derivatives) && !any(vapply(derivatives, function(d) nrow(d$env) > 0L, logical(1L))))
    stop("no applicable ordered differences at the selected levels", call. = FALSE)
  log.shape <- "log-concave" %in% shape
  discrete.log <- log.shape && !is.null(state$ordinal)
  if (discrete.log && (nrow(env) != length(state$ordinal) || nrow(env) < 3L))
    stop("discrete log-concavity requires the complete fitted support and at least three levels", call. = FALSE)
  if ((any(shape %in% c("nondecreasing", "nonincreasing", "unimodal")) && nrow(env) < 2L) ||
      (any(shape %in% c("convex", "concave")) && nrow(env) < 3L))
    stop("too few distinct coordinates for the requested shape", call. = FALSE)
  n <- length(state$sample); m <- nrow(env)
  density <- state$family %in% c("npudens", "npcdens")
  # Older private fits used weight distance and did not store a selection.
  if (is.null(state$distance)) state$distance <- "weights"
  reference <- NULL
  if (state$distance == "fits") {
    if (is.null(state$reference.nodes)) state$reference.nodes <- env$x
    reference <- match(state$reference.nodes, env$x)
  }
  derivative.rows <- sum(vapply(derivatives, function(d)
    sum(is.finite(d$env$lower)) + sum(is.finite(d$env$upper)), numeric(1L)))
  rows <- 1 + derivative.rows + sum(is.finite(env$lower)) + sum(is.finite(env$upper)) +
    length(shape) * (m + sum(lengths(state$comparison.grids))) + density * n
  extra.operators <- length(derivatives) + 2L * log.shape
  if (log.shape) rows <- rows + 3 * m
  support <- env$x
  if (!is.null(state$ordinal) && length(derivatives)) {
    support <- sort(unique(c(env$x, unlist(lapply(derivatives, function(d)
      .np_shape_stencil(d$env$x, d$s))))))
  }
  .np_shape_coordinator(.np_shape_memory_check(n, length(support), rows, length(reference), extra.operators))
  .np_shape_check_training(object, state, rep(1, n))
  ordered.rows <- NULL
  if (!is.null(state$ordinal) && length(derivatives)) {
    ordered.rows <- .np_shape_matrix(object, state, support)
    A <- ordered.rows[match(env$x, support), , drop = FALSE]
  } else A <- .np_shape_matrix(object, state, env$x)
  bad <- which(rowSums(!is.finite(A)) != 0L)
  if (length(bad)) stop(sprintf("undefined operator at %.16g; narrow the grid or refit", env$x[bad[1L]]), call. = FALSE)
  .np_shape_hat_check(A, state, object$bws, env$x)
  if (is.null(state$ordinal)) A <- .np_shape_gaussian_ll(A,state,object$bws,env$x)
  reproduced <- NULL
  constant <- as.numeric(state$family != "npscoef" || state$index == 1L)
  if (!density && length(shape) &&
      all(abs(rowSums(A)-constant) <= 1e-10*pmax(1,rowSums(abs(A))))) {
      b <- object$bws
      local.linear <- is.null(state$ordinal) && (identical(b$regtype,"ll") ||
        (identical(b$regtype,"lp") && b$degree>0L))
      affine <- if (state$family %in% c("npreg","npindex") && isTRUE(local.linear)) {
        scale <- pmax(1,abs(env$x),drop(abs(A)%*%abs(state$sample)))
        abs(drop(A%*%state$sample)-env$x) <= 256*.Machine$double.eps*scale
      } else rep(FALSE,nrow(A))
      reproduced <- list(hat=A,response=state$y,train=state$sample,affine=affine)
    }
  hat <- if (!density && !is.null(reference)) {
    attr(A,"response") <- state$y
    attr(A,"train") <- state$sample
    A
  }
  if (!density) A <- sweep(A, 2L, state$y, "*")
  if (is.null(state$scale)) {
    # A concentrated slice can amplify last-bit changes in the shape rows.
    # Sum the fixed donor contributions in a reproducible response order.
    state$scale <- if (state$family == "npcdens")
      .np_shape_scale(A[, order(state$sample, state$conditioning.mass), drop = FALSE], state$sample)
    else .np_shape_scale(A, state$sample)
    if (!is.null(state$ordinal)) state$scale$span <- 1
  }
  scale <- state$scale
  .np_shape_monotone_bounds(env, shape, scale)
  # Relaxed adjacent comparisons are not transitive. Preserve the old edges
  # when new nodes split them, including across successive refinements.
  groups <- state$comparison.grids
  if (length(setdiff(shape, "log-concave")) &&
      !any(vapply(groups, identical, logical(1L), env$x))) groups <- c(groups, list(env$x))
  state$comparison.grids <- groups
  if (any(shape %in% c("concave","convex")) && any(diff(env$x) <=
      8*.Machine$double.eps*max(scale$span,abs(env$x)))) {
    i <- which.min(diff(env$x))
    stop(sprintf("distinct curvature coordinates %.17g and %.17g are too close to resolve their secant; separate the supplied points",
                 env$x[i],env$x[i+1L]),call.=FALSE)
  }
  for (j in seq_along(derivatives)) {
    d <- derivatives[[j]]
    dx <- d$env$x
    if (!length(dx)) {
      derivatives[[j]]$A <- matrix(numeric(), 0L, n)
      next
    }
    H <- if (is.null(ordered.rows)) .np_shape_derivative_matrix(object, state, dx, d$s) else
      .np_shape_difference_rows(ordered.rows, support, dx, d$s)
    if (!identical(dim(H), c(length(dx), n)) || any(!is.finite(H)))
      stop("undefined derivative operator for s = ", d$s, call. = FALSE)
    if (!is.null(hat)) derivatives[[j]]$hat <- H
    derivatives[[j]]$A <- if (density) H else sweep(H, 2L, state$y, "*")
  }
  mass <- state[["conditioning.mass", exact = TRUE]]
  geometry <- if (discrete.log) list(probability = A) else if (log.shape)
    .np_shape_log_geometry(state$sample, env$x, if (is.null(mass)) .np_physical_bandwidth(object$bws) else state$response.bandwidth)
  w <- if (is.null(initial)) rep(1, n) else unname(initial)
  check <- function(w) {
    pl <- if (state$family == "npplreg" && length(derivatives))
      .np_shape_component_fit(object, state, support, w)
    replay <- .np_shape_component(object, state, support, w, fit = pl)
    fitted <- if (is.null(ordered.rows)) replay else replay[match(env$x, support)]
    modeled <- drop(A %*% w)
    diagnostics <- .np_shape_certify(fitted, env, shape, state$mode, scale, groups)
    qp <- .np_shape_certify(modeled, env, shape, state$mode, scale, groups)
    mismatch <- which(abs(fitted - modeled) > 1e-8 * pmax(1, abs(fitted), abs(modeled)))
    if (length(mismatch)) stop(sprintf("target operator and fixed-bandwidth evaluator disagree at %.16g",
                                        env$x[mismatch[1L]]), call. = FALSE)
    if (discrete.log) {
      diagnostics <- rbind(diagnostics, .np_shape_mass_diagnostics(fitted))
      qp <- rbind(qp, .np_shape_mass_diagnostics(modeled))
    } else if (log.shape)
      diagnostics <- rbind(diagnostics, .np_shape_log_diagnostics(geometry, if (is.null(mass)) w else w * mass))
    values <- list()
    for (d in derivatives) {
      dx <- d$env$x
      fitted.d <- if (!length(dx)) numeric() else if (!is.null(ordered.rows))
        as.double(.np_shape_difference_rows(replay, support, dx, d$s)) else
        .np_shape_derivative(object, state, dx, w, d$s, beta = pl$xcoef)
      modeled.d <- drop(d$A %*% w)
      .np_shape_agree(fitted.d, modeled.d, dx, d$s, "derivative operator and evaluator disagree")
      if (any(state$sample %in% dx) && .np_shape_has_generalized_nn(object$bws, state$family)) {
        train <- .np_shape_derivative(object, state, state$sample, w, d$s, training = TRUE, beta = pl$xcoef)
        idx <- match(state$sample, dx)
        keep <- !is.na(idx)
        .np_shape_agree(train[keep], fitted.d[idx[keep]], state$sample[keep], d$s,
                        "training and explicit derivative evaluators disagree")
      }
      diagnostics <- rbind(diagnostics, .np_shape_derivative_slacks(fitted.d, d$env, d$s, scale))
      qp <- rbind(qp, .np_shape_derivative_slacks(modeled.d, d$env, d$s, scale))
      values[[as.character(d$s)]] <- transform(d$env, fitted = fitted.d)
    }
    list(ok = all(qp$slack >= -qp$tolerance - qp$roundoff) &&
           all(diagnostics$slack >= -diagnostics$tolerance - diagnostics$roundoff) &&
           (if (is.null(mass)) abs(sum(w) - n) <= 1e-9 * n else abs(sum(mass*w)-1) <= 1e-9) && (!density || all(w >= 0)),
         diagnostics = diagnostics, operator = qp, levels = fitted, derivatives = values)
  }
  evaluated <- check(w)
  solved <- !evaluated$ok
  # A refined nonlinear fit can start feasible but cease to be optimal.
  if (discrete.log && any(w != 1)) solved <- TRUE
  if (!solved && !log.shape) solved <- !.np_shape_coordinator(.np_shape_solve(
    A,env,shape,density,reference,derivatives,state$mode,scale=scale,groups=groups,
    reproduced=reproduced,hat=hat,candidate=w,mass=mass))
  if (solved) {
    result <- .np_shape_coordinator(.np_shape_solve(A, env, shape, density, reference,
                                                    derivatives, state$mode, geometry,scale=scale,groups=groups,reproduced=reproduced,hat=hat,mass=mass))
    if (log.shape) {
      w <- result$weights
      state$log.search <- result$certificate
    } else {
      w <- result$weights
      state$optimality <- result[c("lower","upper","tolerance")]
    }
    evaluated <- check(w)
    if (!log.shape) for (attempt in seq_len(3L)) {
      if (evaluated$ok) break
      # Correct only rows that fail public replay. The lower bound always
      # uses the original modeled slack; an excessive change fails the gap.
      d <- rbind(evaluated$diagnostics,evaluated$operator)
      d <- d[d$tolerance > 0 & d$slack < -d$tolerance-d$roundoff,,drop=FALSE]
      if (!nrow(d)) break
      kind <- ifelse(d$type %in% c("lower","upper"),paste0(d$type,"(s=0)"),d$type)
      key <- paste(kind,"at",sprintf("%.17g",d$x))
      extra <- tapply((d$roundoff-d$slack-d$tolerance)*(scale$relative/d$tolerance),key,max)
      if (attempt==1L) margin <- numeric()
      old <- margin[names(extra)]
      old[is.na(old)] <- 0
      margin[names(extra)] <- old+as.numeric(extra)
      result <- .np_shape_coordinator(.np_shape_solve(A, env, shape, density, reference,
        derivatives, state$mode, polish=margin,scale=scale,groups=groups,reproduced=reproduced,hat=hat,mass=mass))
      w <- result$weights
      state$optimality <- result[c("lower","upper","tolerance")]
      evaluated <- check(w)
    }
    if (!evaluated$ok) {
      d <- evaluated$diagnostics
      bad <- which(d$slack < -d$tolerance - d$roundoff)
      detail <- if (length(bad)) {
        i <- bad[which.min(d$slack[bad] / d$tolerance[bad])]
        sprintf(" for %s at %.16g (violation %.5g, tolerance %.5g)",
                d$type[i], d$x[i], -d$slack[i], d$tolerance[i])
      } else " for the operator or weight normalization"
      stop("solution failed shape certification", detail,
           "; inspect the spacing or try an explicit grid", call. = FALSE)
    }
  }
  if (any(w != 1)) .np_shape_check_training(object, state, w)
  state$weights <- setNames(w, row.names(state$x))
  state$parts <- parts
  state$bounds <- bounds
  state$nodes <- transform(env, fitted = evaluated$levels)
  if (!is.null(state$ordinal)) state$nodes$level <- .np_shape_labels(env$x, state$ordinal)
  if (log.shape && is.null(state$log.search))
    state$log.search <- list(method = "unit weights", regions = 0L, lower = 0, upper = 0, tolerance = 0)
  if (length(derivatives)) state$derivatives <- evaluated$derivatives
  state$diagnostics <- evaluated$diagnostics
  B <- if (!is.null(reference)) A[reference,,drop=FALSE] / if (scale$level > 0) scale$level else 1
  state$objective <- .np_shape_loss(w,B)
  if (!log.shape && state$objective == 0)
    state$optimality <- list(lower=0,upper=0,tolerance=0)
  # A normalized constant response can be a much better feasible witness
  # than a numerically unstable projection. Check it with the *public*
  # fitted curve before accepting a more expensive regression solution.
  if (solved && !density && all(state$y!=0)) {
    reciprocal <- min(abs(state$y))/state$y
    if (sum(reciprocal)!=0) {
      witness <- n*reciprocal/sum(reciprocal)
      if (all(is.finite(witness)) &&
          .np_shape_loss(witness,B)+1e-7*max(1,state$objective)<state$objective &&
          check(witness)$ok)
        stop("the proposed projection exceeds a certified feasible weight objective",call.=FALSE)
    }
  }
  state$solved <- solved
  .np_shape_finish(object, state)
}

.np_shape_method <- function(object, constraint = NULL, lower = NULL, upper = NULL,
                             at = c("sample+grid", "sample", "grid"), grid = NULL,
                             ngrid = NULL, target = NULL, ...,
                             distance = c("weights", "fits"), bounds = NULL, mode = NULL) {
  if (!is.null(object[["shape", exact = TRUE]]))
    stop("use npshaperefine() to extend a constrained fit", call. = FALSE)
  at <- match.arg(at)
  distance <- match.arg(distance)
  shapes <- .np_shape_names(constraint)
  if (!length(shapes) && is.null(lower) && is.null(upper) && is.null(bounds))
    stop("supply a shape or a level or derivative bound", call. = FALSE)
  state <- .np_shape_state(object, target, ...)
  if (any(shapes %in% c("unimodal", "log-concave")) && !(state$family %in% c("npudens", "npcdens")))
    stop("log-concave and unimodal constraints require a univariate npudens fit or a supported conditional density slice", call. = FALSE)
  if ("unimodal" %in% shapes) {
    if (!is.null(state$ordinal)) mode <- .np_shape_ranks(mode, state$ordinal)
    if (!is.numeric(mode) || length(mode) != 1L || !is.null(dim(mode)) || !is.finite(mode))
      stop("unimodal requires one finite numeric mode", call. = FALSE)
    state$mode <- as.double(mode)
  } else if (!is.null(mode)) stop("mode requires constraint = 'unimodal'", call. = FALSE)
  state$constraint <- shapes
  state$distance <- distance
  if ((!is.null(grid) && !is.null(ngrid)) ||
      (at == "sample" && (!is.null(grid) || !is.null(ngrid))))
    stop("choose one grid specification and a grid-enabled 'at'", call. = FALSE)
  parts <- list()
  if (at != "grid") parts$sample <- state$sample
  if (at != "sample") {
    if (is.null(grid)) {
      grid <- .np_shape_grid(object, state, ngrid)
      if (at == "sample+grid" && is.null(state$ordinal)) {
        mapped <- .np_shape_snap_generated(grid, state$sample)
        grid <- mapped
      }
    }
    parts$grid <- .np_shape_ranks(grid, state$ordinal)
  }
  lower <- .np_shape_label_bound(lower, state$ordinal)
  upper <- .np_shape_label_bound(upper, state$ordinal)
  if (!is.null(bounds))
    state$envelopes <- .np_shape_coordinator(lapply(.np_shape_bound_records(bounds, object, state),
                                                    .np_shape_realize, parts = parts))
  bounds <- .np_shape_coordinator(list(lower = .np_shape_bounds(lower, parts, "lower"),
                 upper = .np_shape_bounds(upper, parts, "upper")))
  state$at <- at
  .np_shape_fit(object, state, parts, bounds)
}

npshape.npregression <- npshape.singleindex <-
  npshape.plregression <- npshape.pljointregression <- npshape.smoothcoefficient <-
  npshape.npdensity <- npshape.condensity <- .np_shape_method

npshaperefine <- function(object, grid, lower = NULL, upper = NULL, bounds = NULL) {
  if (inherits(object, "npquantileshape"))
    return(.np_quantile_shape_refine(object, grid, lower, upper, bounds))
  s <- object[["shape", exact = TRUE]]
  if (is.null(s)) stop("npshaperefine requires a constrained fit", call. = FALSE)
  if (isTRUE(s$version < 2L) && length(s$derivatives) &&
      s$family %in% c("npreg", "npindex", "npplreg"))
    stop("reapply npshape() to the original fit to replace legacy Taylor derivative bounds", call. = FALSE)
  if (is.null(s$scale))
    stop("reapply npshape() to the original fit before refining legacy fixed-tolerance constraints",call.=FALSE)
  new <- list(grid = .np_shape_ranks(grid, s$ordinal))
  lower <- .np_shape_label_bound(lower, s$ordinal)
  upper <- .np_shape_label_bound(upper, s$ordinal)
  if (!is.null(bounds) || length(s[["envelopes", exact = TRUE]])) {
    specs <- .np_shape_coordinator(.np_shape_bound_records(bounds, object, s))
    s$envelopes <- .np_shape_coordinator(.np_shape_extend_records(s$envelopes, specs, new))
    if (!is.null(s$shorthand)) s$bounds <- s$shorthand
  }
  bounds <- .np_shape_coordinator(.np_shape_extend_bounds(s, new, lower, upper))
  object <- .np_shape_unmark(object)
  .np_shape_fit(object, s, c(s$parts, new), bounds, s$weights)
}

.np_shape_frame <- function(x, name) setNames(data.frame(x), name)

.np_shape_unmark <- function(object) {
  if (inherits(object, "npcdensshape")) return(object$unrestricted)
  attr(object$bws, "np.shape.required") <- NULL
  if (inherits(object, "plregression")) object$bw <- object$bws
  object[["shape"]] <- NULL
  object
}

.np_shape_guard <- function(x) {
  if (isTRUE(attr(x, "np.shape.required", exact = TRUE)) ||
      (inherits(x, c("npregression", "singleindex", "plregression", "pljointregression", "smoothcoefficient", "npdensity")) &&
       !is.null(x[["shape", exact = TRUE]])))
    stop("this operation cannot use constrained bandwidth or inference; use the constrained fit for point prediction, or the original fit for unrestricted estimation", call. = FALSE)
}

weights.npregression <- function(object, ...) {
  if (is.null(object[["shape", exact = TRUE]])) return(NextMethod())
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "weights")
  object$shape$weights
}

.np_shape_print <- function(s) {
  cat("Shape-constrained", s$target, "on", nrow(s$nodes), "distinct coordinates\n")
  if (length(s$constraint)) cat("Shape:", paste(s$constraint, collapse = ", "), "\n")
  if (!is.null(s$mode)) cat("Specified mode:", format(.np_shape_labels(s$mode, s$ordinal)), "\n")
  label <- if (identical(s$distance, "fits")) "Regularized squared component distance / 2:" else
    "Squared weight distance / 2:"
  cat(label, format(s$objective), "\n")
}

weights.singleindex <- weights.plregression <- weights.pljointregression <- weights.smoothcoefficient <-
  weights.npdensity <- weights.npregression

update.pljointregression <- update.pljointbandwidth <-
  update.rbandwidth <- update.sibandwidth <- update.plbandwidth <-
  update.scbandwidth <- update.bandwidth <- update.npregression <- update.singleindex <- update.plregression <-
  update.smoothcoefficient <- update.npdensity <- function(object, ...) {
    .np_shape_guard(object)
    NextMethod()
  }

.np_shape_extend_bounds <- function(s, new, lower, upper) {
  bounds <- s$bounds
  for (side in c("lower", "upper")) {
    supplied <- if (side == "lower") lower else upper
    split <- is.list(supplied)
    if (split && (is.null(names(supplied)) || anyDuplicated(names(supplied)) ||
                  !all(names(supplied) %in% c("sample", "grid"))))
      stop("name refinement envelopes by their original sample or grid source", call. = FALSE)
    scalars <- numeric()
    for (r in s$bounds[[side]]) {
      if (r$kind == "function") {
        fn <- if (split) supplied[[r$part]] else supplied
        if (!is.function(fn)) stop("resupply the ", side, " function for ", r$part, " to extend its envelope", call. = FALSE)
        old <- .np_shape_bounds(fn, list(grid = r$x), side)[[1L]]
        if (!identical(old$value, r$value)) stop("resupplied envelope differs at recorded coordinates", call. = FALSE)
      }
      if (r$kind == "scalar") scalars <- c(scalars, r$value[1L])
    }
    if (length(scalars)) {
      b <- if (side == "lower") max(scalars) else min(scalars)
      bounds[[side]] <- c(bounds[[side]], .np_shape_bounds(b, new, side))
    }
    if (split) {
      for (part in names(supplied)) {
        source <- setNames(new, part)
        bounds[[side]] <- c(bounds[[side]], .np_shape_bounds(supplied[[part]], source, side))
      }
    } else bounds[[side]] <- c(bounds[[side]], .np_shape_bounds(supplied, new, side))
  }
  bounds
}

# The ordinary master call already owns one optimizer. When the caller
# explicitly broadcasts the operation, agree on the result before the next
# collective, including failures while evaluating user-supplied envelopes.
.np_shape_coordinator <- function(expr) {
  if (!.npRmpi_manual_bcast_in_context()) return(expr)
  root <- mpi.comm.rank(1L) == 0L
  packet <- if (root) tryCatch(list(ok = TRUE, value = expr),
    error = function(e) list(ok = FALSE, message = conditionMessage(e)))
  received <- mpi.bcast.Robj(packet, rank = 0L, comm = 1L)
  if (!root) packet <- received
  if (!packet$ok) stop(packet$message, call. = FALSE)
  packet$value
}

.np_shape_memory_check <- function(n, m, rows, nref, nderiv = 0L) {
  bytes <- 8 * (6 * n * m * (1 + nderiv) + 5 * n * rows + 3 * n^2)
  # The coordinator factors a dense augmented reference operator for fit distance.
  if (nref > 0L) bytes <- bytes + 8 * (6 * n^2 + 4 * n * nref + 2 * n * rows)
  # A broadcast hat can form a full matrix on each participant. Include
  # those row workspaces in the estimate before entering that collective.
  if (isTRUE(getOption("npRmpi.mpi.initialized", FALSE))) {
    workers <- max(0L, mpi.comm.size(1L) - 1L)
    bytes <- bytes + workers * 8 * (6 * n * m) * (1 + nderiv)
  }
  limit <- .np_shape_byte_limit()
  if (bytes > limit) stop(sprintf("dense shape problem needs an estimated %.1f MiB; use a smaller grid or raise options(np.shape.max.bytes=...) if memory permits", bytes/1024^2), call. = FALSE)
  invisible(TRUE)
}
