# A failed identification check remains an error for a requested method.
# Automatic selectors may use its type to retain an eligible incumbent.
.np_bias_unavailable <- function(message, role, call=NULL) {
    e <- simpleError(message, call=call)
    e$role <- role
    class(e) <- c("np_bias_unavailable",class(e))
    stop(e)
}

# Bounded operators for bias-corrected inference. Regression supplies the
# polynomial/profile adapter; composition and residual application are generic.
# Extracted from the admitted Gate26 arithmetic; no observation-square storage.

.np_bias_solve <-
function (W, k, v, role = "auxiliary pilot")
{
    out <- .npreghat_solve_eval(W, v, k, ridge.base = 0, canonical.lp = TRUE, allow.empty.rows = FALSE)
    if (is.null(out) || !is.finite(out$ridge) || out$ridge != 0)
        .np_bias_unavailable(paste0(role, " requires regularization; bias correction needs an identified auxiliary fit. Inspect sparse training tails and the corresponding pilot bandwidth/degree controls."),role)
    row <- k * drop(W %*% out$v)
    if (any(!is.finite(row)))
        stop(paste0(role, " produced nonfinite observation weights"), call. = FALSE)
    row
}

.np_bias_key <-
function (spec, e)
{
    if (!length(spec$factor.cols))
        return("all")
    paste(vapply(e[spec$factor.cols], as.integer, integer(1)), collapse = ":")
}

.np_bias_projection <-
function (spec, e, degree, nu)
{
    drop(W.lp(spec$xcon, exdat = e[spec$numeric.cols], degree = degree, gradient.vec = if (sum(nu))
        nu
    else NULL, basis = "glp", bernstein.basis = spec$bernstein))
}

.np_bias_projector <-
function (spec, anchor)
{
    n <- nrow(spec$x)
    stopifnot(nrow(anchor) == 1L)
    k <- drop(.np_kernel_weights_direct(spec$pilot.bws, txdat = spec$xcon, exdat = anchor[spec$numeric.cols],
        bandwidth.divide = TRUE))
    if (any(!is.finite(k)) || any(k < 0))
        stop("P0 projection requires finite nonnegative pilot weights", call. = FALSE)
    blocks <- vector("list", length(spec$groups))
    block.index <- 0L
    for (ii in spec$groups) {
        Q <- spec$Q[ii, , drop = FALSE]
        weight <- k[ii]
        G <- crossprod(Q, Q * weight)
        width <- ncol(Q)
        rank.bound <- min(width, sum(weight != 0))
        solve.canonical <- function(rhs) {
            z <- .Call("C_np_lp_adjoint_prepared_ridge", G, as.double(rhs), as.integer(length(ii)), as.integer(rank.bound),
                PACKAGE = "np")
            if (!is.finite(z$ridge) || z$ridge != 0 || any(!is.finite(z$v)))
                .np_bias_unavailable("P0 projection requires regularization; inspect sparse training profiles and p0.bandwidth/p0.scale or the auxiliary degree", "P0")
            z$v
        }
        inverse <- matrix(0, width, width)
        for (j in seq_len(width)) {
            rhs <- numeric(width)
            rhs[j] <- 1
            inverse[, j] <- solve.canonical(rhs)
        }
        block.index <- block.index + 1L
        blocks[[block.index]] <- list(indices = ii, Q = Q,
            coefficient = inverse %*% t(Q * weight))
    }
    list(blocks = blocks)
}

.np_bias_projectors <-
function (spec, grid, map, reference = FALSE)
{
    anchors <- unique(grid[spec$numeric.cols])
    lapply(seq_len(nrow(anchors)), function(a) {
        match <- Reduce(`&`, lapply(seq_len(spec$d), function(j) grid[[spec$numeric.cols[j]]] == anchors[[j]][a]))
        list(rows = which(match[map$row]), e = grid[which(match)[1L], , drop = FALSE], blocks = .np_bias_projector_blocks(spec,
            grid[which(match)[1L], , drop = FALSE], reference))
    })
}

.np_bias_right_residual <-
function (W, projectors)
{
    for (a in projectors) for (b in a$blocks) {
        z <- W[a$rows, b$indices, drop = FALSE]
        W[a$rows, b$indices] <- z - (z %*% b$Q) %*% b$coefficient
    }
    W
}

.np_bias_kernel <-
function (x, z, h)
{
    stopifnot(nrow(z) <= 16L)
    out <- matrix(0, nrow(x), nrow(z))
    for (j in seq_along(h)) out <- out + outer(x[, j], z[, j], "-")^2/h[j]^2
    exp(-out/2)
}

.np_bias_stable_prepare <-
function (spec, grid, map, block = 16L)
{
    stopifnot(block >= 1L, block <= 16L, length(spec$q) == spec$d, all(spec$q >= 1L), length(spec$b) == spec$d, length(spec$h) == spec$d,
        all(is.finite(spec$b)), all(spec$b > 0), all(is.finite(spec$h)), all(spec$h > 0), nrow(map) <=
            500L, ncol(spec$Q) < min(lengths(spec$groups)))
    projectors <- .np_bias_projectors(spec, grid, map)
    stopifnot(length(projectors) <= 25L)
    x <- as.matrix(spec$xcon)
    for (a in seq_along(projectors)) {
        g <- drop(.np_kernel_weights_direct(spec$pilot.bws, txdat = spec$xcon, exdat = projectors[[a]]$e[spec$numeric.cols],
            bandwidth.divide = TRUE))
        if (any(!is.finite(g)) || any(g <= 0))
            .np_bias_unavailable("P0 stability weights underflowed; inspect sparse training tails and p0.bandwidth/p0.scale", "P0")
        for (b in seq_along(projectors[[a]]$blocks)) {
            p <- projectors[[a]]$blocks[[b]]
            ii <- p$indices
            qrfit <- qr(p$Q * sqrt(g[ii]))
            if (qrfit$rank != ncol(p$Q))
                .np_bias_unavailable("P0 weighted polynomial design is rank deficient; inspect the auxiliary degree and training support", "P0")
            p$g <- g[ii]
            p$thin <- qr.Q(qrfit) * sqrt(g[ii])
            p$projected.trace <- 0
            projectors[[a]]$blocks[[b]] <- p
        }
    }
    for (b in seq_along(spec$groups)) {
        ii <- spec$groups[[b]]
        width <- ncol(spec$Q)
        thin <- do.call(cbind, lapply(projectors, function(a) a$blocks[[b]]$thin))
        tr <- numeric(ncol(thin))
        for (first in seq.int(1L, length(ii), by = block)) {
            jj <- seq.int(first, min(length(ii), first + block - 1L))
            K <- .np_bias_kernel(x[ii, , drop = FALSE], x[ii[jj], , drop = FALSE], spec$h)
            tr <- tr + colSums(thin[jj, , drop = FALSE] * crossprod(K, thin))
        }
        for (a in seq_along(projectors)) {
            p <- projectors[[a]]$blocks[[b]]
            p$projected.trace <- sum(tr[(a - 1L) * width + seq_len(width)])
            p$normalizer <- sum(p$g) - p$projected.trace
            if (!is.finite(p$normalizer) || p$normalizer <= 1e-08 * sum(p$g))
                .np_bias_unavailable("P0 residual operator has insufficient positive trace for bias correction", "P0")
            p$thin <- NULL
            projectors[[a]]$blocks[[b]] <- p
        }
    }
    list(projectors = projectors, x = x, h = spec$h, groups = spec$groups)
}

.np_bias_stable_product <-
function (W, op, block = 16L)
{
    stopifnot(nrow(W) <= 500L, ncol(W) == nrow(op$x), block >= 1L, block <= 16L)
    out <- matrix(0, nrow(W), ncol(W))
    for (ii in op$groups) for (first in seq.int(1L, length(ii), by = block)) {
        jj <- seq.int(first, min(length(ii), first + block - 1L))
        K <- .np_bias_kernel(op$x[ii, , drop = FALSE], op$x[ii[jj], , drop = FALSE], op$h)
        for (start in seq.int(1L, nrow(W), by = 128L)) {
            rr <- seq.int(start, min(nrow(W), start + 127L))
            out[rr, ii[jj]] <- W[rr, ii, drop = FALSE] %*% K
        }
    }
    for (a in op$projectors) for (b in a$blocks) out[a$rows, b$indices] <- sweep(out[a$rows, b$indices,
        drop = FALSE], 2L, b$g/b$normalizer, "*")
    out
}

.np_bias_stable_target <-
function (spec, grid, map, op)
{
    out <- matrix(0, nrow(map), nrow(spec$x))
    for (a in op$projectors) for (b in a$blocks) for (r in a$rows) {
        f <- .np_bias_frames(spec, grid[map$row[r], , drop = FALSE], map$target[r])
        for (k in seq_along(f$e)) if (.np_bias_key(spec, f$e[[k]]) == spec$keys[b$indices[1L]]) {
            e <- as.matrix(f$e[[k]][spec$numeric.cols])
            ii <- b$indices
            v <- drop(.np_bias_kernel(op$x[ii, , drop = FALSE], e, op$h))
            if (f$nu) {
                if (f$order==1L) v <- v * (op$x[ii, f$nu] - e[1L, f$nu])/op$h[f$nu]^2
                else v <- v * .np_bias_gaussian_derivatives(
                    (op$x[ii,f$nu]-e[1L,f$nu])/op$h[f$nu],op$h[f$nu],f$order)[,f$order+1L]
            }
            out[r, ii] <- out[r, ii] + f$sign[k] * v * b$g/b$normalizer
        }
    }
    out
}

.np_bias_pilot_qr <- function(Q, k, v, coordinate = NULL) {
    # Keep the established auxiliary identification/ridge policy. QR changes
    # arithmetic only; it must not admit a system rejected by the fitted policy.
    .np_bias_solve(Q, k, v, "P1 auxiliary pilot")
    if (any(!is.finite(k)) || any(k < 0))
        stop("P1 auxiliary pilot requires finite nonnegative weights")
    root.weight <- sqrt(k)
    derivative <- NULL
    if (is.null(coordinate)) {
        A <- Q * root.weight
    } else {
        # Weighted Leja nodes give a Newton basis for the same univariate
        # polynomial space. Scale each product before extending it so the
        # weighted columns stay resolved even for concentrated kernels.
        width <- max(abs(coordinate))
        p <- ncol(Q)
        A <- matrix(0, length(coordinate), p)
        A[, 1L] <- root.weight
        v <- derivative <- numeric(p)
        v[1L] <- 1
        for (j in seq_len(p - 1L)) {
            col <- A[, j]
            pivot <- which.max(abs(col))
            size <- abs(col[pivot])
            node <- coordinate[pivot]
            A[, j + 1L] <- (col / size) * ((coordinate - node) / width)
            difference <- -node / width
            v[j + 1L] <- (v[j] / size) * difference
            derivative[j + 1L] <- (v[j] / width + difference * derivative[j]) / size
        }
    }
    scale <- sqrt(colSums(A * A))
    if (any(!is.finite(scale)) || any(scale <= 0) || nrow(A) < ncol(A))
        .np_bias_unavailable("P1 auxiliary pilot requires an identified weighted design", "P1", call=sys.call())
    factor <- qr(sweep(A, 2L, scale, "/"), LAPACK = TRUE)
    R <- qr.R(factor)
    p <- ncol(Q)
    apply.value <- function(value) {
        rhs <- (value/scale)[factor$pivot]
        z <- backsolve(R, rhs, transpose = TRUE)
        drop(qr.qy(factor, c(z, numeric(nrow(Q) - p))))
    }
    project <- function(value) {
        z <- qr.qty(factor, value)
        if (length(z) > p) z[seq.int(p + 1L, length(z))] <- 0
        drop(qr.qy(factor, z))
    }
    list(root.weight = root.weight, mean = apply.value(v), value = apply.value,
         derivative = derivative, project = project)
}

# P1-specific same-system recurrence in fixed orthonormal QR coordinates.
# Differentiate in fixed orthonormal coordinates at the evaluation point.
# The zeroth augmented Gram matrix is identity; only observation rows enter
# its derivatives. This avoids repeatedly applying an ill-conditioned Gram
# inverse while retaining the existing weighted system and rank decision.
.np_bias_pilot_higher <- function(Q, weight, value, ratios, penalty=NULL,
                             role="P1 auxiliary higher derivative pilot",rank.tolerance=1e-12) {
 P<-ncol(Q);n<-nrow(Q);order<-nrow(value)-1L
 if (!is.matrix(value) || ncol(value)!=P || order<1L ||
      !is.matrix(ratios) || !identical(dim(ratios),c(n,order+1L)) ||
      length(weight)!=n || any(!is.finite(weight)) || any(weight<0))
    stop("invalid higher-order weighted-pilot geometry",call.=FALSE)
 if(is.null(penalty))penalty<-numeric(P)
 if (length(penalty)!=P || any(!is.finite(penalty)) || any(penalty<0))
    stop("invalid fixed auxiliary penalty",call.=FALSE)
 weighted<-Q*sqrt(weight)
 augmented<-if(any(penalty>0))rbind(weighted,diag(sqrt(penalty),P)) else weighted
 norm<-sqrt(colSums(augmented^2))
 if(any(!is.finite(norm))||any(norm<=0)).np_bias_unavailable(paste0(role," has an unsupported column"), role)
 fit<-qr(sweep(augmented,2L,norm,"/"),tol=rank.tolerance,LAPACK=FALSE)
 if(fit$rank!=P).np_bias_unavailable(paste0(role," is numerically unidentified"), role)
 R<-qr.R(fit);U<-qr.Q(fit)[seq_len(n),,drop=FALSE]
 V<-sweep(value,2L,norm,"/")
 target<-t(forwardsolve(t(R),t(V[,fit$pivot,drop=FALSE])))
 A<-G<-vector('list',order+1L)
 A[[1L]]<-t(U)*rep(sqrt(weight),each=P)
 for(j in seq_len(order))G[[j+1L]]<-crossprod(U,U*ratios[,j+1L])
 for(j in seq_len(order)){
  rhs<-t(U)*rep(sqrt(weight)*ratios[,j+1L],each=P)
  for(k in seq_len(j))rhs<-rhs-choose(j,k)*(G[[k+1L]]%*%A[[j-k+1L]])
  A[[j+1L]]<-rhs
 }
 out<-matrix(0,1L,n)
 for(j in 0:order)out<-out+choose(order,j)*(target[j+1L,,drop=FALSE]%*%A[[order-j+1L]])
 if(any(!is.finite(out)))stop(role," produced nonfinite derivative rows",call.=FALSE)
 drop(out)
}

.np_bias_pilot_rows <-
function (spec, at, derivatives = TRUE, orders = NULL, .training = FALSE, kernel.weights = NULL)
{
    ii <- spec$groups[[.np_bias_key(spec, at)]]
    if (is.null(ii))
        stop("missing pilot profile")
    x <- spec$xcon[ii, , drop = FALSE]
    u <- x
    for (d in seq_len(spec$d)) u[[d]] <- (x[[d]] - at[[spec$numeric.cols[d]]])/spec$b[d]
    if (.training && derivatives) stop("training P1 owner requests mean rows only")
    basis <- W.lp
    Q <- basis(u, degree = spec$q, basis = "glp", bernstein.basis = spec$bernstein)
    # A univariate training target already occurs at zero in this local design.
    index <- if (.training && spec$d == 1L) match(0, u[[1L]], nomatch = 0L) else 0L
    if (index > 0L) {
        v <- Q[index, ]
    } else {
        zero <- u[1, , drop = FALSE]
        zero[, ] <- 0
        v <- drop(basis(u, exdat = zero, degree = spec$q, basis = "glp", bernstein.basis = spec$bernstein))
    }
    k <- kernel.weights
    if (is.null(k))
        k <- drop(.np_kernel_weights_direct(spec$pilot.bws, txdat = x, exdat = at[spec$numeric.cols], bandwidth.divide = TRUE))
    # The QR uses the same weighted design after the canonical zero-ridge check.
    # It supplies univariate training means as well as derivative targets.
    # A singular support has no equivalent full-rank polynomial basis. Keep
    # its original solve, including the incumbent rank and ridge decision.
    univariate <- spec$d == 1L && ncol(Q) > 1L &&
        length(unique(u[[1L]][k > 0])) >= ncol(Q)
    precise <- univariate || (!.training && spec$d > 1L)
    if (!precise) {
        h <- .np_bias_solve(Q, k, v, "P1 auxiliary pilot")
    } else {
        factor <- .np_bias_pilot_qr(Q, k, v, if (univariate) u[[1L]])
        value <- factor$mean
        h <- factor$root.weight * value
    }
    dh <- list()
    if (derivatives)
        for (d in seq_len(spec$d)) {
            order <- if (is.null(orders)) 1L else orders[d]
            if (order>1L) {
                values <- do.call(rbind,lapply(0:order,function(j) {
                    s <- integer(spec$d);s[d] <- j
                    drop(basis(u,exdat=zero,degree=spec$q,gradient.vec=if(j)s else NULL,
                        basis="glp",bernstein.basis=spec$bernstein))/spec$b[d]^j
                }))
                ratios <- .np_bias_gaussian_derivatives(u[[d]],spec$b[d],order)
                dh[[d]] <- .np_bias_pilot_higher(Q,k,values,ratios,role="P1 auxiliary higher derivative pilot")
                next
            }
            nu <- integer(spec$d)
            nu[d] <- 1L
            if (univariate) {
                dv <- factor$derivative / spec$b[d]
            } else {
                dv <- drop(basis(u, exdat = zero, degree = spec$q, gradient.vec = nu, basis = "glp",
                    bernstein.basis = spec$bernstein))/spec$b[d]
            }
            if (precise) {
                w <- value * u[[d]]/spec$b[d]
                dh[[d]] <- factor$root.weight * (factor$value(dv) + w - factor$project(w))
            } else {
                coefficient <- .np_bias_solve(Q, k, dv, "P1 auxiliary derivative pilot")
                w <- h * u[[d]]/spec$b[d]
                dh[[d]] <- coefficient + w - .np_bias_solve(Q, k, drop(crossprod(Q, w)), "P1 auxiliary derivative pilot")
            }
        }
    if (!.training && univariate && !is.null(spec[["gaussian.pilot.range"]]) &&
        (!derivatives || is.null(orders) || orders[1L] == 1L)) {
        limits <- spec[["gaussian.pilot.range"]]
        e <- at[[spec$numeric.cols[1L]]]
        if ((e < limits[1L] || e > limits[2L]) && all(k > 0)) {
            row <- .Call("C_np_bias_gaussian_extrapolate", x[[1L]], e, spec$b[1L],
                         as.integer(spec$q), k, PACKAGE = "np")
            h <- row[, 1L]
            if (derivatives) dh[[1L]] <- row[, 2L]
        }
    }
    if (any(!is.finite(h)) || any(!is.finite(unlist(dh))))
        stop("P1 auxiliary pilot produced non-finite rows")
    list(indices = ii, mean = h, derivatives = dh)
}

.np_bias_right_compose <-
function (W, row_owner, block = 16L)
{
    if (!is.matrix(W) || !is.numeric(W) || nrow(W) < 1L || nrow(W) > 500L || any(!is.finite(W)) || !is.function(row_owner) ||
        length(block) != 1L || !is.finite(block) || block != floor(block) || block < 1L || block > 16L)
        stop("invalid streamed composition")
    n <- ncol(W)
    out <- matrix(0, nrow(W), n)
    for (first in seq.int(1L, n, by = block)) {
        ii <- seq.int(first, min(n, first + block - 1L))
        P <- row_owner(ii)
        if (!is.matrix(P) || !identical(dim(P), c(length(ii), n)) || any(!is.finite(P)))
            stop("invalid streamed row owner")
        out <- out + W[, ii, drop = FALSE] %*% P
    }
    if (any(!is.finite(out)))
        stop("nonfinite streamed composition")
    out
}

.np_bias_pilot_owner <-
function (spec)
{
    # All streamed P1 rows use the same fixed kernel bandwidth descriptor.
    fixed.univariate <- spec$d == 1L && identical(spec$pilot.bws[["type"]], "fixed")
    if (fixed.univariate && !inherits(spec$pilot.bws, "kbandwidth"))
        spec$pilot.bws <- kbandwidth(spec$pilot.bws)
    # A batched column and a scalar row must use the same donors in the same order.
    batch.weights <- fixed.univariate && length(spec$groups) == 1L &&
        identical(unname(spec$groups[[1L]]), seq_len(nrow(spec$x)))
    force(spec)
    function(ii) {
        if (length(ii) > 16L || anyNA(ii) || any(ii < 1L | ii > nrow(spec$x)) || any(ii != floor(ii)))
            stop("invalid pilot row request")
        weights <- if (batch.weights && length(ii) > 1L)
            .np_kernel_weights_direct(spec$pilot.bws, txdat = spec$xcon,
                                      exdat = spec$x[ii, spec$numeric.cols, drop = FALSE],
                                      bandwidth.divide = TRUE)
        ans <- matrix(0, length(ii), nrow(spec$x))
        for (j in seq_along(ii)) {
            row <- .np_bias_pilot_rows(spec, spec$x[ii[j], , drop = FALSE], FALSE,
                                       .training = TRUE,
                                       kernel.weights = if (!is.null(weights)) weights[, j])
            ans[j, row$indices] <- row$mean
        }
        ans
    }
}

.np_bias_residual_apply <-
function (owner, responses, block = 16L, centered = NULL)
{
    if (!is.function(owner) || !is.matrix(responses) || !is.numeric(responses) || nrow(responses) < 2L ||
        ncol(responses) < 1L || ncol(responses) > 9999L || any(!is.finite(responses)) || length(block) !=
        1L || !is.finite(block) || block != floor(block) || block < 1L || block > 16L)
        stop("invalid residual application")
    n <- nrow(responses)
    raw <- matrix(0, n, ncol(responses))
    leverage <- row_variance <- numeric(n)
    for (first in seq.int(1L, n, by = block)) {
        ii <- seq.int(first, min(n, first + block - 1L))
        H <- owner(ii)
        if (!is.matrix(H) || !identical(dim(H), c(length(ii), n)) || any(!is.finite(H)))
            stop("invalid residual row owner")
        # A nonzero hat entry certifies participation of that donor. Leave
        # partial-support rows with the incumbent residual arithmetic.
        if (!is.null(centered)) complete <- rowSums(H == 0) == 0L
        if (is.null(centered) || !all(complete))
            raw[ii, ] <- responses[ii, , drop = FALSE] - H %*% responses
        leverage[ii] <- H[cbind(seq_along(ii), ii)]
        H[cbind(seq_along(ii), ii)] <- H[cbind(seq_along(ii), ii)] - 1
        if (!is.null(centered) && any(complete))
            raw[ii[complete], ] <- -(H[complete, , drop = FALSE] %*% centered)
        row_variance[ii] <- rowSums(H^2)
    }
    if (any(!is.finite(row_variance)) || any(row_variance <= 0))
        stop("nonpositive residual row variance")
    list(raw = raw, residual = raw/sqrt(row_variance), leverage = leverage, row_variance = row_variance)
}

# The zero-ridge P0 residual eliminates every polynomial of degree <= q.
# Remove a bounded interpolating polynomial before applying the same hat row.
# Chebyshev nodes require no second fit or rank decision. Evaluate in two
# doubles so rounding the subtracted trend does not enter the residual.
.np_bias_gaussian_center <- function(x, y, degree, limits) {
    theta <- pi * (seq_len(degree + 1L) - 0.5) / (degree + 1L)
    nodes <- limits[1L] + (cos(theta) + 1) * (diff(limits) / 2)
    cosine <- cos(outer(theta, 0:degree))
    magnitude <- max(abs(y))
    values <- stats::approx(x, y / magnitude, xout = nodes, rule = 2L,
                            ties = mean)$y
    co <- drop(crossprod(cosine, values)) * (2 / (degree + 1L))
    co[1L] <- co[1L] / 2
    .Call("C_np_bias_gaussian_center", x, y, co,
          limits, magnitude, PACKAGE = "np")
}

.np_bias_p0_residuals <-
function (spec, responses, block = 16L, centered = NULL)
{
    if (!is.matrix(responses) || !is.numeric(responses) || nrow(responses) != nrow(spec$x) || ncol(responses) <
        1L || ncol(responses) > 9999L || any(!is.finite(responses)))
        stop("invalid P0 response matrix")
    out <- matrix(0, nrow(responses), ncol(responses))
    raw <- out
    leverage <- row_variance <- numeric(nrow(responses))
    for (ii in spec$groups) {
        x <- spec$xcon[ii, , drop = FALSE]
        owner <- function(jj) {
            H <- npreghat(spec$pilot.bws, txdat = x, exdat = x[jj, , drop = FALSE], output = "matrix",
                .np.require.finite = TRUE)
            ridge <- attr(H, "ridge.used", exact = TRUE)
            if (is.null(ridge) || any(!is.finite(ridge)) || any(ridge != 0))
                .np_bias_unavailable("P0 residual fit requires regularization at a training observation; trimming the evaluation grid cannot repair it. Inspect training tails and p0.bandwidth/p0.scale or the auxiliary degree","P0 residual")
            H
        }
        v <- .np_bias_residual_apply(owner, responses[ii, , drop = FALSE], block,
                                    if (!is.null(centered)) centered[ii])
        out[ii, ] <- v$residual
        raw[ii, ] <- v$raw
        leverage[ii] <- v$leverage
        row_variance[ii] <- v$row_variance
    }
    list(residual = out, raw = raw, leverage = leverage, row_variance = row_variance)
}

