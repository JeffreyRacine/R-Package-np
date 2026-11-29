# Lawson--Hanson least-distance programming after projecting out equalities.
# The dual NNLS works on the constraint normals themselves, avoiding squared
# condition numbers when successive secants are almost dependent.
.np_shape_ldp <- function(rows, rhs, neq, progress = NULL) {
  qr.eq <- qr(t(rows[seq_len(neq),,drop=FALSE]), LAPACK=TRUE)
  target <- rhs[seq_len(neq)][qr.eq$pivot]
  centre <- forwardsolve(t(qr.R(qr.eq)), target)
  n <- ncol(rows)
  ge <- seq_len(nrow(rows)) > neq
  if (any(ge)) {
    G <- t(qr.qty(qr.eq, t(rows[ge,,drop=FALSE])))
    d <- rhs[ge] - drop(G[,seq_len(neq),drop=FALSE] %*% centre)
    G <- G[,-seq_len(neq),drop=FALSE]
  }
  z <- numeric(n-neq)
  if (any(ge) && any(d > 0) && length(z)) {
    E <- rbind(t(G), d)
    f <- c(z,1)
    u <- numeric(length(d))
    active <- integer()
    blocked <- logical(length(d))
    for (step in seq_len(8L*(n+length(d)))) {
      residual <- f - drop(E %*% u)
      gradient <- drop(crossprod(E,residual))
      available <- !blocked & !seq_along(u) %in% active
      if (!any(available) || max(gradient[available]) <=
          1e-10 * max(1,sqrt(sum(residual^2)))) {
        break
      }
      enter <- which.max(replace(gradient, !available, -Inf))
      active <- c(active, enter)
      repeat {
        qr.active <- qr(E[,active,drop=FALSE], tol=1e-13)
        if (qr.active$rank < length(active)) {
          blocked[enter] <- TRUE
          active <- setdiff(active,enter)
          break
        }
        candidate <- qr.coef(qr.active, f)
        bad <- which(candidate <= 0)
        if (!length(bad)) {
          u[active] <- candidate
          break
        }
        old <- u[active[bad]]
        fraction <- ifelse(old==0, 0, old/(old-candidate[bad]))
        leave <- bad[which.min(fraction)]
        u[active] <- u[active] + min(fraction)*(candidate-u[active])
        u[active[leave]] <- 0
        active <- active[-leave]
        blocked[] <- FALSE
        if (!length(active)) break
      }
      if (step %% 20L == 0L)
        .np_progress_activity_step(progress, detail=sprintf("resolving constraint normals (%d)",step))
    }
    # Recover the primal point on the identified face without subtracting
    # nearly parallel dual normals. Accept only a feasible, stationary face
    # with nonnegative inequality multipliers (the convex QP certificate).
    certified <- FALSE
    for (pass in seq_len(2L*nrow(G)+1L)) {
      if (!length(active)) {
        z[] <- 0
        multiplier <- numeric()
      } else {
        face <- qr(t(G[active,,drop=FALSE]), LAPACK=TRUE)
        R <- qr.R(face)
        if (nrow(R)!=ncol(R) || rcond(R)<.Machine$double.eps) return(NULL)
        eq <- active[face$pivot]
        coords <- forwardsolve(t(R), d[eq])
        z <- drop(qr.qy(face,c(coords,numeric(ncol(G)-length(coords)))))
        multiplier <- backsolve(R,coords)
        if (any(multiplier < -1e-9)) {
          active <- setdiff(active,eq[which.min(multiplier)])
          next
        }
      }
      gaps <- drop(G %*% z)-d
      if (min(gaps) >= -1e-12*max(1,abs(z))) {
        certified <- TRUE
        break
      }
      add <- which.min(gaps)
      if (add %in% active) break
      active <- c(active,add)
    }
    if (!certified) return(NULL)
  }
  solution <- drop(qr.qy(qr.eq, c(centre,z)))
  gap <- drop(rows %*% solution)-rhs
  if (any(abs(gap[!ge])>1e-9) || any(gap[ge] < -1e-9)) return(NULL)
  solution
}
