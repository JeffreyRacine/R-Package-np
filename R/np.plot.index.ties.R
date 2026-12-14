# Conditional permutation average of the orthogonal difference variance.
# L is constant within tie groups. No assumption that y is ordered randomly.
.np_index_tied_difference <- function(x, y, L) {
  o <- order(x, method = "radix")
  z <- x[o]
  y <- y[o]
  n <- length(z)
  g <- cumsum(c(TRUE, diff(z) != 0))
  count <- tabulate(g)
  centres <- function(v) (rowsum(v, g, reorder = FALSE) / count)[g, , drop = FALSE]
  level <- as.vector(centres(y))
  v <- as.vector(rowsum((y - level)^2, g, reorder = FALSE) / pmax(count - 1L, 1L))[g]
  l <- t(L[,o,drop = FALSE])
  if (any(abs(l - centres(l)) > 1e-12 * pmax(1, abs(l)))) return(NULL)
  j <- seq_len(n)
  i <- j[-c(1L, n)]
  q <- (z[i + 1L] - z[i]) / (z[i + 1L] - z[i - 1L])
  q[!is.finite(q)] <- .5
  a <- c(0, -q, -1)
  b <- c(-1, q - 1, 0)
  c0 <- 1 / sqrt(1 + a*a + b*b)
  a <- a*c0
  b <- b*c0
  diff.rows <- function(u) a*(rbind(0, u[-n,,drop = FALSE]) - u) +
    b*(rbind(u[-1L,,drop = FALSE], 0) - u)
  # For row D_j, E[(D_j Y)^2 | permutations] minus (D_j mean_g)^2.
  # Adjacent tied entries contribute the negative covariance term.
  j1 <- j[-n]
  j2 <- j[-c(n-1L,n)]
  u <- v*(1 - 1/count[g])
  cov <- -(g[j1] == g[-1L]) * v[j1] / count[g[j1]]
  cov2 <- -(g[j2] == g[-(1:2)]) * v[j2] / count[g[j2]]
  extra <- c0^2*u + a^2*c(0,u[j1]) + b^2*c(u[-1L],0) +
    2*(a*c0*c(0,cov) + b*c0*c(cov,0) + a*b*c(0,cov2,0))
  scale <- as.vector(diff.rows(matrix(level)))
  k <- ceiling(sqrt(n))
  last <- function(j) 1L + ifelse(j < 1, 0L, ifelse(j >= n-k+1L,n,j+k%/%2L))
  cs <- rbind(0, matrixStats::colCumsums(l*l, useNames = FALSE))
  w <- (cs[last(j),,drop = FALSE] - cs[last(j-k),,drop = FALSE])/k
  lag1 <- (c0[j1]*a[-1L] + b[j1]*c0[-1L])^2
  lag2 <- (b[j2]*a[-(1:2)])^2
  tr <- colSums(w)
  tr2 <- colSums(w*w) + 2 * (colSums(lag1*w[j1,,drop = FALSE]*w[-1L,,drop = FALSE]) +
    colSums(lag2*w[j2,,drop = FALSE]*w[-(1:2),,drop = FALSE]))
  contrast <- diff.rows(l)
  norm <- sqrt(colSums(w*contrast^2))
  norm[norm == 0] <- 1
  we <- w*contrast / rep(norm,each=n)
  d <- c0*we + rbind((a*we)[-1L,,drop = FALSE],0) + rbind(0,(b*we)[-n,,drop = FALSE])
  removed <- colSums(d*d)
  t <- tr - removed
  t2 <- tr2 - 2*colSums(w*diff.rows(d)^2) + removed^2
  if (any(!is.finite(t) | t <= 1e-10*tr | t2 <= 1e-10*tr2)) return(NULL)
  rss <- colSums(w*(scale^2 + extra)) - colSums(we*scale)^2 - colSums(v*(d-centres(d))^2)
  rbind(df=t*t/t2, variance=colSums(l*l)*rss/t)
}
