test_that("external operator rows preserve multiplicity and matrix actions", {
  old <- options(np.profile.compress = TRUE, np.tree = FALSE,
                 np.categorical.compress = TRUE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(121L)
  x <- data.frame(u = sin(i*.34) + .005*i, k = ordered(i %% 3L))
  y <- data.frame(y = cos(i*.31) + x$u)
  q <- rep(c(7L, 2L, 6L, 1L, 1L), 7L)
  ex <- x[q, , drop = FALSE]
  ex$u <- ex$u + .001
  ey <- y[rev(q), , drop = FALSE]
  v <- cbind(i, y$y)
  for (type in c("fixed", "generalized_nn", "adaptive_nn")) {
    h <- if (type == "fixed") .41 else 17
    a <- npudensbw(dat = x, bws = c(h, .2), bwtype = type, bandwidth.compute = FALSE)
    b <- npcdistbw(xdat = x, ydat = y, bws = c(h, h, .2), bwtype = type,
                   bandwidth.compute = FALSE)
    check <- function(on) {
      options(np.profile.compress = on)
      H <- npudenshat(bws = a, tdat = x, edat = ex, output = "matrix")
      A <- npudenshat(bws = a, tdat = x, edat = ex, output = "apply", y = v)
      B <- npcdisthat(bws = b, txdat = x, tydat = y, exdat = ex, eydat = ey,
                      output = "matrix")
      expect_identical(dim(H), c(length(q), length(i)))
      expect_identical(dim(H), dim(B))
      expect_equal(as.numeric(H %*% v), as.numeric(A), tolerance = 1e-8)
      list(as.numeric(H), as.numeric(A), as.numeric(B))
    }
    before <- check(FALSE)
    after <- check(TRUE)
    expect_equal(after, before, tolerance = 1e-10)
  }
})
