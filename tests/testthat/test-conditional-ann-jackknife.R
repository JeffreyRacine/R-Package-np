test_that("adaptive deletion follows each remaining donor across ties and target tiles", {
  x <- seq_len(31L) / 8
  y <- ((seq_along(x) * 13L) %% 31L) / 8
  grid <- as.matrix(expand.grid(ix = 1:3, iy = 1:3))
  targets <- c(8L, 2L, 6L, 4L)
  n <- length(x)
  for (cdf in c(FALSE, TRUE)) for (kernel in c("gaussian", "epanechnikov")) {
    plan <- list(x = x, y = y, ox = order(x), oy = order(y),
                 gx = c(.5, 1.75, 3), gy = c(0, 1, 3.5), index = grid,
                 rank = c(7L, 8L), conditioning.kernel = kernel,
                 kernel = "gaussian", cdf = cdf)
    original <- .np_conditional_ann_donors(plan, rep.int(1L, n))
    cached <- .np_conditional_ann_delete_layers(plan, original)
    factor <- .np_conditional_ann_delete_factor(plan, cached, targets)
    literal <- vapply(seq_len(n), function(omit) {
      count <- rep.int(1L, n)
      count[omit] <- 0L
      d <- .np_conditional_ann_donors(plan, count)
      (2 * .np_conditional_ann_layer(plan, d, 1) -
         .np_conditional_ann_layer(plan, d, sqrt(2)))[targets]
    }, numeric(length(targets)))
    expect_equal(factor, -sqrt((n-1)/n) * (literal - rowMeans(literal)),
                 tolerance = 1e-12)
  }
  plan$rank[1L] <- n - 1L
  expect_error(.np_conditional_ann_delete_layers(plan, original), "remaining neighbour count")
})

test_that("conditional jackknife holds neighbour requests fixed after deleting an observation", {
  i <- seq_len(37L)
  d <- data.frame(x = sin(.41*i) + i/177, z = cos(.29*i) - i/111,
                  y = plogis(sin(.33*i) + i/122))
  target <- data.frame(x = as.numeric(quantile(d$x, c(.35,.65))),
                       x2 = as.numeric(quantile(d$z, c(.55,.4))), y = c(.37,.63))
  # Sort the retained distances afresh for every deletion. This also checks
  # which observations change neighbourhood when the largest donor is removed.
  one <- function(rows, scale, counts, adaptive, cdf, bounded) {
    t <- target
    train <- d[rows,,drop=FALSE]
    q <- length(counts)-1L
    radius <- function(v, g, requested) {
      k <- min(requested, length(v)-1L)
      pos <- k + as.integer(adaptive)
      at <- if (adaptive) v else g
      scale * requested/k * vapply(at,function(a) sort(abs(v-a),partial=pos)[pos],0.0)
    }
    weights <- matrix(1,nrow(train),nrow(t))
    for (j in seq_len(q)) {
      v <- train[[j]]
      r <- radius(v,t[[j]],counts[j])
      for (a in seq_len(nrow(t))) {
        h <- if (adaptive) r else r[a]
        weights[,a] <- weights[,a]*dnorm((v-t[[j]][a])/h)/h
      }
    }
    y <- train$y
    r <- radius(y,t$y,counts[q+1L])
    vapply(seq_along(t$y), function(a) {
      h <- if (adaptive) r else r[a]
      dy <- (t$y[a]-y)/h
      if (cdf) {
        val <- pnorm(dy)
        if (bounded) {
          lower <- pnorm(-y/h)
          val <- (val-lower)/(pnorm((1-y)/h)-lower)
        }
      } else {
        val <- dnorm(dy)/h
        if (bounded) {
          owner <- if (adaptive) y else t$y[a]
          val <- val/(pnorm((1-owner)/h)-pnorm(-owner/h))
        }
      }
      weighted.mean(val,weights[,a])
    },0.0)
  }
  old <- options(np.extendednn=TRUE)
  on.exit(options(old),add=TRUE)
  for (bw in c("adaptive_nn","generalized_nn")) for (cdf in c(FALSE,TRUE)) {
    for (q in 1:2) for (axis in seq_len(q+1L)) {
      counts <- if (q==1L) c(8L,11L) else c(8L,13L,11L)
      counts[axis] <- length(i)-1L
      bounded <- q==1L
      pars <- list(xdat=d[seq_len(q)], ydat=d["y"], regtype="lc", bwtype=bw,
                   bws=counts[c(q+1L,seq_len(q))], bandwidth.compute=FALSE)
      if (bounded) pars <- c(pars,list(cykerbound="fixed",cykerlb=0,cykerub=1))
      b <- do.call(if(cdf) npcdistbw else npcdensbw,pars)
      infer <- function() .np_conditional_ann_inference(b,d$x,d$y,target,49L,.05,cdf,
                  gaussian=TRUE,band="pointwise",other.x=if(q==2L) d$z)
      z <- .np_with_seed(172L,infer())
      literal <- function(rows,scale) one(rows,scale,counts,bw=="adaptive_nn",cdf,bounded)
      leave <- vapply(i,function(j) 2*literal(i[-j],1)-literal(i[-j],sqrt(2)),numeric(2))
      expect_equal(unname(z$original),literal(i,1),tolerance=1e-10)
      expect_equal(unname(z$center),2*literal(i,1)-literal(i,sqrt(2)),tolerance=1e-10)
      expect_equal(unname(z$se),sqrt((length(i)-1)/length(i)*rowSums((leave-rowMeans(leave))^2)),
                   tolerance=1e-10)
      if (bounded && axis==1L && cdf) {
        inside <- target
        target$y <- c(0,1)
        edges <- .np_with_seed(172L,infer())
        expect_equal(unname(edges$se),c(0,0))
        expect_equal(unname(edges$bands$pointwise),cbind(c(0,1),c(0,1)))
        target <- inside
      }
      if (q==1L && axis==2L && !cdf) {
        options(np.extendednn=FALSE)
        expect_error(.np_with_seed(172L,infer()),"invalid canonical ANN rank")
        options(np.extendednn=TRUE)
      }
    }
  }
})
