# Each donor uses its own fitted marginal neighbour radius. Deleting a row
# can advance a donor to its next radius only inside its selected window.
.np_udist_dimension_ann_geometry <- function(x, ranks) {
  lapply(seq_along(x), function(j) {
    values <- x[[j]]
    ord <- order(values)
    sorted <- values[ord]
    first <- .np_marginal_nn_radius(sorted, values, ranks[j], start.only=TRUE)
    last <- first + ranks[j] - 1L
    radius <- pmax(abs(values - sorted[first]), abs(values - sorted[last]))
    next.radius <- .np_marginal_nn_radius(sorted, values, ranks[j] + 1L)
    if (any(!is.finite(radius) | radius <= 0 | !is.finite(next.radius) | next.radius < radius))
      stop("joint adaptive-neighbour CDF has a zero or undefined fitted radius", call.=FALSE)
    list(values=values, order=ord, position=order(ord), first=first, last=last,
         radius=radius, next.radius=next.radius, median=median(values))
  })
}

.np_udist_dimension_ann_tile <- function(geometry, grid, cdf) {
  d <- length(geometry)
  n <- length(geometry[[1L]]$values)
  axes <- lapply(seq_len(d), function(j) {
    donor <- geometry[[j]]
    at <- grid[[j]]
    upper <- as.integer(at > donor$median)
    sign <- 1 - 2 * upper
    delta <- outer(at, donor$values, "-") * sign
    z <- sweep(delta, 2L, donor$radius, "/")
    after <- sweep(delta, 2L, donor$next.radius, "/")
    list(upper=upper, main=sign*cdf(z), wide=sign*cdf(z/sqrt(2)),
         fine=sign*cdf(z*sqrt(2)), next.main=sign*cdf(after),
         next.wide=sign*cdf(after/sqrt(2)))
  })
  # Work with minus survival probabilities above each median. Restore the
  # constant only after computing the interval, including its pilot shift.
  product <- function(layer, donor=NULL, mask=0L) {
    residual <- 0
    unit <- 1L
    for (j in seq_len(d)) {
      axis <- axes[[j]]
      changed <- bitwAnd(mask, bitwShiftL(1L, j-1L)) != 0L
      part <- axis[[if (changed) paste0("next.", layer) else layer]]
      if (!is.null(donor)) part <- part[, donor]
      residual <- residual * (axis$upper + part) + unit * part
      unit <- unit * axis$upper
    }
    residual
  }
  main <- product("main")
  weight <- 2*main - product("wide")
  deletion <- rowSums(weight) - weight
  for (i in seq_len(n)) {
    affected <- lapply(geometry, function(g) {
      if (g$next.radius[i] > g$radius[i]) g$order[seq.int(g$first[i], g$last[i])]
    })
    hit <- unique(unlist(affected, use.names=FALSE))
    hit <- hit[hit != i]
    if (!length(hit)) next
    mask <- integer(length(hit))
    for (j in seq_len(d)) {
      g <- geometry[[j]]
      if (g$next.radius[i] > g$radius[i]) {
        position <- g$position[hit]
        changed <- position >= g$first[i] & position <= g$last[i]
        mask <- mask + bitwShiftL(1L, j-1L) * changed
      }
    }
    # One retained donor can change along multiple axes for the same deletion.
    # Replace its whole joint contribution once for each affected group.
    for (group in unique(mask)) {
      members <- hit[mask == group]
      delta <- 2*product("main", i, group) - product("wide", i, group) - weight[,i]
      deletion[,members] <- deletion[,members,drop=FALSE] + delta
    }
  }
  deletion <- deletion/(n-1L)
  count <- vapply(seq_len(nrow(grid)), function(i) {
    sum(Reduce(`&`, lapply(seq_len(d), function(j) geometry[[j]]$values <= grid[[j]][i])))
  }, integer(1L))
  list(first=rowMeans(main), center=rowMeans(weight), pilot=rowMeans(2*product("fine")-main),
       offset=Reduce(`*`, lapply(axes, `[[`, "upper")), count=count,
       factor= -sqrt((n-1)/n) * (deletion - rowMeans(deletion)))
}
