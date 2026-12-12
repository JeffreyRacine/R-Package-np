test_that("group score batches span case draws and balance the round-robin owner", {
  for (B in c(199L, 256L, 399L, 9999L)) {
    n <- 48000L
    ends <- .np_plot_group_batches(n, B)
    expect_equal(tail(ends, 1L), B)
    expect_lte(max(diff(c(0, ends))) * n, 4194304)
    for (slots in c(2L, 4L)) {
      first <- 1L
      load <- numeric(slots)
      ids <- integer()
      for (last in ends) {
        parts <- .np_plot_group_chunks(first, last, slots)
        load <- load + rowSums(matrix(lengths(parts), nrow = slots))
        ids <- c(ids, unlist(parts, use.names = FALSE))
        first <- last + 1
      }
      expect_equal(ids, seq_len(B))
      expect_lte(diff(range(load)), 1)
    }
  }
})
