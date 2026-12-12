# Independent case draws are generated in the original order. Balance the
# new score batches across the existing round-robin bootstrap owner.
.np_plot_group_batches <- function(n, B) {
  capacity <- max(1L, floor(4194304 / n))
  batches <- ceiling(B / capacity)
  sizes <- B %/% batches + as.integer(seq_len(batches) <= B %% batches)
  cumsum(sizes)
}

.np_plot_group_chunks <- function(first, last, slots) {
  count <- last - first + 1L
  parts <- min(count, slots * ceiling(count / (64 * slots)))
  keys <- seq_len(parts)
  phase <- (first - 1L) %% slots
  extra <- (keys - 1L - phase) %% parts < count %% parts
  split(seq.int(first, last), rep.int(keys, count %/% parts + extra))
}
