test_that("Gaussian fitted-shift selection reserves the grid and draws", {
  b <- list(scale=numeric(825), degree.engine=1L,
            reg.bws=list(ckertype="gaussian", ckerbound="none", type="fixed"))
  grid <- 8*50*8*825
  all <- grid + 8*50*9999
  expect_false(.np_plot_lsq_block_polynomial(b, grid))
  expect_true(.np_plot_lsq_block_polynomial(b, all))
  budget <- all + 24*8*825^2
  expect_false(.np_plot_lsq_block_polynomial(b, all, budget))
  expect_true(.np_plot_lsq_block_polynomial(b, all, budget-1))
  b$degree.engine <- 0L
  expect_true(.np_plot_lsq_block_polynomial(b, all))
  b$reg.bws$ckerbound <- "fixed"
  expect_false(.np_plot_lsq_block_polynomial(b, all))
})
