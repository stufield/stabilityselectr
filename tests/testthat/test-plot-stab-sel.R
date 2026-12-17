
# Setup ----
withr::local_options(list(signal.quiet = TRUE))

# the plotted data, one row per feature x lambda
plot_data <- function(p) p$data

# legend columns ----
test_that("the legend has 1 column up to 12 features, then 2, 3 and 4", {
  # build `stab_sel`-like objects with `n` features all above threshold
  n_cols <- function(n) {
    obj <- ss
    m <- matrix(0.9, n, 15L,
                dimnames = list(sprintf("f%02i", seq_len(n)), NULL))
    obj$stabpath_matrix <- m
    obj$lambda <- seq(1, 0.1, length.out = 15L)
    p <- plot(obj, thresh = 0.6)
    p$guides$guides$colour$params$ncol
  }
  skip_if(is.null(n_cols(5L)), "ggplot2 guide internals changed")
  expect_equal(n_cols(5L), 1L)
  expect_equal(n_cols(12L), 1L)
  expect_equal(n_cols(13L), 2L)
  expect_equal(n_cols(24L), 2L)   # was 1: `L > 12 & L < 24`
  expect_equal(n_cols(25L), 3L)
  expect_equal(n_cols(36L), 3L)   # was 1: `L > 24 & L < 36`
  expect_equal(n_cols(37L), 4L)
})
