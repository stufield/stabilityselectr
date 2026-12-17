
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

test_that("`add_perm = TRUE` copes with FDR breaks that are repeated or unreached", {
  # a narrow `emp_thresh`: breaks share a threshold, or are never reached.
  #  The 5 fixed colours then did not match the lines: 'replacement has 5
  #  rows, data has 3'
  for ( thr in list(seq(1, 0.9, by = -0.01), seq(1, 0.99, by = -0.01)) ) {
    p <- plot(ss_perm, thresh = 0.8, add_perm = TRUE, emp_thresh = thr)
    expect_no_error(suppressWarnings(ggplot2::ggplot_build(p)))
  }
  # a break line is added only if a break is reached, 1 per distinct break
  thr  <- seq(1, 0.99, by = -0.01)
  brk  <- calc_emp_fdr_breaks(ss_perm, thr)$breaks
  n_ok <- sum(!is.na(brk$piThresh) & !duplicated(brk$MeanFPs))
  base <- length(plot(ss_perm, thresh = 0.8)$layers)
  p    <- plot(ss_perm, thresh = 0.8, add_perm = TRUE, emp_thresh = thr)
  expect_equal(length(p$layers), base + (n_ok > 0L))
})

# plot_permuted_data ----
test_that("`plot_permuted_data()` plots 1 of the null permutation paths", {
  p <- plot_permuted_data(ss_perm, 3L, thresh = 0.7)
  expect_s3_class(p, "ggplot")
  d <- plot_data(p)
  expect_equal(nrow(d), nrow(ss_perm$permpath_list[[3L]]) *
                 ncol(ss_perm$permpath_list[[3L]]))
  # x-axis is the permutation lambda sequence, not the full one
  expect_equal(length(unique(d$lambda_norm)), length(ss_perm$perm_lambda))
  expect_equal(range(d$prob), range(ss_perm$permpath_list[[3L]]))
})

test_that("`plot_permuted_data()` checks `x` and `which`", {
  expect_error(plot_permuted_data(1:3, 1L), "`x` must be a `stab_sel` object.",
               fixed = TRUE)
  expect_error(plot_permuted_data(ss, 1L), "`x` must have permuted data",
               fixed = TRUE)
  for ( bad in list(0L, 11L, 1.5, NA, c(1L, 2L), -1L) ) {
    expect_error(plot_permuted_data(ss_perm, bad),
                 "Must choose a single whole number in [1, 10].", fixed = TRUE)
  }
  # not interactive: `which =` is required
  expect_error(plot_permuted_data(ss_perm), "Please pass `which =`",
               fixed = TRUE)
})
