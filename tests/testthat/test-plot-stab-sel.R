
# Setup ----
withr::local_options(list(signal.quiet = TRUE))

# the plotted data, one row per feature x lambda
plot_data <- function(p) p$data

# S3 summary ----
test_that("`summary()` requires a `thresh` and adds the path `AUC`", {
  expect_error(summary(ss), "Must pass a stability threshold", fixed = TRUE)
  smry <- summary(ss, thresh = 0.7)
  expect_s3_class(smry, "tbl_df")
  expect_named(smry, c("feature", "MaxSelectProb", "AUC", "FDR_bound"))
  expect_true(all(smry$AUC >= 0))
  # `AUC` of a path is bounded by the path max, as lambda_norm is in [0, 1]
  expect_true(all(smry$AUC <= smry$MaxSelectProb))
})

test_that("`summary()` returns a 0-row table if nothing is stable", {
  smry <- summary(ss, thresh = 1)
  expect_equal(nrow(smry), 0L)
  expect_true("feature" %in% names(smry))
})

test_that("`summary()` can force features in with `add_features`", {
  forced <- "feat_a"
  smry <- summary(ss, thresh = 0.99, add_features = forced)
  expect_equal(smry$feature, forced)
  expect_false(is.na(smry$AUC))
})

# plot.stab_sel ----
test_that("`plot.stab_sel()` returns a ggplot with all features and paths", {
  p <- plot(ss, thresh = 0.8)
  expect_s3_class(p, "ggplot")
  d <- plot_data(p)
  expect_equal(nrow(d), nrow(ss$stabpath_matrix) * ncol(ss$stabpath_matrix))
  expect_setequal(unique(d$feature), rownames(ss$stabpath_matrix))
  expect_equal(range(d$lambda_norm), c(min(ss$lambda), max(ss$lambda)) /
                 max(ss$lambda))
  expect_equal(range(d$prob), range(ss$stabpath_matrix))
  # the long format matches the matrix cell-by-cell
  chk <- d[d$feature == "feat_c", ]
  chk <- chk[order(chk$lambda_norm, decreasing = TRUE), ]
  expect_equal(chk$prob, unname(ss$stabpath_matrix["feat_c", ]))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("only features at/above `thresh` are labelled with their AUC", {
  thresh <- 0.9
  p      <- plot(ss, thresh = thresh)
  smry   <- summary(ss, thresh = thresh)
  d      <- plot_data(p)
  labs   <- levels(d$label)
  expect_equal(sum(grepl("^Unselected", labs)), 1L)
  expect_true("Unselected (NA)" %in% labs)
  expect_equal(length(labs) - 1L, nrow(smry))
  # labels are `name (AUC)`, sorted by decreasing AUC
  expect_equal(
    labs[-length(labs)],
    sprintf("%s (%0.2f)", smry$feature[order(-smry$AUC)], sort(smry$AUC,
                                                              decreasing = TRUE))
  )
  # unselected features are all in the 'Unselected' level
  expect_true(all(d$label[!d$feature %in% smry$feature] == "Unselected (NA)"))
})

test_that("`sort_by_AUC = FALSE` keeps the order by max selection probability", {
  d <- plot_data(plot(ss, thresh = 0.9, sort_by_AUC = FALSE))
  smry <- summary(ss, thresh = 0.9)
  labs <- head(levels(d$label), -1L)
  expect_equal(labs, sprintf("%s (%0.2f)", smry$feature, smry$AUC))
})

test_that("`custom_labels` are labelled whatever their selection probability", {
  p <- plot(ss, thresh = 0.99, custom_labels = c("feat_a", "feat_b"))
  labs <- levels(plot_data(p)$label)
  expect_equal(sum(grepl("^feat_[ab] ", labs)), 2L)
  # features that are not in the data are silently dropped
  p2 <- plot(ss, thresh = 0.99, custom_labels = c("feat_a", "nope"))
  expect_equal(sum(grepl("^feat_", levels(plot_data(p2)$label))), 1L)
})

test_that("`plot.stab_sel()` warns and still plots if nothing is stable", {
  expect_warning(
    p <- plot(ss, thresh = 1),
    "No stable features at `thresh = 1`", fixed = TRUE
  )
  expect_s3_class(p, "ggplot")
  expect_equal(levels(plot_data(p)$label), "Unselected (NA)")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("default title shows the `alpha` and `Pw`; `main` overrides it", {
  p <- plot(ss, thresh = 0.8)
  expect_match(paste(deparse(ggplot2::get_labs(p)$title), collapse = ""),
               "0.8")
  p2 <- plot(ss, thresh = 0.8, main = "My title")
  expect_equal(ggplot2::get_labs(p2)$title, "My title")
})

test_that("line colours recycle `ln_cols` over the selected features", {
  p <- plot(ss, thresh = 0.6, ln_cols = c("red", "blue"))
  sc <- p$scales$get_scales("colour")
  cols <- sc$palette(1)  # named vector of the manual values
  expect_true(all(unname(cols) %in% c("red", "blue", "grey80")))
})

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

# add_perm ----
test_that("`add_perm = TRUE` needs permuted data", {
  expect_warning(
    p <- plot(ss, thresh = 0.8, add_perm = TRUE),
    "No permutation data present in `stab_sel` object", fixed = TRUE
  )
  expect_s3_class(p, "ggplot")
})

test_that("`add_perm = TRUE` adds the empirical FPs cutoff lines", {
  p0 <- plot(ss_perm, thresh = 0.8)
  p1 <- plot(ss_perm, thresh = 0.8, add_perm = TRUE)
  expect_equal(length(p1$layers), length(p0$layers) + 1L)
  expect_no_error(suppressWarnings(ggplot2::ggplot_build(p1)))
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

# plot_emp_fdr ----
test_that("`plot_emp_fdr()` plots the mean FPs vs the number selected", {
  p <- plot_emp_fdr(ss_perm)
  expect_s3_class(p, "ggplot")
  expect_equal(ggplot2::get_labs(p)$y,
               "Mean FPs over 10 permuted (null) datasets")
  fdr <- calc_emp_fdr_breaks(ss_perm)
  expect_equal(p$data, fdr$fdr_data)
  expect_no_error(suppressWarnings(ggplot2::ggplot_build(p)))
  # arguments are passed on to `calc_emp_fdr_breaks()`
  p2 <- plot_emp_fdr(ss_perm, thresh_seq = seq(0.9, 0.5, by = -0.1))
  expect_equal(nrow(p2$data), 5L)
})

test_that("`plot_emp_fdr()` needs permuted data", {
  expect_error(plot_emp_fdr(ss), "`x` must be created with `n_perm > 0`.",
               fixed = TRUE)
  expect_error(plot_emp_fdr(1:3), "`x` must be a `stab_sel` object.",
               fixed = TRUE)
})
