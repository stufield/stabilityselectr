
# Setup ----
pi_vec <- seq(0.6, 0.9, 0.1)

# Testing ----
# No permutation ----
test_that("`get_stable_features()` without permutation check shape & dims", {
  s_feat <- get_stable_features(ss, 0.55)$thresh_0.55
  expect_s3_class(s_feat, "tbl_df")
  expect_equal(dim(s_feat), c(n_feat, 3L))       # all feats included
  expect_named(s_feat, c("feature", "MaxSelectProb", "FDR_bound"))
  expect_setequal(s_feat$feature, colnames(x))
})

# S3 method ----
test_that("the S3 methods work for `get_stable_features()`", {
  expect_equal(
    get_stable_features(ss, 0.55),
    get_stable_features(ss$stabpath_matrix, 0.55)
  )
  # default method; nothing for integer
  expect_error(
    get_stable_features(1:5L, 0.55),
    "Couldn't find a S3 method for this class object: 'integer'"
  )
})

test_that("`get_stable_features()` returns correct values at thresh = 0.55", {
  s_feat <- get_stable_features(ss, 0.55)$thresh_0.55

  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(s_feat, n = Inf) )
  )

  expect_true(all(s_feat$MaxSelectProb <= 1L))
  expect_true(all(s_feat$MaxSelectProb >= 0L))
  expect_true(all(s_feat$FDR_bound <= 1L))
  expect_true(all(s_feat$FDR_bound >= 0L))
  expect_setequal(colnames(x), s_feat$feature)
})

test_that("`get_stable_features()` returns correct values at thresh <= 0.5", {
  expect_warning(
    s_feat <- get_stable_features(ss, 0.49, warn = TRUE)$thresh_0.49,
    "FDR upper bound not defined for `thresh <= 0.5`"
  )
  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(s_feat, n = Inf) )
  )
})

test_that("`get_stable_features` returns correct values at thresh = 0.90", {
  s_feat <- get_stable_features(ss, 0.9)$thresh_0.9
  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(s_feat, n = Inf) )
  )
  expect_true(all(s_feat$MaxSelectProb <= 1L))
  expect_true(all(s_feat$MaxSelectProb >= 0L))
  expect_true(all(s_feat$FDR_bound <= 1L))
  expect_true(all(s_feat$FDR_bound >= 0L))
  expect_false(all(colnames(x) %in% s_feat$feature))
  expect_true(all(s_feat$feature %in% colnames(x)))
})

# Trips warnings ----
test_that("the `get_stable_features()` trips proper warnings", {
  expect_warning(
    get_stable_features(ss, thresh = 0.49, warn = TRUE),   # thresh < 0.5 warning
    "FDR upper bound not defined for `thresh <= 0.5`"
  )
  expect_warning(
    get_stable_features(ss, thresh = 0.25, warn = TRUE),   # thresh < 0.5 warning
    "FDR upper bound not defined for `thresh <= 0.5`"
  )
  expect_warning(
    get_stable_features(ss, thresh = 0.97, warn = TRUE),   # no stable features
    "No stable features at `thresh = 0.97`"
  )
  expect_warning(
    get_stable_features(ss, thresh = 0.98, warn = TRUE),   # no stable features
    "No stable features at `thresh = 0.98`"
  )
  expect_warning(
    get_stable_features(ss, thresh = 0.99, warn = TRUE),   # no stable features
    "No stable features at `thresh = 0.99`"
  )
})

# Empty when thresh high ----
test_that("`get_stable_features()` returns empty data frame when thresh too high", {
  expect_warning(
    s_feat <- get_stable_features(ss, 0.99, warn = TRUE)$thresh_0.99,
    "No stable features at `thresh = 0.99`"
  )
  expect_equal(dim(s_feat), c(0, 3))
  expect_named(s_feat, c("feature", "MaxSelectProb", "FDR_bound"))
})

# with permutation ----
test_that("`get_stable_features()` with permutation adds `EmpFDR` column", {
  s_feat_perm <- get_stable_features(ss_perm, 0.88)$thresh_0.88

  expect_s3_class(s_feat_perm, "tbl_df")
  expect_false(all(colnames(x) %in% s_feat_perm$feature))

  # un-selected features
  expect_equal(setdiff(colnames(x), s_feat_perm$feature),
               c("feat_b", "feat_c", "feat_f", "feat_h", "feat_i",
                 "feat_k", "feat_l", "feat_n", "feat_o", "feat_p"))

  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(s_feat_perm, n = Inf) )
  )
})


test_that("`get_stable_features()` accepts a vector of thresholds", {
  thresh_feat_tbl <- get_stable_features(ss$stabpath_matrix, thresh = pi_vec)
  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(thresh_feat_tbl) )
  )
})

test_that("`get_stable_features()` trips warning when no stable features found", {
  expect_warning(
    thresh_feat_tbl <- get_stable_features(
      ss$stabpath_matrix, warn = TRUE, thresh = c(0.92, 0.97)),
    "No stable features at `thresh = 0.97`"
  )

  withr::with_options(list(pillar.sigfig = 4L),
    expect_snapshot( print(thresh_feat_tbl) )
  )
})

# Bad `x` ----
test_that("`get_stable_features()` rejects malformed matrices", {
  expect_error(
    get_stable_features(matrix(0.5, 3L, 3L), 0.6),
    "does not appear to be a 'stabpath_matrix'-like object",
    fixed = TRUE
  )
  # matrix with probabilities out of [0, 1]
  bad <- ss$stabpath_matrix
  bad[1L, 1L] <- 1.5
  expect_error(get_stable_features(bad, 0.6), "stabpath_matrix")
  # no rownames (features) is not valid either
  expect_error(get_stable_features(unname(ss$stabpath_matrix), 0.6),
               "stabpath_matrix")
})

# `thresh` ----
test_that("`get_stable_features()` checks `thresh`", {
  msg <- "`thresh` must be numeric in [0, 1] with no missing values."
  for ( bad in list(NA_real_, 1.01, -0.1, c(0.5, NA), "0.5", numeric(0)) ) {
    expect_error(get_stable_features(ss, bad), msg, fixed = TRUE)
    expect_error(get_stable_features(ss$stabpath_matrix, bad), msg,
                 fixed = TRUE)
  }
  # the limits are valid; at 1 nothing is selected
  expect_named(get_stable_features(ss, c(0, 1)), c("thresh_0", "thresh_1"))
  expect_equal(nrow(get_stable_features(ss, 0)$thresh_0), n_feat)
})

# `add_features` ----
test_that("`add_features` forces features into the table below the threshold", {
  s_feat <- get_stable_features(ss, 0.9)$thresh_0.9
  forced <- setdiff(colnames(x), s_feat$feature)[1:2]
  s_add  <- get_stable_features(ss, 0.9, add_features = forced)$thresh_0.9
  expect_equal(nrow(s_add), nrow(s_feat) + 2L)
  expect_true(all(forced %in% s_add$feature))
  # a feature that does not exist is ignored (exact match only)
  s_none <- get_stable_features(ss, 0.9, add_features = "not_a_feature")
  expect_equal(s_none$thresh_0.9, s_feat)
})

# FDR bound ----
test_that("`FDR_bound` is `NA` for `thresh <= 0.5` and ordered otherwise", {
  s_feat <- get_stable_features(ss, c(0.5, 0.75))
  expect_true(all(is.na(s_feat$thresh_0.5$FDR_bound)))
  expect_false(anyNA(s_feat$thresh_0.75$FDR_bound))
  # more features -> larger bound; sorted by decreasing selection probability
  expect_false(is.unsorted(s_feat$thresh_0.75$FDR_bound))
  expect_false(is.unsorted(rev(s_feat$thresh_0.75$MaxSelectProb)))
})

# permutation, no features ----
test_that("`EmpFDR` is absent when nothing is selected, and per `thresh`", {
  empty <- get_stable_features(ss_perm, 1, warn = FALSE)$thresh_1
  expect_equal(nrow(empty), 0L)
  expect_false("EmpFDR" %in% names(empty))
  both <- get_stable_features(ss_perm, c(0.7, 0.8))
  expect_named(both, c("thresh_0.7", "thresh_0.8"))
  expect_true(all(vapply(both, function(.x) "EmpFDR" %in% names(.x), NA)))
})
