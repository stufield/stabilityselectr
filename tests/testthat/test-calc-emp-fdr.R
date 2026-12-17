
# Setup ----
# ss_perm from setup.R
pi_vec <- seq(0.5, 0.9, 0.1)
fdr    <- calc_emp_fdr(ss_perm, thresh_seq = pi_vec)


# Testing ----
# Shapes ----
test_that("`calc_emp_fdr()` returns the correct shape & dimensions", {
  expect_null(dim(fdr))
  expect_type(fdr, "double")
  expect_length(fdr, length(pi_vec))
  expect_named(fdr, c("thresh_0.5", "thresh_0.6",
                      "thresh_0.7", "thresh_0.8", "thresh_0.9"))
})

# Values ----
test_that("`calc_emp_fdr()` returns the correct values", {
  expect_equal(
    fdr,
    c(thresh_0.5 = 20.00, thresh_0.6 = 20.00, thresh_0.7 = 20.0,
      thresh_0.8 = 19.2, thresh_0.9 = 4.80)
  )
})

# Threshold @ 1 value ----
test_that("`calc_emp_fdr()` returns correct values when thresh a double", {
  expect_equal(
    calc_emp_fdr(ss_perm, thresh_seq = 0.85), c("thresh_0.85" = 12.5)
  )
})

# Trips a warning < 5 perms ----
test_that("`calc_emp_fdr()` trips a warning when < 5 permutations", {
  ss2 <- ss_perm
  ss2$permpath_list <- head(ss2$permpath_list, 4L)
  expect_message(
    ssW <- calc_emp_fdr(ss2, thresh_seq = seq(0.1, 0.9, 0.1)),
    "Returning mean of < 5 permutations"
  )
  expect_equal(
    ssW, c(thresh_0.1 = 20, thresh_0.2 = 20, thresh_0.3 = 20,
           thresh_0.4 = 20, thresh_0.5 = 20, thresh_0.6 = 20,
           thresh_0.7 = 20, thresh_0.8 = 19.50, thresh_0.9 = 4.25)
  )
})

# Errors ----
test_that("`calc_emp_fdr()` needs permutation data and a threshold sequence", {
  expect_error(calc_emp_fdr(ss, 0.6), "`x` must be created with `n_perm > 0`.",
               fixed = TRUE)
  expect_error(calc_emp_fdr(1:5, 0.6), "`x` must be a `stab_sel` object.",
               fixed = TRUE)
  expect_error(calc_emp_fdr(ss_perm), "Must pass `thresh_seq =` param",
               fixed = TRUE)
  expect_error(calc_emp_fdr(ss_perm, 1.5),
               "`thresh` must be numeric in [0, 1]", fixed = TRUE)
})

test_that("`calc_emp_fdr()` informs when averaging < 5 permutations", {
  few <- ss_perm
  few$permpath_list <- few$permpath_list[1:3]
  withr::local_options(list(signal.quiet = FALSE))
  expect_message(calc_emp_fdr(few, 0.8), "Returning mean of < 5 permutations")
  expect_no_message(calc_emp_fdr(few, 0.8, warn = FALSE))
  expect_no_message(calc_emp_fdr(ss_perm, 0.8))
})

test_that("`calc_emp_fdr()` handles duplicated thresholds", {
  # ties in the max selection probability give repeated thresholds
  dup <- calc_emp_fdr(ss_perm, c(0.8, 0.8, 0.6))
  expect_length(dup, 3L)
  expect_equal(unname(dup[1L]), unname(dup[2L]))
  expect_equal(unname(dup[3L]), unname(calc_emp_fdr(ss_perm, 0.6)))
})

test_that("the mean false positives never increase with the threshold", {
  fp <- calc_emp_fdr(ss_perm, seq(0.1, 1, by = 0.1))
  expect_false(is.unsorted(rev(unname(fp))))
  expect_equal(unname(fp[length(fp)]), 0)    # nothing selected at 1.0
})
