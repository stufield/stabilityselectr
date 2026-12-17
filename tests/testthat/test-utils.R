
# Setup ----
withr::local_options(list(signal.quiet = TRUE))

# .restore_rng_kind ----
test_that("`.restore_rng_kind()` restores all 3 kinds, as the withr original", {
  withr::defer(RNGkind("default", "default", "default"))
  for ( kind in list(c("Mersenne-Twister", "Inversion", "Rejection"),
                     c("Wichmann-Hill", "Box-Muller", "Rounding"),
                     c("L'Ecuyer-CMRG", "Kinderman-Ramage", "Rejection")) ) {
    # ours, from a different starting kind
    suppressWarnings(RNGkind("Knuth-TAOCP-2002", "Ahrens-Dieter", "Rounding"))
    expect_no_warning(.restore_rng_kind(kind))   # no "Rounding" warning
    expect_equal(RNGkind(), kind)
    ours <- RNGkind()
    # the withr original
    suppressWarnings(RNGkind("Knuth-TAOCP-2002", "Ahrens-Dieter", "Rounding"))
    withr_fn <- getFromNamespace("restore_rng_kind", "withr")
    withr_fn(kind)
    expect_equal(ours, RNGkind())
  }
  expect_null(.restore_rng_kind(RNGkind()))
})
