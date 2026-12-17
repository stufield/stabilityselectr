
# Setup ----
withr::local_options(list(signal.quiet = TRUE))

# .is_num1 ----
test_that("`.is_num1()` checks a single number within bounds", {
  expect_true(.is_num1(1))
  expect_true(.is_num1(0.5, lo = 0, hi = 1))
  expect_true(.is_num1(1, lo = 0, hi = 1))          # bounds are inclusive
  expect_false(.is_num1(1.1, lo = 0, hi = 1))
  expect_false(.is_num1(-0.1, lo = 0, hi = 1))
  expect_false(.is_num1(NA_real_))
  expect_false(.is_num1(NULL))
  expect_false(.is_num1("1"))
  expect_false(.is_num1(1:2))
  expect_true(.is_num1(3, whole = TRUE))
  expect_false(.is_num1(2.5, whole = TRUE))
})

# .mclapply_stop ----
test_that("`.mclapply_stop()` returns the list of results when all succeed", {
  skip_on_os("windows")
  expect_equal(.mclapply_stop(1:4, function(i) i^2, 2L), as.list((1:4)^2))
  expect_equal(.mclapply_stop(1:4, function(i) i^2, 1L), as.list((1:4)^2))
})

test_that("`.mclapply_stop()` re-throws a worker error", {
  skip_on_os("windows")
  boom <- function(i) if ( i == 2L ) stop("boom ", i) else i
  # `mclapply()` only warns about the failed worker
  expect_error(
    suppressWarnings(.mclapply_stop(1:3, boom, 2L)),
    "Failed in 1 of 3 parallel iterations: boom 2"
  )
})

test_that("`.mclapply_stop()` stops if a worker returns no result", {
  skip_on_os("windows")
  expect_error(
    suppressWarnings(.mclapply_stop(1:2, function(i) NULL, 2L)),
    "Failed in 2 of 2 parallel iterations: the worker process died"
  )
})

# .check_perm ----
test_that("`.check_perm()` traps objects without permutations", {
  expect_error(.check_perm(1:3), "`x` must be a `stab_sel` object.",
               fixed = TRUE)
  expect_error(.check_perm(ss), "`x` must be created with `n_perm > 0`.",
               fixed = TRUE)
  expect_error(
    .check_perm(modifyList(ss_perm, list(permpath_list = NULL))),
    "`x` is missing permuted (null) data.", fixed = TRUE
  )
  expect_no_error(.check_perm(ss_perm))
})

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
