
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

# .calcW ----
test_that("`.calcW()` draws weights, uniform or by probability `Pw`", {
  withr::local_seed(1)
  # Pw = NA -> uniform in [alpha, 1]
  w <- .calcW(1000L, alpha = 0.4, Pw = NA, kernel = "binomial")
  expect_true(all(w >= 0.4 & w <= 1))
  # Pw given -> weights are 1 or `alpha` (binomial); 1/alpha (lasso, ridge)
  w <- .calcW(1000L, alpha = 0.5, Pw = 0.5, kernel = "binomial")
  expect_setequal(w, c(0.5, 1))
  w <- .calcW(1000L, alpha = 0.5, Pw = 0.5, kernel = "lasso")
  expect_setequal(w, c(2, 1))
  # `Pw = NA` for cox uses the probability branch (`Pw` NA never `<` draw)
  w <- .calcW(100L, alpha = 0.5, Pw = NA, kernel = "cox")
  expect_equal(w, rep(1, 100L))
})

# get_cores ----
test_that("`get_cores()` returns 2 when testing and 1 on Windows", {
  withr::local_envvar(c(TESTTHAT = "true", `_R_CHECK_LIMIT_CORES_` = ""))
  expect_equal(get_cores(), 2L)
  withr::local_envvar(c(`_R_CHECK_LIMIT_CORES_` = "TRUE"))
  expect_equal(get_cores(), 2L)
  withr::local_envvar(c(TESTTHAT = "false", `_R_CHECK_LIMIT_CORES_` = ""))
  expect_gte(get_cores(), 1L)
})

# calc_path_auc ----
test_that("`calc_path_auc()` is the trapezoidal AUC of each path", {
  m <- matrix(c(0, 0.5, 1, 1, 1, 1), nrow = 2, byrow = TRUE,
              dimnames = list(c("a", "b"), NULL))
  m <- cbind(m, matrix(0.5, 2L, 8L))   # satisfy the `ncol > 10` check
  lam <- seq(1, 0, length.out = ncol(m))
  auc <- calc_path_auc(m, lam)
  expect_named(auc, c("a", "b"))
  # path `b` is 1 for the first 3, then 0.5; the trapezoids are in `abs(diff)`
  expect_equal(unname(auc[["b"]]),
               sum(abs(diff(lam)) * (head(m[2L, ], -1L) + tail(m[2L, ], -1L)) / 2))
  expect_error(calc_path_auc(matrix(1:4, 2L), 1:2),
               "`x` must be a `stability path matrix`.", fixed = TRUE)
})

# is_stabpath_matrix ----
test_that("`is_stabpath_matrix()` rejects malformed matrices", {
  m <- matrix(0.5, 3L, 11L, dimnames = list(letters[1:3], NULL))
  expect_true(is_stabpath_matrix(m))
  expect_false(is_stabpath_matrix(unname(m)))         # no rownames
  expect_false(is_stabpath_matrix(m[, 1:10]))         # too few columns
  expect_false(is_stabpath_matrix(replace(m, 1L, NA)))
  expect_false(is_stabpath_matrix(replace(m, 1L, 2)))
  expect_false(is_stabpath_matrix(replace(m, 1L, -1)))
  expect_false(is_stabpath_matrix(as.data.frame(m)))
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
