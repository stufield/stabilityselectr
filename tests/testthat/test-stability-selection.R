
# Setup ----
# silence signalling from `signal_done()`
withr::local_options(list(signal.quiet = TRUE))

# Testing ----
# stability_selection ----
test_that("`stability_selection()` generates correct object", {
  expect_s3_class(ss, "stab_sel")
  expect_type(ss, "list")
  expect_true(is.matrix(ss$stabpath_matrix))
  expect_true(is_stabpath_matrix(ss$stabpath_matrix))
  # snapshot the classes
  expect_snapshot( lapply(ss, class) )

  expect_length(ss, 15L)
  expect_equal(ss$alpha, 0.8)
  expect_equal(ss$Pw, 0.5)
  expect_equal(ss$n_iter, 100L)
  expect_true(ss$standardize)
  expect_equal(ss$lambda_min_ratio, 0.1)
  expect_length(ss$lambda, 120L)
  expect_equal(ss$r_seed, 101)
  expect_equal(ss$alpha, 0.8)
  expect_equal(ss$kernel, "binomial")
  expect_false(ss$perm_data)
  expect_null(ss$permpath_list)
  expect_s3_class(ss$permpath_max, "tbl_df")
  expect_equal(dim(ss$permpath_max), 0:1L) # empty tibble; no perm
  expect_named(ss$permpath_max, "Feature")
  expect_false(ss$impute_outliers)
})

# Testing values ----
test_that("`stability_selection()` generates the correct values", {
  expect_equal(sum(ss$lambda), 6.006749)
  expect_equal(sum(ss$perm_lambda), 1.025715784)
  expect_length(ss$perm_lambda, 20L)
  expect_equal(dim(ss$stabpath_matrix), c(ncol(x), length(ss$lambda)))
  expect_equal(rownames(ss$stabpath_matrix),
               paste0("feat_", letters[1:20L]))
  expect_equal(sum(ss$stabpath_matrix), 1202.365)

  # The row sums are multiples of 0.005, several are *exactly* on a
  #  rounding boundary. `fmt_3()` rounds to the 3 decimals, always,
  #  which removes the noise
  expect_snapshot(
    print(
      tibble::enframe(
        fmt_3(rowSums(ss$stabpath_matrix)), "feat", "rowsum"
      ), n = Inf)
  )
})

# Testing outlier imputation ----
test_that("the `stab_select` object is created correctly when imputing outliers", {
  ss1 <- stability_selection(x, y, alpha = 0.8, Pw = 0.5,
                             impute_outliers = TRUE, r_seed = 101)
  expect_s3_class(ss1, "stab_sel")
  expect_equal(dim(ss1$stabpath_matrix), dim(ss$stabpath_matrix))
  expect_true(ss1$impute_outliers)
  expect_equal(sum(ss1$stabpath_matrix), 1202.960)
  expect_equal(
    rownames(ss1$stabpath_matrix), rownames(ss$stabpath_matrix)
  )
})

# S3 summary method ----
test_that("the S3 `summary` method generates correct output", {
  withr::local_options(list(pillar.sigfig = 6L))
  expect_snapshot(
    summary(ss, thresh = 0.49, warn = TRUE)   # thresh < 0.5 warning
  )
  expect_snapshot( summary(ss, thresh = 0.9) )
})

# S3 print method ----
test_that("`stab_sel` S3 print method returns expected known output", {
  # reinstate signalling for the print method
  withr::with_options(
    list(signal.quiet = FALSE),
    expect_snapshot_output(ss)
  )
})

# RNGkind ----
test_that("stability seln restores RNGkind() on exit", {
  rng  <- RNGkind()
  ss1  <- stability_selection(x, y)
  exit <- RNGkind()
  expect_equal(rng, exit)
})

# multi cores ----
test_that("parallel processing generates identical results", {
  ss1 <- stability_selection(x, y, parallel = FALSE, r_seed = 1)
  ss2 <- stability_selection(x, y, parallel = TRUE, r_seed = 1)
  expect_equal(ss1, ss2)
})


# NAs throw errors ----
test_that("`stability_selection()` with NAs throws an error", {
  x[sample(length(x), 50)] <- NA # insert random NAs in data matrix
  expect_error(
    stability_selection(x, y),
    "NAs detected in `x`, this will cause `glmnet()` to fail\nPlease check: ",
    fixed = TRUE
  )
})

# Trips correct errors ----
test_that("`stability_selection()` trips the correct errors if kernel = ridge", {
  expect_error(
    stability_selection(x, y, kernel = "ridge",
                       elastic_alpha = 1L),  # ridge is alpha = 0!
    paste("Invalid `elastic_alpha =` argument for 'ridge' kernels (1).",
          "Please set `elastic_alpha = 0`."), fixed = TRUE
  )
})

test_that("`stability_selection()` trips the correct errors if kernel = pca.thresh", {
  expect_error(
    stability_selection(x, y, kernel = "pca.thresh",
                       alpha = 0.8), # alpha must be PC dim
    "Bad alpha: 0.8\nPlease set to number of principal components to consider\\."
  )
})

test_that("`stability_selection()` trips the correct error for `kernel = pca.sd`", {
  expect_error(
    stability_selection(x, y, kernel = "pca.sd",
                       alpha = 0.8), # alpha must be PC dim
    "Bad alpha: 0.8\nPlease set to number of principal components to consider\\.",
  )
})

# Cox kernel ----
test_that("`stability_selection()` generates expected values for the Cox kernel", {
  xcox   <- feature_matrix(log_rfu(simdata))
  ycox   <- survival::Surv(simdata$time, simdata$status)  # a matrix
  ss_cox <- stability_selection(xcox, ycox, alpha = 0.8, Pw = 0.5,
                                kernel = "cox", r_seed = 101)
  expect_equal(sum(ss_cox$lambda), 13.5338163)
  expect_equal(sum(ss_cox$perm_lambda), 2.31104197)
  expect_length(ss_cox$perm_lambda, 20L)
  expect_equal(dim(ss_cox$stabpath_matrix),
               c(ncol(xcox), length(ss_cox$lambda)))

  # Snapshot: the borderline selections depend on where `glmnet()` stops
  #   iterating; differs between glmnet versions (5.0 vs 5.2).
  #   If a new glmnet changes them, review the diff and accept
  #   the new snapshot. Sums rounded to 3 dp to simplify
  expect_snapshot({
    print(fmt_3(sum(ss_cox$stabpath_matrix)), quote = FALSE)
    print(
      tibble::enframe(
        fmt_3(rowSums(ss_cox$stabpath_matrix)), "feat", "rowsum"
      ), n = Inf)
  })
})

# Input validation ----
test_that("`stability_selection()` requires unique, non-empty column names", {
  x_nn <- x
  colnames(x_nn) <- NULL
  expect_error(stability_selection(x_nn, y, n_iter = 2L),
               "`x` must have column names", fixed = TRUE)
  x_dup <- x
  colnames(x_dup)[2L] <- colnames(x_dup)[1L]
  expect_error(stability_selection(x_dup, y, n_iter = 2L),
               "`x` column names (features) must be unique.", fixed = TRUE)
  colnames(x_dup)[2L] <- ""
  expect_error(stability_selection(x_dup, y, n_iter = 2L),
               "`x` must have column names", fixed = TRUE)
})

test_that("`stability_selection()` requires `y` of matching length", {
  expect_error(stability_selection(x, NULL, n_iter = 2L),
               "`y` is required for this `kernel`.", fixed = TRUE)
  expect_error(
    stability_selection(x, y[-1L], n_iter = 2L),
    "The number of observations in `y` (99) does not match the number of rows",
    fixed = TRUE
  )
})

test_that("`stability_selection()` traps bad `n_iter`, `n_perm`, `alpha`, `Pw`", {
  # `n_iter = 0` used to run 2 iterations (`seq(0)`) and divide by 0
  for ( bad in list(0, -1, 2.5, NA_real_, c(5, 10), "5") ) {
    expect_error(stability_selection(x, y, n_iter = bad),
                 "`n_iter` must be a single whole number >= 1.", fixed = TRUE)
  }
  for ( bad in list(-1, 1.5, NA_real_, c(1, 2)) ) {
    expect_error(stability_selection(x, y, n_iter = 2L, n_perm = bad),
                 "`n_perm` must be a single whole number >= 0.", fixed = TRUE)
  }
  for ( bad in list(0, -0.5, 1.5, NA_real_, c(0.5, 0.6), "a") ) {
    expect_error(stability_selection(x, y, n_iter = 2L, alpha = bad),
                 "`alpha` must be a single number in (0, 1].", fixed = TRUE)
  }
  for ( bad in list(-0.1, 2, c(0.2, 0.5), "a") ) {
    expect_error(stability_selection(x, y, n_iter = 2L, Pw = bad),
                 "`Pw` must be `NA` or a single number in [0, 1].",
                 fixed = TRUE)
  }
})

test_that("`stability_selection()` accepts `Pw = NA` and `alpha = 1`", {
  ss_na <- stability_selection(x, y, n_iter = 5L, Pw = NA, r_seed = 1)
  expect_s3_class(ss_na, "stab_sel")
  expect_true(is.na(ss_na$Pw))
  expect_s3_class(stability_selection(x, y, n_iter = 5L, alpha = 1), "stab_sel")
})

test_that("PCA kernels need no `y` and take a number of PCs as `alpha`", {
  ss_pca <- stability_selection(x, kernel = "pca.sd", alpha = 2, n_iter = 5L)
  expect_s3_class(ss_pca, "stab_sel")
  expect_equal(ss_pca$kernel, "pca.sd")
  expect_length(ss_pca$lambda, 100L)   # PCA lambdas are not padded
  expect_null(ss_pca$beta)             # no `glmnet()` betas for PCA
})

# Names of the user's workspace ----
test_that("objects in the global env never replace the internal variables", {
  # `calc_stability_paths()` used to `attach()` its frame *behind* the global
  #  env, so a user's `p`, `x1`, `y2`, `alpha`, `kernel` ... were used instead
  ref <- stability_selection(x, y, n_iter = 5L, alpha = 0.8, Pw = 0.5,
                             r_seed = 7)
  glob <- globalenv()
  decoys <- list(p = 3L, x1 = matrix(0, 2, 2), x2 = "a", y1 = NULL, y2 = 1,
                 alpha = 0.1, Pw = 0.9, kernel = "lasso",
                 lambda_seq = 1, standardize = NA, W = 1)
  withr::defer(rm(list = names(decoys), envir = glob))
  list2env(decoys, envir = glob)
  decoyed <- stability_selection(x, y, n_iter = 5L, alpha = 0.8, Pw = 0.5,
                                 r_seed = 7)
  expect_equal(decoyed, ref)
})

test_that("`calc_stability_paths()` leaves the search path unchanged", {
  before <- search()
  lam    <- ss$lambda[1:5]
  withr::with_seed(1, calc_stability_paths(x, y, "binomial", lambda_seq = lam,
                                           alpha = 0.8, Pw = 0.5,
                                           standardize = TRUE))
  expect_equal(search(), before)
})

test_that("`calc_stability_paths()` traps unknown kernels and bad ridge input", {
  lam <- ss$lambda[1:5]
  expect_error(
    calc_stability_paths(x, y, "foo", lambda_seq = lam, alpha = 0.8, Pw = 0.5),
    "Could not find appropriate 'kernel'"
  )
  expect_error(
    calc_stability_paths(x, rnorm(nrow(x)), "ridge", lambda_seq = lam,
                         alpha = 0.8, Pw = 0.5, standardize = TRUE),
    "a `beta_threshold = 0` performs no feature selection", fixed = TRUE
  )
})

# Permutations ----
test_that("`stability_selection()` creates the permutation (null) paths", {
  expect_true(ss_perm$perm_data)
  expect_length(ss_perm$permpath_list, 10L)
  expect_named(ss_perm$permpath_list, sprintf("Perm_%03i", 1:10))
  expect_equal(dim(ss_perm$permpath_max), c(20L, 11L))
  expect_true(all(vapply(ss_perm$permpath_list, is_stabpath_matrix, NA)))
})

test_that("permutation works for a `survival::Surv` response and for PCA", {
  # a `Surv` response is a matrix, but not of class "matrix"; it used to
  #   fail with 'subscript out of bounds'
  xcox <- feature_matrix(log_rfu(simdata))
  ycox <- survival::Surv(simdata$time, simdata$status)
  ss_cox <- stability_selection(xcox, ycox, kernel = "cox", n_iter = 3L,
                                n_perm = 2L, alpha = 0.8, Pw = 0.5,
                                r_seed = 1)
  expect_true(ss_cox$perm_data)
  expect_length(ss_cox$permpath_list, 2L)
  # PCA is unsupervised: nothing to permute, but the object is valid
  ss_pca <- stability_selection(x, kernel = "pca.thresh", alpha = 2,
                                n_iter = 3L, n_perm = 2L, r_seed = 1)
  expect_true(ss_pca$perm_data)
})

test_that("a 1-column matrix response keeps its shape when permuted", {
  y1c <- matrix(rnorm(nrow(x)), ncol = 1L)
  ss1 <- stability_selection(x, y1c, kernel = "lasso", n_iter = 3L,
                             n_perm = 2L, r_seed = 1)
  expect_length(ss1$permpath_list, 2L)
})

# Other kernels ----
test_that("`stability_selection()` works for `lasso`, `ridge`, `multinomial`", {
  yc <- rnorm(nrow(x))
  lasso <- stability_selection(x, yc, kernel = "lasso", n_iter = 3L)
  expect_equal(lasso$kernel, "lasso")
  expect_s4_class(lasso$beta, "dgCMatrix")

  ridge <- stability_selection(x, yc, kernel = "ridge", elastic_alpha = 0,
                               beta_threshold = 0.01, n_iter = 3L)
  expect_equal(ridge$kernel, "ridge")

  ymult <- sample(letters[1:3], nrow(x), replace = TRUE)
  mult  <- stability_selection(x, ymult, kernel = "multinomial", n_iter = 3L)
  expect_equal(mult$kernel, "multinomial")
  expect_equal(dim(mult$stabpath_matrix), c(ncol(x), length(mult$lambda)))
})

# Errors in parallel workers ----
test_that("an error inside the parallel iterations is not swallowed", {
  skip_on_os("windows")
  # `ridge` with no `beta_threshold` errors in `calc_stability_paths()`, i.e.
  #  inside the workers. `mclapply()` only warns, then the sum of the
  #  `try-error`s failed with an unhelpful message (or gave a wrong result)
  expect_error(
    suppressWarnings(
      stability_selection(x, rnorm(nrow(x)), kernel = "ridge",
                          elastic_alpha = 0, n_iter = 4L, parallel = TRUE)
    ),
    "Failed in 4 of 4 parallel iterations: In ridge regression",
    fixed = TRUE
  )
  # `system.time()` printed "Timing stopped at: ..." on an error
  out <- capture.output(
    try(suppressWarnings(
      stability_selection(x, rnorm(nrow(x)), kernel = "ridge",
                          elastic_alpha = 0, n_iter = 2L, parallel = TRUE)
    ), silent = TRUE)
  )
  expect_false(any(grepl("Timing stopped", out)))
})
