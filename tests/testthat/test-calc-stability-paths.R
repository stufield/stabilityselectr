
# Setup ----
# stab path tests were created using this RNGkind
# this ensures the default doesn't get switched on remote machines
rng <- RNGkind("Mersenne-Twister")
withr::defer(.restore_rng_kind(rng))

# Testing ----
# L1-logistic ----
test_that("`calc_stability_paths()` generates expected matrix for `binomial`", {
  withr::with_seed(101, {
    tmp_lambda <- glmnet::glmnet(
      x, y, family = "binomial", standardize = TRUE,
      lambda.min.ratio = 0.1,
      penalty.factor = stats::runif(p))$lambda
    path_matrix <- calc_stability_paths(
      x, y, kernel = "binomial",
      lambda_seq = tmp_lambda,
      alpha = 0.8, Pw = 0.5,
      standardize = TRUE
    )
  })
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, length(tmp_lambda)))
  expect_equal(sum(path_matrix), 81)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 1921, "1" = 77, "2" = 2))
  expect_equal(colSums(path_matrix),
               rep(c(0, 1, 2, 3, 5, 6), c(74, 4, 11, 1, 8, 2)))
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0),
               c(1:8, 11:12, 14:16, 19, 20))  # zero seln
  expect_equal(rowSums(path_matrix),
               c(rep(0, 8), 26, 10, 0, 0, 22, 0, 0, 0, 13, 10, 0, 0))
})

# Lasso ----
test_that("`calc_stability_paths()` generates expected matrix for `lasso`", {
  withr::with_seed(1, {
    y <- rnorm(n_samples)
    path_matrix <- calc_stability_paths(
      x, y, kernel = "lasso",
      lambda_seq = seq(0.25, 0.016, length.out = n + p),
      alpha = 0.8, Pw = 0.5,
      elastic_alpha = 1,    # 1 is lasso
      beta_threshold = 0,
      standardize = TRUE
    )
  })
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, n + p))
  expect_equal(sum(path_matrix), 1607)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 1199, "1" = 795, "2" = 406))
  expect_equal(colSums(path_matrix),
    c(3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 6,
      6, 6, 6, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 8, 8, 8, 8, 8, 8,
      8, 9, 9, 9, 9, 10, 10, 10, 10, 10, 10, 11, 11, 12, 12, 13, 13, 13, 13,
      13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 15, 16, 16, 16, 17, 19, 19,
      19, 19, 19, 19, 19, 19, 19, 19, 20, 21, 21, 21, 21, 21, 21, 21, 21, 22,
      22, 22, 23, 24, 25, 25, 25, 26, 26, 26, 29, 29, 31, 31, 31, 31, 33, 34, 34)
  )
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0), integer(0))  # zero seln
  expect_equal(rowSums(path_matrix),
               c(23, 192, 28, 68, 199, 165, 9, 18, 134, 120, 90, 55, 112,
                 60, 55, 100, 70, 99, 3, 7))
})

# Cox ----
test_that("`calc_stability_paths()` generates expected matrix for `cox`", {
  xcox <- feature_matrix(log_rfu(simdata))
  ycox <- survival::Surv(simdata$time, simdata$status)
  mat  <- withr::with_seed(1234,
    calc_stability_paths(
      xcox, ycox, kernel = "cox",
      standardize = TRUE,
      lambda_seq = c(0.01, 0.1),
      elastic_alpha = 1,     # not used
      alpha = 0.8, Pw = 0.5
    )
  )
  expect_true(is.matrix(mat))
  expect_equal(dim(mat), c(40, 2))
  expect_true(all(mat >= 0))   # range in [0,2]
  expect_true(all(mat <= 2))   # range in [0,2]

  # Snapshot:
  #   the counts of borderline features depend on where `glmnet()`
  #   stops iterating, which differs between glmnet 5.0 vs 5.2
  #   If a new glmnet changes them, review the diff and accept
  #   the new snapshot
  expect_snapshot({
    sum(mat)
    c(table(mat))
    colSums(mat)
    rowSums(mat)
  })
})

# Ridge ----
test_that("`calc_stability_paths()` generates expected matrix `ridge`", {
  withr::with_seed(10, {
    y <- rnorm(n_samples)
    path_matrix <- calc_stability_paths(
      x, y, kernel = "ridge",
      lambda_seq = seq(0.25, 0.016, length.out = n + p),
      alpha = 0.8, Pw = 0.5,
      elastic_alpha = 0,   # 0 is ridge
      beta_threshold = 0.1,
      standardize = TRUE
    )
  })
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, n + p))
  expect_equal(sum(path_matrix), 2346)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 621, "1" = 1212, "2" = 567))
  expect_equal(colSums(path_matrix),
               c(18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
                 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
                 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
                 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
                 18, 18, 18, 18, 18, 18, 18, 19, 19, 19, 19, 19, 19, 19, 20,
                 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 21,
                 22, 22, 22, 22, 23, 23, 23, 23, 23, 23, 23, 23, 23, 23, 23,
                 22, 22, 22, 22, 23, 23, 23, 23, 23, 23, 23, 24, 24, 24, 24))
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0), c(5, 6, 18))  # zero seln
  expect_equal(rowSums(path_matrix),
               c(30, 124, 240, 31, 0, 0, 240, 240, 120, 120, 120, 120, 240,
                 146, 38, 166, 120, 0, 120, 131))

  expect_error( # beta must be > 0
    calc_stability_paths(kernel = "ridge", beta_threshold = 0),
    paste("In ridge regression, a `beta_threshold = 0` performs no",
      "feature selection.\nPlease set a value of `beta_threshold > 0`.")
    )
})

# Multinomial ----
test_that("`calc_stability_paths()` generates expected matrix for `multinomial`", {
  withr::with_seed(10, {
    y <- sample(1:2, n_samples, replace = TRUE)
    path_matrix <- calc_stability_paths(
      x, y, kernel = "multinomial",
      lambda_seq = seq(0.25, 0.016, length.out = n + p),
      alpha = 0.8, Pw = 0.5,
      elastic_alpha = 1,     # not used
      standardize = TRUE
    )
  })
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, n + p))
  expect_equal(sum(path_matrix), 754)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 1744, "1" = 558, "2" = 98))
  expect_equal(colSums(path_matrix),
               c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2,
                 2, 2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5,
                 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
                 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 7, 10, 10, 10, 11,
                 12, 12, 12, 12, 12, 12, 13, 13, 15, 15, 16, 16, 17, 18, 18,
                 19, 22, 22, 22, 23, 23, 23, 23, 25, 26, 28))
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0), 19)  # zero seln
  expect_equal(rowSums(path_matrix),
               c(11, 30, 75, 33, 18, 105, 1, 57, 83, 28, 31, 15,
                 58, 10, 94, 16, 13, 73, 0, 3))
})

# PCA thresh ----
test_that("`calc_stability_paths()` generates expected matrix for `pca.thresh`", {
  max_lambda <- 0.5
  lambda_vec <- seq(log(max_lambda), log(max_lambda * 0.1),
                    length.out = 100) |> exp()

  path_matrix <- withr::with_seed(1,
    calc_stability_paths(
      x, kernel = "pca.thresh",
      lambda_seq = lambda_vec,
      alpha = 2, Pw = 0.5,
      beta_threshold = 0,
      elastic_alpha = 1,     # not used
      standardize = TRUE
    )
  )
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, length(lambda_vec)))
  expect_equal(sum(path_matrix), 2736)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 474, "1" = 316, "2" = 1210))
  expect_equal(colSums(path_matrix),
               c(0, 0, 0, 1, 1, 1, 1, 3, 4, 4, 4, 4, 4, 5, 5, 6, 6, 7, 7,
                 7, 8, 10, 14, 17, 19, 19, 21, 21, 21, 22, 25, 25, 26, 27,
                 27, 27, 27, 28, 28, 28, 29, 30, 31, 33, 33, 33, 33, 33, 33,
                 34, 34, 34, 34, 34, 35, 36, 36, 38, 38, 38, 38, 38, 38, 38,
                 38, 38, 38, 38, 38, 38, 38, 38, 38, 39, 39, 39, 39, 39, 39,
                 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39,
                 39, 39, 39, 39, 39, 39))
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0), integer(0))  # zero seln
  expect_equal(rowSums(path_matrix),
               c(135, 178, 142, 153, 133, 116, 115, 155, 185, 77, 156, 137,
                 157, 127, 89, 105, 114, 147, 184, 131))
})

# PCA SD ----
test_that("`calc_stability_paths()` generates expected matrix `pca.sd`", {
  max_lambda <- 10
  lambda_vec <- seq(log(max_lambda), log(max_lambda * 0.1),
                    length.out = 100) |> exp()

  path_matrix <- withr::with_seed(1,
    calc_stability_paths(
      x, y, "pca.sd",
      lambda_seq = lambda_vec,
      alpha = 3, Pw = 0.5,
      beta_threshold = 0,
      elastic_alpha = 1,     # not used
      standardize = TRUE
    )
  )
  expect_true(is.matrix(path_matrix))
  expect_equal(dim(path_matrix), c(n_feat, length(lambda_vec)))
  expect_equal(sum(path_matrix), 614)
  expect_true(all(path_matrix >= 0))  # range in [0,2]
  expect_true(all(path_matrix <= 2))  # range in [0,2]
  expect_equal(c(table(path_matrix)), c("0" = 1542, "1" = 302, "2" = 156))
  expect_equal(colSums(path_matrix),
               c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                 0, 0, 0, 0, 0, 1, 2, 2, 2, 3, 4, 6, 7, 8, 9, 9, 11, 11,
                 11, 12, 12, 13, 13, 15, 16, 18, 19, 20, 22, 22, 22, 23,
                 24, 24, 25, 27, 28, 28, 28, 28, 28, 30, 31))
  # which features are never selected
  expect_equal(which(rowSums(path_matrix) == 0), integer(0))  # zero seln
  expect_equal(rowSums(path_matrix),
               c(34, 51, 9, 33, 40, 2, 2, 20, 46, 32, 24, 13,
                 27, 33, 57, 57, 48, 33, 45, 8))
})

# Cox glmnet failures ----
test_that("`calc_stability_paths()` for `cox` survives a failed `glmnet()` fit", {
  xcox <- feature_matrix(log_rfu(simdata))[, 1:6]
  # all event times are 0, which `glmnet()` rejects (an error) in both halves
  y0  <- cbind(time = 0, status = simdata$status)
  lam <- c(0.1, 0.05, 0.01)
  # the message is `cat()`-ed; the warning gives the number of failures
  out <- capture.output(
    warn <- testthat::capture_warnings(
      mat <- withr::with_seed(1, calc_stability_paths(
        xcox, y0, kernel = "cox", standardize = TRUE, lambda_seq = lam,
        alpha = 0.8, Pw = 0.5
      ))
    )
  )
  expect_match(paste(out, collapse = " "), "`glmnet()` error in", fixed = TRUE)
  expect_identical(warn, "Detected 2 `glmnet()` *cox* errors")
  # a failed fit is "nothing selected", with the *same dims* as a good fit
  expect_equal(dim(mat), c(6L, 3L))
  expect_true(all(mat == 0))
})

test_that("`calc_stability_paths()` for `cox` pads a truncated `glmnet()` path", {
  xcox <- feature_matrix(log_rfu(simdata))[, 1:6]
  # no events: `glmnet()` does not error, it warns and returns a `p x 1`
  #  all-zero path ("solutions for larger lambdas returned"), which could not
  #  be added to the `p x lambda` matrix
  ycens <- cbind(time = simdata$time, status = 0)
  lam   <- c(0.1, 0.05, 0.01)
  warn  <- testthat::capture_warnings(
    mat <- withr::with_seed(1, calc_stability_paths(
      xcox, ycens, kernel = "cox", standardize = TRUE, lambda_seq = lam,
      alpha = 0.8, Pw = 0.5
    ))
  )
  expect_match(warn, "Detected 2 `glmnet()` *cox* errors", fixed = TRUE,
               all = FALSE)
  expect_equal(dim(mat), c(6L, 3L))
  expect_true(all(mat == 0))
})
