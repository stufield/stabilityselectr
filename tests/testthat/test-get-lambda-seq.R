
# Setup ----
withr::local_options(list(signal.quiet = TRUE))
xl   <- x
W    <- rep(1, ncol(xl))
yg   <- withr::with_seed(5, rnorm(nrow(xl)))

lam_seq <- function(kernel, y = yg, ..., alpha = 0.8, elastic_alpha = 1,
                    lambda_pad = 20, lambda_min_ratio = 0.1) {
  .get_lambda_seq(x = xl, y = y, kernel = kernel, Pw = 0.5,
                  standardize = TRUE, alpha = alpha, W = W,
                  elastic_alpha = elastic_alpha,
                  lambda_min_ratio = lambda_min_ratio,
                  lambda_pad = lambda_pad)
}

# Testing ----
test_that("`.get_lambda_seq()` is padded at the top and decreasing", {
  for ( k in c("binomial", "lasso") ) {
    lam <- lam_seq(k, y = if ( k == "binomial" ) y else yg)
    expect_length(lam, 120L)                  # the 100 from glmnet plus the pad of 20
    expect_true(all(diff(lam) < 0))           # strictly decreasing
  }
})

test_that("the amount of padding is set via `lambda_pad`", {
  expect_length(lam_seq("lasso", lambda_pad = 5L), 105L)
  expect_length(lam_seq("lasso", lambda_pad = 0L), 100L)
})

test_that("multinomial lambdas are padded", {
  ymult <- withr::with_seed(2, sample(letters[1:3], nrow(xl), replace = TRUE))
  expect_length(lam_seq("multinomial", y = ymult), 120L)
})

test_that("ridge needs `elastic_alpha = 0`", {
  expect_error(
    lam_seq("ridge", elastic_alpha = 1),
    "Invalid `elastic_alpha =` argument for 'ridge' kernels (1)",
    fixed = TRUE
  )
  expect_length(lam_seq("ridge", elastic_alpha = 0), 120L)
})

test_that("PCA lambdas are a log-spaced sequence, not padded", {
  sd_lam <- lam_seq("pca.sd", alpha = 2)
  expect_length(sd_lam, 100L)
  expect_equal(range(sd_lam), c(1, 10))                # max 10, min ratio 0.1
  th_lam <- lam_seq("pca.thresh", alpha = 2)
  expect_length(th_lam, 100L)
  expect_equal(range(th_lam), c(0.05, 0.5))            # max 0.5, min ratio 0.1
  expect_true(all(diff(log(sd_lam)) < 0))              # equal on log scale
  expect_equal(sd(diff(log(sd_lam))), 0, tolerance = 1e-12)
})

test_that("PCA `alpha` must be a whole number of components", {
  for ( k in c("pca.sd", "pca.thresh") ) {
    expect_error(lam_seq(k, alpha = 1.5), "Bad alpha: 1.5", fixed = TRUE)
  }
})

test_that("cox `y` needs the columns `time` and `status`", {
  ybad <- cbind(a = yg, b = yg)
  expect_error(
    lam_seq("cox", y = ybad),
    "`y` response must be named `time` and `status` respectively.",
    fixed = TRUE
  )
  expect_error(lam_seq("cox", y = NULL), "must be named `time` and `status`",
               fixed = TRUE)
})

test_that("cox lambdas are generated from a `Surv` response", {
  xcox <- feature_matrix(log_rfu(simdata))
  ycox <- survival::Surv(simdata$time, simdata$status)
  lam  <- .get_lambda_seq(xcox, ycox, "cox", Pw = 0.5, standardize = TRUE,
                          alpha = 0.8, W = rep(1, ncol(xcox)),
                          elastic_alpha = 1, lambda_min_ratio = 0.1,
                          lambda_pad = 20)
  expect_length(lam, 120L)
  expect_true(all(diff(lam) < 0))
})
