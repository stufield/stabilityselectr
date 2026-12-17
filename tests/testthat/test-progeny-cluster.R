
# Setup ----
# `n_iter =` and `size =` are passed to `progeny_k()` via the '...'
pclust <- progeny_cluster(progeny_data, clust_iter = 2:6L, repeats = 5L,
                          r_seed = 101, n_iter = 10L, size = 6)

# Testing  ----
test_that("the object returned by `progeny_cluster()` is correct", {
  expect_s3_class(pclust, "pclust")
  expect_true(is_pclust(pclust))   # check the helper
  expect_type(pclust, "list")
  expect_named(pclust, c("scores", "mean_scores",
                         "ci95_scores", "random_scores",
                         "mean_random_scores", "D_max",
                         "D_gap", "clust_iter",
                         "repeats", "n_iter",
                         "size", "call"))
  expect_snapshot( lapply(pclust, class) )
})

test_that("the object elements are the numerically expected results", {
  skip_on_os("linux") # stats::kmeans numerically inconsistent across OS
  expect_snapshot( unclass(pclust) )
})

test_that("`progeny_cluster()` can handle data frames as well as matrices", {
  p <- progeny_cluster(data.frame(progeny_data), r_seed = 101,
                       clust_iter = 2:6L, repeats = 5L, n_iter = 10L, size = 6)
  expect_equal(
    discard_it(p, names(p) == "call"),
    discard_it(pclust, names(pclust) == "call")
  )
})

# S3 print method ----
test_that("`pclust` S3 print method returns expected known output", {
  skip_on_os("linux")
  expect_snapshot_output(pclust)
})

# error handling ----
test_that("cluster comparisons is at least 3 ... throw error", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 2:3L),
    "The number of clusters for comparison is too small: 2"
  )
})

test_that("clusters are all > 2 ... throw error", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 1:5L),
    "The number of clusters must be greater than 1."
  )
})

test_that("the `repeats =` argument is >= 1 ..., otherwise throw error", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 2:6L, repeats = 0L),
    paste("The number of repeats can't be zero or negative.",
          "Please use a positive value.")
  )
})

test_that("the `n_iter =` argument is passed via the `...`; throw error", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 2:6L),
    "You must pass an `n_iter =` argument via the `...` to `progeny_cluster()`.",
    fixed = TRUE
  )
})

test_that("the `n_iter =` argument is >= 1 `...`; throw error", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 2:6L, repeats = 5L, n_iter = 0L),
    paste("The number of iterations can't be zero or negative.",
          "Please use a positive value.")
  )
})

test_that("`progeny_k()` trips appropriate errors as expected", {
  expect_error(
    progeny_k(head(progeny_data, 15), k = 2, size = 18, n_iter = 10),
    paste("You are probably progeny sampling with too many samples for",
          "these data ... try a smaller number")
  )
  expect_error(
    progeny_k(head(progeny_data, 10), k = 4, size = 4, n_iter = 10),
    paste("You are probably progeny sampling with too many",
          "samples ... perhaps try `size` < 4"),
  )
})

test_that("`progeny_cluster()` requires a `size =` via the `...`", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = 2:6L, repeats = 2L, n_iter = 5L),
    "You must pass a `size =` argument via the `...` to `progeny_cluster()`.",
    fixed = TRUE
  )
})

test_that("`progeny_cluster()` requires a numeric `clust_iter` without `NA`", {
  expect_error(
    progeny_cluster(progeny_data, clust_iter = c(2, NA, 4), n_iter = 5L,
                    size = 6),
    "`clust_iter` must be numeric with no missing values.", fixed = TRUE
  )
  expect_error(
    progeny_cluster(progeny_data, clust_iter = c("2", "3", "4"), n_iter = 5L,
                    size = 6),
    "`clust_iter` must be numeric", fixed = TRUE
  )
})

test_that("an error inside a repeat (`size` too big) is reported clearly", {
  skip_on_os("windows")
  # `mclapply()` only warns about the failed worker; the error used to
  #  surface later as 'length of dimnames [2] not equal to array extent'
  expect_error(
    suppressWarnings(
      progeny_cluster(progeny_data, clust_iter = 2:4L, repeats = 2L,
                      n_iter = 3L, size = 100)
    ),
    "Failed in 2 of 2 parallel iterations: You are probably progeny sampling",
    fixed = TRUE
  )
})

test_that("`progeny_cluster()` restores the RNG kind and is reproducible", {
  kind <- RNGkind()
  p1 <- progeny_cluster(progeny_data, clust_iter = 2:4L, repeats = 2L,
                        r_seed = 5, n_iter = 3L, size = 6)
  expect_equal(RNGkind(), kind)
  p2 <- progeny_cluster(progeny_data, clust_iter = 2:4L, repeats = 2L,
                        r_seed = 5, n_iter = 3L, size = 6)
  expect_equal(p1$scores, p2$scores)
  expect_equal(p1$random_scores, p2$random_scores)
})

# Internals ----
test_that("`calc_gap_score()` is the mean 2nd difference of the scores", {
  s <- matrix(c(1, 2, 4, 8,
                1, 3, 5, 6), nrow = 2L, byrow = TRUE,
              dimnames = list(NULL, sprintf("k=%i", 2:5)))
  gap <- calc_gap_score(s)
  expect_named(gap, colnames(s))
  # first: s1 - 2 s2 + s3; middle: 2 s_i - s_(i-1) - s_(i+1); last: mirror
  expect_equal(unname(gap[1L]), mean(c(1 - 4 + 4, 1 - 6 + 5)))
  expect_equal(unname(gap[2L]), mean(c(4 - 1 - 4, 6 - 1 - 5)))
  expect_equal(unname(gap[3L]), mean(c(8 - 2 - 8, 10 - 3 - 6)))
  expect_equal(unname(gap[4L]), mean(c(8 - 8 + 2, 6 - 10 + 3)))
})

test_that("`calc_stability()` is `NA` when no sample is mis-clustered", {
  # 2 clusters of 2, probabilities of co-clustering 1 within, 0 between
  pij <- matrix(0, 4L, 4L)
  pij[1:2, 1:2] <- 1
  pij[3:4, 3:4] <- 1
  expect_true(is.na(calc_stability(list(Pij = pij, size = 2, k = 2))))
  # co-clustering between clusters gives a finite, smaller score
  pij[1L, 3L] <- pij[3L, 1L] <- 0.5
  expect_true(is.finite(calc_stability(list(Pij = pij, size = 2, k = 2))))
})
