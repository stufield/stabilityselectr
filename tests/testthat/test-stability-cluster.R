
clust_df <- stability_cluster(progeny_data, k = 3L,
                              n_iter = 250L, r_seed = 1)

test_that("`stability_cluster()` generates the correct object and dimensions", {
  expect_s3_class(clust_df, "tbl_df")
  expect_true(all(dplyr::select(clust_df, -prob_k) <= 1))
  expect_true(all(dplyr::select(clust_df, -prob_k) >= 0))
  expect_true(all(clust_df$prob_k %in% 1:3L))
})

test_that("`stability_cluster()` generates the expected output", {
  withr::local_options(list(pillar.sigfig = 6L))
  expect_snapshot( print(clust_df, n = Inf) )
})

test_that("`stability_cluster()` columns are the `k` clusters, probs sum to 1", {
  expect_named(clust_df, c("k=1", "k=2", "k=3", "prob_k"))
  expect_equal(nrow(clust_df), nrow(progeny_data))
  expect_equal(unname(rowSums(dplyr::select(clust_df, -prob_k))),
               rep(1, nrow(progeny_data)))
  # most probable cluster is the column with the max probability
  expect_equal(clust_df$prob_k,
               unname(apply(dplyr::select(clust_df, -prob_k), 1L, which.max)))
})

test_that("`stability_cluster()` works for a very small number of iterations", {
  # with few iterations a sample is often *never* given some cluster label;
  #  `table()` then dropped that column, and the rows had unequal lengths
  for ( n_iter in c(1L, 2L, 3L) ) {
    out <- stability_cluster(progeny_data, k = 3L, n_iter = n_iter, r_seed = 1)
    expect_equal(dim(out), c(150L, 4L))
    expect_named(out, c("k=1", "k=2", "k=3", "prob_k"))
    expect_equal(unname(rowSums(dplyr::select(out, -prob_k))), rep(1, 150L))
  }
})

test_that("`stability_cluster()` is reproducible and restores the RNG kind", {
  kind <- RNGkind()
  a <- stability_cluster(progeny_data, k = 2L, n_iter = 5L, r_seed = 3)
  b <- stability_cluster(progeny_data, k = 2L, n_iter = 5L, r_seed = 3)
  expect_equal(a, b)
  expect_equal(RNGkind(), kind)
})

test_that("`stability_cluster()` accepts a data frame", {
  df <- as.data.frame(progeny_data)
  expect_equal(
    stability_cluster(df, k = 2L, n_iter = 4L, r_seed = 1),
    stability_cluster(progeny_data, k = 2L, n_iter = 4L, r_seed = 1)
  )
})

test_that("`stability_cluster()` traps bad `k` and `n_iter`", {
  # a bad `k` used to return a nonsense 1-row result (the error in `pam()`
  #  only gave a warning from `mclapply()`)
  msg_k <- "`k` must be a single whole number >= 2."
  expect_error(stability_cluster(progeny_data, n_iter = 2L), msg_k,
               fixed = TRUE)
  for ( bad in list(1L, 0, -2, 2.5, NA_real_, c(2, 3), "3") ) {
    expect_error(stability_cluster(progeny_data, k = bad, n_iter = 2L),
                 msg_k, fixed = TRUE)
  }
  expect_error(stability_cluster(progeny_data, k = 75L, n_iter = 2L),
               "`k` is too large for the number of samples", fixed = TRUE)
  msg_n <- "`n_iter` must be a single whole number >= 1."
  for ( bad in list(0L, -1L, 1.5, NA_real_, "a") ) {
    expect_error(stability_cluster(progeny_data, k = 3L, n_iter = bad),
                 msg_n, fixed = TRUE)
  }
})
