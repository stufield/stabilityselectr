
# Setup ----
skip_if_not_installed("patchwork")
withr::local_pdf(tempfile(fileext = ".pdf"))   # no `Rplots.pdf` on disk
withr::local_options(list(signal.quiet = TRUE))
# default `clust_iter = 2:10` crosses k = 10 (2 digits)
pc <- progeny_cluster(progeny_data, clust_iter = 2:10L, repeats = 3L,
                      r_seed = 101, n_iter = 3L, size = 4)

# Testing ----
test_that("`plot.pclust()` returns 2 patchwork panels", {
  p <- plot(pc)
  expect_s3_class(p, "patchwork")
  expect_length(p$patches$plots, 1L)       # `p1` + (this is `p2`)
  # `ggplot_build()` of a patchwork builds only the last panel; build both,
  #  and the combined grob, as the aesthetics of each layer are evaluated
  expect_no_error(ggplot2::ggplot_build(p$patches$plots[[1L]]))
  expect_no_error(ggplot2::ggplot_build(p))
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("the clusters are in the order of `k`, not alphabetical", {
  p1 <- plot(pc)$patches$plots[[1L]]
  p2 <- plot(pc)
  # alphabetically "k=10" would sort before "k=2"
  expect_equal(levels(p1$data$cluster), sprintf("k=%i", 2:10))
  expect_equal(levels(p2$data$cluster), sprintf("k=%i", 2:10))
})

test_that("the stability score panel plots progeny and null scores", {
  d <- plot(pc)$patches$plots[[1L]]$data
  expect_equal(levels(d$type), c("progeny_score", "null_score"))
  expect_equal(d$score[d$type == "progeny_score"], unname(pc$mean_scores))
  expect_equal(d$score[d$type == "null_score"], unname(pc$mean_random_scores))
})

test_that("the CI95 error bars are drawn for the progeny scores only", {
  # the CI95 is of the progeny scores; it used to be drawn on the null too
  p1 <- plot(pc)$patches$plots[[1L]]
  bars <- Filter(function(.l) inherits(.l$geom, "GeomErrorbar"), p1$layers)
  expect_length(bars, 1L)
  d <- bars[[1L]]$data
  expect_equal(nrow(d), length(pc$clust_iter))
  expect_true(all(d$type == "progeny_score"))
  expect_equal(unname(d$`2.5%`), unname(pc$ci95_scores["2.5%", ]))
  expect_equal(unname(d$`97.5%`), unname(pc$ci95_scores["97.5%", ]))
})

test_that("the difference panel plots the distance and the gap scores", {
  d <- plot(pc)$data
  expect_setequal(d$type, c("max_dist", "gap_dist"))
  expect_equal(d$score[d$type == "max_dist"], unname(pc$D_max))
  expect_equal(d$score[d$type == "gap_dist"], unname(pc$D_gap))
})
