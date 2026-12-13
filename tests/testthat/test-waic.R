testthat::local_edition(3)

set.seed(202)
sim <- simulate_data(n = 15, beta = c(0.4), sigma = 1.0,
                     censoring_rate = 0.3, seed = 8)

fit_full <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = sim, iter = 200, warmup = 100, chains = 1, seed = 1, verbose = FALSE
)
fit_group_only <- pooling_surv(
  Surv(time, event) ~ group,
  data = sim[, c("time", "event", "group")],
  iter = 200, warmup = 100, chains = 1, seed = 1, verbose = FALSE
)

test_that("compute_waic returns consistent global and pointwise quantities", {
  w <- suppressWarnings(compute_waic(fit_full))
  expect_type(w, "list")
  expect_named(
    w,
    c("waic", "se_waic", "se_elpd_waic", "lpd", "p_waic", "elpd_waic", "pointwise")
  )
  expect_identical(colnames(w$pointwise), c("lpd", "p_waic", "elpd_waic", "waic"))
  expect_identical(nrow(w$pointwise), nrow(sim))
  expect_equal(sum(w$pointwise[, "waic"]), w$waic, tolerance = 1e-10)
  expect_equal(sum(w$pointwise[, "elpd_waic"]), w$elpd_waic, tolerance = 1e-10)
  expect_equal(w$se_elpd_waic, sqrt(nrow(sim) * stats::var(w$pointwise[, "elpd_waic"])), tolerance = 1e-10)
  expect_equal(w$se_waic, 2 * w$se_elpd_waic, tolerance = 1e-10)
})

test_that("compare_waic reports diffs and rejects fits on different data", {
  cmp <- suppressWarnings(compare_waic(group_only = fit_group_only, with_cov = fit_full))
  expect_s3_class(cmp, "data.frame")
  expect_true(all(c("model", "waic", "se_waic", "elpd_waic", "elpd_diff", "se_diff", "p_waic", "lpd") %in% colnames(cmp)))
  expect_true(all(diff(cmp$waic) >= 0))
  expect_equal(cmp$elpd_diff[1], 0)
  expect_equal(cmp$se_diff[1], 0)
  expect_true(cmp$elpd_diff[2] <= 0)

  sim_other <- simulate_data(n = 15, beta = c(0.4), sigma = 1.0, censoring_rate = 0.3, seed = 99)
  fit_other <- pooling_surv(Surv(time, event) ~ group, data = sim_other,
                            iter = 50, warmup = 25, verbose = FALSE)
  expect_error(compare_waic(fit_group_only, fit_other), "same data")
})

test_that("compare_waic requires at least two fits and labels rows cleanly", {
  expect_error(compare_waic(fit_full), "at least two")

  cmp <- suppressWarnings(compare_waic(fit_full, fit_group_only))
  expect_setequal(cmp$model, c("fit_full", "fit_group_only"))

  fits_2 <- list(
    pooling_surv(Surv(time, event) ~ group, data = sim,
                 pooling = "complete", iter = 100, warmup = 50, seed = 1, verbose = FALSE),
    pooling_surv(Surv(time, event) ~ group, data = sim,
                 pooling = "none", iter = 100, warmup = 50, seed = 2, verbose = FALSE)
  )
  cmp2 <- suppressWarnings(compare_waic(fits_2[[1]], fits_2[[2]]))
  expect_setequal(cmp2$model, c("complete", "none"))

  cmp3 <- suppressWarnings(compare_waic(fit_full, fit_full))
  expect_setequal(cmp3$model, c("fit_full_1", "fit_full_2"))
})
