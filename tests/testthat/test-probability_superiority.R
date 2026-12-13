testthat::local_edition(3)

set.seed(303)
sim <- simulate_data(n = 20, beta = c(0.5), sigma = 1.1,
                     outlier_baskets = c(2, 8), resist_delta = -1.0,
                     censoring_rate = 0.3, seed = 12)
fit <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = sim, iter = 300, warmup = 150, chains = 1, seed = 2, verbose = FALSE
)

test_that("probability_superiority works with indices and group labels", {
  p <- probability_superiority(fit, a = 1, b = 3, function_of = "median")
  expect_named(p, c("prob", "summary", "groups"))
  expect_true(p$prob >= 0 & p$prob <= 1)

  p12 <- probability_superiority(fit, a = 1, b = 8, function_of = "median")
  p21 <- probability_superiority(fit, a = 8, b = 1, function_of = "median")
  expect_equal(p12$prob, 1 - p21$prob, tolerance = 1e-8)

  gn <- levels(sim$group)
  p_lab <- probability_superiority(fit, a = gn[1], b = gn[2], function_of = "median")
  p_num <- probability_superiority(fit, a = 1, b = 2, function_of = "median")
  expect_equal(p_lab$prob, p_num$prob)
})

test_that("probability_superiority handles K >= 10 without lexicographical mismatch", {
  theta12 <- rep(0, 12)
  theta12[2] <- 3.0
  theta12[10] <- -3.0
  d12 <- simulate_data(n = 25, K = 12, beta = numeric(0), sigma = 0.4,
                       theta = theta12, censoring_rate = 0.1, seed = 11)
  fit12 <- pooling_surv(Surv(time, event) ~ group, data = d12,
                        iter = 400, warmup = 200, chains = 1, seed = 11, verbose = FALSE)

  expect_lt(probability_superiority(fit12, a = "10", b = "2")$prob, 0.05)
  expect_gt(probability_superiority(fit12, a = "2", b = "10")$prob, 0.95)
})

test_that("probability_superiority supports text labels, survival, rmst, and validation", {
  d_txt <- data.frame(
    time = c(2, 3, 2.5, 10, 12, 11),
    event = c(1, 1, 1, 1, 1, 1),
    group = factor(c("Ctrl_A", "Ctrl_A", "Ctrl_A", "Trt_B", "Trt_B", "Trt_B"))
  )
  fit_txt <- pooling_surv(Surv(time, event) ~ group, data = d_txt,
                          iter = 200, warmup = 100, seed = 1, verbose = FALSE)
  p_txt <- probability_superiority(fit_txt, a = "Trt_B", b = "Ctrl_A")
  expect_identical(p_txt$groups, c(a = "Trt_B", b = "Ctrl_A"))
  expect_gt(p_txt$prob, 0.9)

  p_s <- probability_superiority(fit, 1, 2, function_of = "survival", times = 3)
  expect_true(p_s$prob >= 0 & p_s$prob <= 1)
  p_r <- probability_superiority(fit, 1, 2, function_of = "rmst", tmax = 10)
  expect_true(p_r$prob >= 0 & p_r$prob <= 1)

  expect_error(probability_superiority(fit, 1, 1), "different groups")
  expect_error(probability_superiority(fit, 1, 2, function_of = "survival"), "`times` is required")
  expect_error(probability_superiority(fit, 1, 2, function_of = "rmst"), "`tmax` is required")
  expect_error(probability_superiority(fit, 1, 2, function_of = "rmst", tmax = 0), "positive")
})
