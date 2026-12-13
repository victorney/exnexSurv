testthat::local_edition(3)

test_that("simulate_data returns expected structure, attributes, and leaves RNG intact", {
  set.seed(1)
  before <- .Random.seed
  d <- simulate_data(n = 12, beta = c(0.5, -0.2), sigma = 1.0,
                     outlier_baskets = c(2, 5), resist_delta = -0.8,
                     censoring_rate = 0.3, seed = 5)
  expect_identical(.Random.seed, before)

  expect_s3_class(d, "data.frame")
  expect_true(all(c("time", "event", "group", "x1", "x2") %in% colnames(d)))
  expect_true(all(d$time > 0))
  expect_true(all(d$event %in% c(0, 1)))
  expect_identical(attr(d, "true_beta"), c(0.5, -0.2))
  expect_equal(attr(d, "true_sigma"), 1.0)
  expect_length(attr(d, "true_theta"), 9)
  expect_true(is.numeric(attr(d, "censor_upper")))
})

test_that("simulate_data targets censoring_rate and honors censor_upper alone", {
  d20 <- simulate_data(n = 250, K = 8, censoring_rate = 0.2, seed = 10)
  d60 <- simulate_data(n = 250, K = 8, censoring_rate = 0.6, seed = 10)
  expect_lt(abs(mean(d20$event == 0) - 0.2), 0.07)
  expect_lt(abs(mean(d60$event == 0) - 0.6), 0.07)

  d_cu <- simulate_data(n = 100, K = 4, censoring_rate = NULL, censor_upper = 2.0, seed = 10)
  expect_true(any(d_cu$event == 0))
  expect_equal(attr(d_cu, "censor_upper"), 2.0)

  d_nocens <- simulate_data(n = 50, K = 3, censoring_rate = NULL, seed = 10)
  expect_true(all(d_nocens$event == 1))
})

test_that("simulate_data supports vector theta, resist_delta, and per-basket sizes", {
  th <- c(-1, 0, 1.5, 2)
  d_vec <- simulate_data(n = 10, K = 4, theta = th, seed = 3)
  expect_identical(attr(d_vec, "true_theta"), th)

  d_out <- simulate_data(n = 40, beta = 0.5, sigma = 0.01,
                         outlier_baskets = 3, resist_delta = -1.0, seed = 6)
  tt <- attr(d_out, "true_theta")
  expect_equal(tt[3], mean(tt[-3]) - 1.0, tolerance = 0.4)

  d1 <- simulate_data(seed = 123)
  d2 <- simulate_data(seed = 123)
  expect_identical(d1, d2)

  d_sizes <- simulate_data(n = c(10, 15, 20, 10, 12), K = 5, beta = 0.3, seed = 10)
  expect_equal(nrow(d_sizes), 67)
})

test_that("simulate_data validates inputs", {
  expect_error(simulate_data(n = 0))
  expect_error(simulate_data(sigma = -1), "sigma")
  expect_error(simulate_data(outlier_baskets = 100), "outlier_baskets")
  expect_error(simulate_data(n = c(10, 20), K = 5), "must be a scalar")
  expect_error(simulate_data(theta = c(1, 2), K = 5), "scalar or a numeric vector")
})
