testthat::local_edition(3)

set.seed(101)
sim <- simulate_data(n = 15, beta = c(0.4, -0.2), sigma = 1.0,
                     resist_delta = -0.7, censoring_rate = 0.3, seed = 7)

fit_cov <- pooling_surv(Surv(time, event) ~ group + x1 + x2, data = sim,
                        iter = 200, warmup = 100, chains = 1, seed = 99, verbose = FALSE)

test_that("survival_curves returns all groups without warning and monotone medians within group", {
  expect_no_warning(sc <- survival_curves(fit_cov))
  expect_s3_class(sc, "survival_exnex")
  expect_true(all(c("time", "median", "lower", "upper", "group") %in% colnames(sc)))
  expect_setequal(unique(sc$group), fit_cov$data$group_levels)
  expect_true(all(sc$median >= 0 & sc$median <= 1))
  for (g in unique(sc$group)) {
    expect_true(all(diff(sc$median[sc$group == g]) <= 1e-9))
  }
  expect_identical(attr(sc, "level"), 0.95)
})

test_that("survival_curves orders bounds and handles factor covariates via hardhat", {
  sc <- survival_curves(fit_cov, times = c(0, 1, 2, 5))
  expect_true(all(sc$lower <= sc$median & sc$median <= sc$upper))

  d_fac <- data.frame(
    time = c(2, 4, 6, 3, 5, 7),
    event = c(1, 1, 0, 1, 0, 1),
    group = factor(c("Ctrl", "Ctrl", "Ctrl", "Trt", "Trt", "Trt")),
    sex = factor(c("F", "M", "F", "M", "F", "M"))
  )
  fit_fac <- pooling_surv(Surv(time, event) ~ group + sex, data = d_fac,
                          iter = 20, warmup = 10, seed = 1, verbose = FALSE)
  nd <- data.frame(group = c("Ctrl", "Trt"), sex = c("M", "F"))
  med <- median_survival(fit_fac, newdata = nd)
  expect_identical(med$group, c("Ctrl", "Trt"))
  expect_true(all(is.finite(med$median) & med$median > 0))
  expect_error(median_survival(fit_fac, newdata = data.frame(sex = "F")), "column")
})

test_that("median_survival and exact rmst agree with analytical properties", {
  med <- median_survival(fit_cov)
  expect_true(all(med$lower <= med$median & med$median <= med$upper))
  expect_true(all(is.finite(med$median)))

  r_small <- rmst(fit_cov, tmax = 3)
  r_big <- rmst(fit_cov, tmax = 12)
  expect_true(all(r_big$rmst >= r_small$rmst))
  expect_true(all(r_big$lower <= r_big$rmst & r_big$rmst <= r_big$upper))

  # Closed-form RMST matches numeric integration for a single draw
  eta0 <- 0.5
  sig0 <- 1.1
  tmax0 <- 8
  num <- stats::integrate(function(t) stats::pnorm((log(t) - eta0) / sig0, lower.tail = FALSE),
                          lower = 0, upper = tmax0)$value
  expect_equal(exnexSurv:::.rmst_lognormal(eta0, sig0, tmax0), num, tolerance = 1e-6)
})
