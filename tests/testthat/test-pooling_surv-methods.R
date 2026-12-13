testthat::local_edition(3)

test_that("summary.pooling_surv returns posterior table and custom quantiles", {
  trial_data <- data.frame(
    time = c(5, 8, 12, 9),
    event = c(1, 0, 1, 1),
    group = factor(c("A", "B", "A", "B")),
    age = c(60, 55, 62, 58)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 8,
    warmup = 3,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  out <- summary(fit)
  expect_s3_class(out, "data.frame")
  base_cols <- c("parameter", "mean", "sd", "q05", "q50", "q95")
  expect_true(all(base_cols %in% colnames(out)))
  if (requireNamespace("posterior", quietly = TRUE)) {
    expect_true(all(c("rhat", "ess_bulk", "ess_tail") %in% colnames(out)))
  }
  expect_identical(out$parameter, colnames(fit$draws))

  out_sub <- summary(fit, probs = c(0.025, 0.975), pars = c("theta_1", "sigma2"))
  expect_identical(out_sub$parameter, c("theta_1", "sigma2"))
  expect_true(all(c("q2.5", "q97.5") %in% colnames(out_sub)))
})

test_that("print.pooling_surv defaults to show_trace = FALSE and runs cleanly", {
  trial_data <- data.frame(
    time = c(5, 8, 12, 9),
    event = c(1, 0, 1, 1),
    group = factor(c("A", "B", "A", "B")),
    age = c(60, 55, 62, 58)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 8,
    warmup = 3,
    chains = 1,
    seed = 3119,
    verbose = FALSE
  )

  expect_no_warning(capture.output(ret <- print(fit)))
  expect_identical(ret, fit)
})

test_that("plot.pooling_surv creates traceplots and restores color scheme", {
  skip_if_not_installed("bayesplot")
  skip_if_not_installed("viridisLite")

  trial_data <- data.frame(
    time = c(5, 8, 12, 9),
    event = c(1, 0, 1, 1),
    group = factor(c("A", "B", "A", "B")),
    age = c(60, 55, 62, 58)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 8,
    warmup = 3,
    chains = 2,
    seed = 1447,
    verbose = FALSE
  )

  scheme_before <- bayesplot::color_scheme_get()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  expect_invisible(plot(fit, parameters = "theta_1", ask = FALSE))
  expect_identical(bayesplot::color_scheme_get(), scheme_before)
})

test_that("convergence_diagnostics returns expected structure", {
  skip_if_not_installed("posterior")

  trial_data <- data.frame(
    time = c(5, 8, 12, 9),
    event = c(1, 0, 1, 1),
    group = factor(c("A", "B", "A", "B")),
    age = c(60, 55, 62, 58)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 30,
    warmup = 10,
    chains = 2,
    seed = 2719,
    verbose = FALSE
  )

  cd <- convergence_diagnostics(fit)
  expect_s3_class(cd, "data.frame")
  expect_identical(colnames(cd), c("parameter", "rhat", "ess_bulk", "ess_tail"))
  expect_identical(cd$parameter, colnames(fit$draws))
  expect_true(all(is.finite(cd$rhat)))

  arr <- exnexSurv:::.draws_array_pooling(fit)
  da <- posterior::as_draws_array(arr)
  expected_rhat <- vapply(dimnames(arr)[[3]], function(v) {
    as.numeric(posterior::rhat(posterior::subset_draws(da, variable = v)))
  }, numeric(1))
  expect_identical(cd$rhat, unname(expected_rhat))
})

test_that("rank_probabilities handles K = 1, K >= 2, and complete pooling", {
  d2 <- data.frame(time = c(5, 8, 12, 9), event = c(1, 0, 1, 1), group = factor(c("A", "B", "A", "B")))
  fit2 <- pooling_surv(Surv(time, event) ~ group, data = d2, iter = 12, warmup = 4, seed = 1, verbose = FALSE)

  rp <- rank_probabilities(fit2)
  expect_identical(colnames(rp), c("group", "rank", "prob"))
  expect_equal(sum(rp$prob[rp$rank == 1]), 1)
  expect_equal(sum(rp$prob[rp$group == "A"]), 1)
  expect_true(all(rp$prob >= 0 & rp$prob <= 1))

  expect_error(rank_probabilities(fit2, function_of = "rmst", tmax = 0), "positive")

  fit1 <- pooling_surv(Surv(time, event) ~ group,
                       data = data.frame(time = c(5, 8), event = c(1, 1), group = factor("Only")),
                       iter = 10, warmup = 4, seed = 1, verbose = FALSE)
  rp1 <- rank_probabilities(fit1)
  expect_identical(rp1, data.frame(group = "Only", rank = 1L, prob = 1))

  fit_c <- pooling_surv(Surv(time, event) ~ group, data = d2, pooling = "complete",
                        iter = 10, warmup = 4, seed = 1, verbose = FALSE)
  expect_warning(rp_c <- rank_probabilities(fit_c), "uniform")
  expect_equal(sum(rp_c$prob[rp_c$rank == 1]), 1)
})

test_that("posterior_predictive_check and shrinkage_plot handle normal and 100%-censored groups", {
  skip_if_not_installed("ggplot2")

  d <- data.frame(
    time = c(5, 8, 12, 9, 4, 7),
    event = c(1, 0, 1, 1, 0, 0),
    group = factor(c("A", "B", "A", "B", "AllCens", "AllCens")),
    age = c(60, 55, 62, 58, 50, 52)
  )

  fit <- pooling_surv(Surv(time, event) ~ group + age, data = d,
                      iter = 20, warmup = 10, chains = 1, seed = 2719, verbose = FALSE)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  pp5 <- posterior_predictive_check(fit, n_replicates = 5, seed = 1)
  expect_named(pp5, c("posterior", "observed"))
  expect_true(all(c("group", "time", "mean", "lwr", "upr") %in% colnames(pp5$posterior)))
  expect_true(all(pp5$posterior$lwr <= pp5$posterior$mean + 1e-12))
  expect_true(all(pp5$posterior$mean <= pp5$posterior$upr + 1e-12))

  pp20 <- posterior_predictive_check(fit, n_replicates = 20, plot = FALSE, seed = 2)
  expect_false(identical(pp5$posterior$lwr, pp20$posterior$lwr))

  expect_message(
    sp <- shrinkage_plot(fit),
    "Kaplan-Meier median not reached for group(s): AllCens",
    fixed = TRUE
  )
  expect_true(all(c("group", "posterior_mean", "posterior_lwr", "posterior_upr", "unpooled") %in% colnames(sp)))
  expect_true(is.na(sp$unpooled[sp$group == "AllCens"]))
})
