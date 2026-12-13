testthat::local_edition(3)

trial_data_local <- data.frame(
  time = c(5, 8, 12, 9),
  event = c(1, 0, 1, 1),
  group = factor(c("A", "B", "A", "B")),
  age = c(60, 55, 62, 58)
)

expect_error_message <- function(expr, pattern) {
  err <- tryCatch(expr, error = function(e) e)
  testthat::expect_s3_class(err, "error")
  testthat::expect_match(conditionMessage(err), pattern, fixed = TRUE)
}

test_that("bridge helpers extract survival vectors from Surv, matrix, and data.frame", {
  surv_obj <- survival::Surv(c(5, 8, 12), c(1, 0, 1))
  outcomes_df <- data.frame(time = c(5, 8, 12), event = c(1, 0, 1))
  outcomes_mat <- cbind(c(5, 8, 12), c(1, 0, 1))

  expect_identical(exnexSurv:::.split_outcome(surv_obj), list(time = c(5, 8, 12), event = c(1, 0, 1)))
  expect_identical(exnexSurv:::.split_outcome(outcomes_df), list(time = c(5, 8, 12), event = c(1, 0, 1)))
  expect_identical(exnexSurv:::.split_outcome(outcomes_mat), list(time = c(5, 8, 12), event = c(1, 0, 1)))
})

test_that("bridge helpers validate malformed and counting-process outcomes", {
  expect_error_message(
    exnexSurv:::.split_outcome(data.frame(time = 1)),
    "Outcome must contain time and event status."
  )

  surv3 <- survival::Surv(c(0, 1, 2), c(5, 8, 12), c(1, 0, 1))
  expect_error_message(
    exnexSurv:::.split_outcome(surv3),
    "Only right-censored outcomes, Surv(time, event), are supported."
  )
})

test_that("new_pooling_surv enforces structural invariants", {
  data <- list(
    time = c(5, 8, 12),
    event = c(1, 0, 1),
    group = c(1L, 2L, 1L),
    group_levels = c("A", "B"),
    group_col = "group",
    X = matrix(c(60, 55, 62), ncol = 1),
    n = 3,
    n_groups = 2,
    n_covariates = 1,
    cov_names = "age"
  )
  draws <- data.frame(
    theta_1 = c(0.1, 0.2),
    theta_2 = c(-0.2, 0.3),
    beta_1 = c(0.01, 0.02),
    sigma2 = c(1.1, 0.9)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data_local,
    priors = list(p_mix = 0.6),
    iter = 4,
    warmup = 2,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  rebuilt <- exnexSurv:::new_pooling_surv(
    draws = draws,
    data = data,
    pooling = "exnex",
    priors = list(p_mix = 0.6),
    iter = 4,
    warmup = 2,
    chains = 1,
    blueprint = fit$blueprint
  )

  expect_s3_class(rebuilt, "pooling_surv")
  expect_identical(rebuilt$draws, draws)
  expect_identical(rebuilt$data$cov_names, "age")

  expect_error_message(
    exnexSurv:::new_pooling_surv(
      draws = draws[1, , drop = FALSE],
      data = data,
      pooling = "exnex",
      priors = list(),
      iter = 4,
      warmup = 2,
      chains = 1,
      blueprint = fit$blueprint
    ),
    "Number of draw rows"
  )

  expect_error_message(
    exnexSurv:::new_pooling_surv(
      draws = draws[, 1:3],
      data = data,
      pooling = "exnex",
      priors = list(),
      iter = 4,
      warmup = 2,
      chains = 1,
      blueprint = fit$blueprint
    ),
    "Number of columns in draws"
  )
})

test_that("public wrappers reject invalid structural inputs", {
  expect_error_message(
    pooling_surv(
      Surv(time, event) ~ group,
      data = transform(trial_data_local, time = c(5, -8, 12, 9)),
      iter = 4,
      warmup = 2,
      verbose = FALSE
    ),
    "All survival times must be positive."
  )

  expect_error_message(
    pooling_surv(
      x = trial_data_local[c("group", "age")],
      y = cbind(trial_data_local$time, c(1, 0, 2, 1)),
      iter = 4,
      warmup = 2,
      verbose = FALSE
    ),
    "Event status must be 0 (censored) or 1 (observed)."
  )

  expect_error_message(
    pooling_surv(
      x = trial_data_local[c("group", "age")],
      y = Surv(trial_data_local$time, trial_data_local$event),
      iter = 4,
      warmup = 2,
      group_col = "missing",
      verbose = FALSE
    ),
    "Column 'missing' not found in predictors."
  )
})
