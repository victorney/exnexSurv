testthat::local_edition(3)

expect_error_message <- function(expr, pattern) {
  err <- tryCatch(expr, error = function(e) e)
  testthat::expect_s3_class(err, "error")
  testthat::expect_match(conditionMessage(err), pattern, fixed = TRUE)
}

simulate_surv_data <- function(theta, sigma2, beta = NULL, n_per_group = 60, censor_min = 4, censor_max = 12) {
  groups <- rep(seq_along(theta), each = n_per_group)
  age_std <- rnorm(length(groups), mean = 0, sd = 1)
  mean_log_time <- rep(theta, each = n_per_group)

  if (!is.null(beta)) {
    mean_log_time <- mean_log_time + beta * age_std
  }

  log_time <- rnorm(length(groups), mean = mean_log_time, sd = sqrt(sigma2))
  true_time <- exp(log_time)
  censor_time <- runif(length(groups), min = censor_min, max = censor_max)
  time <- pmin(true_time, censor_time)
  event <- as.integer(true_time <= censor_time)

  out <- data.frame(time = time, event = event, group = factor(groups))
  if (!is.null(beta)) out$age_std <- age_std
  out
}

trial_data <- data.frame(
  time = c(5, 8, 12, 9),
  event = c(1, 0, 1, 1),
  group = factor(c("A", "B", "A", "B")),
  age = c(60, 55, 62, 58)
)

test_that("pooling_surv works with formula and data.frame interfaces", {
  fit_formula <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 6,
    warmup = 2,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  fit_xy <- pooling_surv(
    x = trial_data[c("group", "age")],
    y = Surv(trial_data$time, trial_data$event),
    iter = 6,
    warmup = 2,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  expect_s3_class(fit_formula, "pooling_surv")
  expect_s3_class(fit_formula$blueprint, "default_formula_blueprint")
  expect_s3_class(fit_xy$blueprint, "default_formula_blueprint")
  expect_identical(dim(fit_formula$draws), c(4L, 4L))
  expect_identical(colnames(fit_formula$draws), c("theta_1", "theta_2", "beta_1", "sigma2"))
  expect_true(all(is.finite(as.matrix(fit_formula$draws))))
  expect_true(all(fit_formula$draws$sigma2 > 0))
  expect_identical(fit_formula$draws, fit_xy$draws)
  expect_identical(fit_formula$data$time, trial_data$time)
  expect_identical(fit_formula$data$event, trial_data$event)
  expect_identical(fit_formula$data$group, c(1L, 2L, 1L, 2L))
  expect_identical(fit_formula$data$group_levels, c("A", "B"))
  expect_identical(fit_formula$data$group_col, "group")
  expect_identical(unname(fit_formula$data$X[, 1]), trial_data$age)
  expect_identical(fit_formula$data$cov_names, "age")
  expect_equal(fit_formula$data$n, 4)
  expect_equal(fit_formula$data$n_groups, 2)
  expect_equal(fit_formula$data$n_covariates, 1)
})

test_that("pooling_surv handles models without covariates and single-basket factor", {
  fit <- pooling_surv(
    Surv(time, event) ~ group,
    data = trial_data,
    iter = 6,
    warmup = 2,
    chains = 1,
    seed = 5831,
    verbose = FALSE
  )

  expect_identical(dim(fit$draws), c(4L, 3L))
  expect_identical(colnames(fit$draws), c("theta_1", "theta_2", "sigma2"))
  expect_null(fit$blueprint)
  expect_equal(fit$data$n_covariates, 0)
  expect_identical(fit$data$cov_names, character(0))

  d1 <- data.frame(time = c(2, 4, 6), event = c(1, 1, 0), group = factor("only"))
  fit1 <- pooling_surv(Surv(time, event) ~ group, data = d1, iter = 6, warmup = 2, verbose = FALSE)
  expect_identical(fit1$data$group_levels, "only")
  expect_identical(ncol(fit1$draws), 2L)
})

test_that("pooling_surv handles factor covariates, dot formulas, and factor(group)", {
  d_fac <- data.frame(
    time = c(5, 8, 12, 9, 6, 10),
    event = c(1, 0, 1, 1, 1, 0),
    group = factor(c("Ctrl_A", "Trt_B", "Ctrl_A", "Trt_B", "Ctrl_A", "Trt_B")),
    sex = factor(c("F", "M", "M", "F", "F", "M")),
    age = c(60, 55, 62, 58, 61, 54)
  )

  fit_f <- pooling_surv(Surv(time, event) ~ group + sex + age, data = d_fac,
                        iter = 6, warmup = 2, seed = 1, verbose = FALSE)
  fit_df <- pooling_surv(x = d_fac[, c("group", "sex", "age")],
                         y = Surv(d_fac$time, d_fac$event),
                         iter = 6, warmup = 2, seed = 1, verbose = FALSE)
  fit_dot <- pooling_surv(Surv(time, event) ~ ., data = d_fac,
                          group_col = "group", iter = 6, warmup = 2, seed = 1, verbose = FALSE)

  expect_identical(fit_f$draws, fit_df$draws)
  expect_identical(fit_f$draws, fit_dot$draws)
  expect_identical(fit_f$data$cov_names, c("sexM", "age"))

  fit_fg <- pooling_surv(Surv(time, event) ~ factor(group) + age, data = d_fac,
                         group_col = "group", iter = 6, warmup = 2, seed = 1, verbose = FALSE)
  expect_identical(fit_fg$data$cov_names, "age")

  expect_error_message(
    pooling_surv(~ group + age, data = d_fac, iter = 6, warmup = 2, verbose = FALSE),
    "two-sided"
  )
})

test_that("pooling_surv keeps covariates that only share the group prefix", {
  prefixed_data <- data.frame(
    time = c(5, 8, 12, 9),
    event = c(1, 0, 1, 1),
    group = factor(c("A", "B", "A", "B")),
    group_size = c(10, 11, 12, 13),
    age = c(60, 55, 62, 58)
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + group_size + age,
    data = prefixed_data,
    iter = 6,
    warmup = 2,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  expect_identical(colnames(fit$draws), c("theta_1", "theta_2", "beta_1", "beta_2", "sigma2"))
  expect_identical(colnames(fit$data$X), c("group_size", "age"))
  expect_identical(fit$data$cov_names, c("group_size", "age"))
})

test_that("pooling_surv roughly recovers simulated parameters with and without covariates", {
  set.seed(6841)
  sim_data <- simulate_surv_data(
    theta = c(1.2, 1.7, 2.1),
    sigma2 = 0.20,
    beta = -0.35,
    n_per_group = 60,
    censor_min = 4,
    censor_max = 12
  )

  fit <- pooling_surv(
    Surv(time, event) ~ group + age_std,
    data = sim_data,
    iter = 500,
    warmup = 250,
    chains = 1,
    seed = 6841,
    verbose = FALSE
  )

  draw_means <- colMeans(fit$draws)
  expect_equal(unname(draw_means[c("theta_1", "theta_2", "theta_3")]), c(1.2, 1.7, 2.1), tolerance = 0.35)
  expect_equal(unname(draw_means["beta_1"]), -0.35, tolerance = 0.20)
  expect_equal(unname(draw_means["sigma2"]), 0.20, tolerance = 0.20)

  set.seed(5217)
  sim_nc <- simulate_surv_data(theta = c(1.0, 1.8), sigma2 = 0.25, n_per_group = 70, censor_min = 3.5, censor_max = 10)
  fit_nc <- pooling_surv(Surv(time, event) ~ group, data = sim_nc, iter = 500, warmup = 250, seed = 5217, verbose = FALSE)
  expect_equal(unname(colMeans(fit_nc$draws)[c("theta_1", "theta_2")]), c(1.0, 1.8), tolerance = 0.30)
})

test_that("pooling_surv validates public API edge cases and drops empty factor levels", {
  expect_error_message(
    pooling_surv(Surv(time, event) ~ group, data = trial_data, iter = 4, warmup = 4, verbose = FALSE),
    "`warmup` (4) must be less than `iter` (4)."
  )
  expect_error_message(
    pooling_surv(Surv(time, event) ~ group, data = trial_data, iter = 4, warmup = 2, parallel_chains = "yes", verbose = FALSE),
    "Must be of type 'logical flag'"
  )
  expect_error_message(
    pooling_surv(Surv(time, event) ~ group, data = trial_data, iter = 4, warmup = 2, group_col = "missing", verbose = FALSE),
    "Column 'missing' not found in data."
  )
  expect_error_message(
    pooling_surv(x = trial_data[c("group", "age")], y = trial_data$time, iter = 4, warmup = 2, verbose = FALSE),
    "`y` must be a Surv object, data frame, or matrix."
  )
  expect_error_message(
    pooling_surv(Surv(time, event) ~ group, data = trial_data, iter = 4, warmup = 2, bogus = 1, verbose = FALSE),
    "Unknown argument(s): bogus"
  )

  d_empty <- trial_data
  d_empty$group <- factor(d_empty$group, levels = c("A", "B", "Empty"))
  expect_warning(
    fit_e <- pooling_surv(Surv(time, event) ~ group, data = d_empty, iter = 6, warmup = 2, verbose = FALSE),
    "Dropping empty group level(s): Empty",
    fixed = TRUE
  )
  expect_identical(fit_e$data$group_levels, c("A", "B"))
})

test_that("pooling_surv supports parallel chains and does not alter global RNG state", {
  set.seed(1234)
  before <- .Random.seed
  fit_seq <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 8,
    warmup = 3,
    chains = 2,
    parallel_chains = FALSE,
    seed = 2719,
    verbose = FALSE
  )
  expect_identical(.Random.seed, before)

  fit_parallel <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    iter = 8,
    warmup = 3,
    chains = 2,
    parallel_chains = TRUE,
    seed = 2719,
    verbose = FALSE
  )

  expect_identical(dim(fit_seq$draws), c(10L, 4L))
  expect_identical(fit_seq$draws, fit_parallel$draws)
  expect_identical(fit_seq$data$chain_seeds, fit_parallel$data$chain_seeds)
})

test_that("pooling modes complete, none, and exnex work and warn on unused priors", {
  set.seed(2719)
  d <- simulate_surv_data(theta = c(1.5, 1.7), sigma2 = 0.5, n_per_group = 30)

  fit_c <- pooling_surv(Surv(time, event) ~ group, data = d, pooling = "complete",
                        iter = 60, warmup = 20, seed = 1, verbose = FALSE)
  expect_identical(fit_c$draws$theta_1, fit_c$draws$theta_2)

  expect_warning(
    pooling_surv(Surv(time, event) ~ group, data = d, pooling = "complete",
                 priors = list(p_mix = 0.7, a_tau = 3), iter = 10, warmup = 5, verbose = FALSE),
    'are ignored with pooling = "complete"'
  )
  expect_warning(
    pooling_surv(Surv(time, event) ~ group, data = d, pooling = "none",
                 priors = list(m_mu = 1, p_mix = 0.5), iter = 10, warmup = 5, verbose = FALSE),
    'are ignored with pooling = "none"'
  )
  expect_no_warning(
    pooling_surv(Surv(time, event) ~ group, data = d, pooling = "none",
                 priors = list(m_nex = 1, v_nex = 4), iter = 10, warmup = 5, verbose = FALSE)
  )
})

test_that("keep_latent and exchangeability_probabilities work", {
  d <- simulate_data(n = 15, K = 3, outlier_baskets = 3, resist_delta = -2, seed = 4)
  fit_lat <- pooling_surv(Surv(time, event) ~ group, data = d,
                          iter = 40, warmup = 20, chains = 2,
                          keep_latent = TRUE, seed = 1, verbose = FALSE)
  expect_s3_class(fit_lat$latent, "data.frame")
  expect_identical(nrow(fit_lat$latent), nrow(fit_lat$draws))
  expect_identical(colnames(fit_lat$latent), c("z_1", "z_2", "z_3", "mu", "tau2"))

  ep <- exchangeability_probabilities(fit_lat)
  expect_identical(colnames(ep), c("group", "n", "prob_exchangeable"))
  expect_true(all(ep$prob_exchangeable >= 0 & ep$prob_exchangeable <= 1))
  expect_identical(ep$n, c(15L, 15L, 15L))

  fit_nolat <- pooling_surv(Surv(time, event) ~ group, data = d, iter = 10, warmup = 5, verbose = FALSE)
  expect_error_message(exchangeability_probabilities(fit_nolat), "keep_latent = TRUE")

  expect_warning(
    fit_c <- pooling_surv(Surv(time, event) ~ group, data = d, pooling = "complete",
                          keep_latent = TRUE, iter = 10, warmup = 5, verbose = FALSE),
    "keep_latent only applies"
  )
  expect_null(fit_c$latent)
})

test_that("exnex_surv() alias forces pooling = exnex and rejects other modes", {
  expect_message(
    fit_alias <- exnex_surv(
      Surv(time, event) ~ group + age,
      data = trial_data,
      pooling = "exnex",
      iter = 6,
      warmup = 2,
      chains = 1,
      seed = 2719,
      verbose = FALSE
    ),
    "exnex_surv() is deprecated; use pooling_surv() instead",
    fixed = TRUE
  )

  fit_new <- pooling_surv(
    Surv(time, event) ~ group + age,
    data = trial_data,
    pooling = "exnex",
    iter = 6,
    warmup = 2,
    chains = 1,
    seed = 2719,
    verbose = FALSE
  )

  expect_identical(fit_alias$draws, fit_new$draws)
  expect_error_message(
    exnex_surv(Surv(time, event) ~ group, data = trial_data, pooling = "none"),
    "only supports pooling"
  )
})

test_that("pooling_surv thins draws and stores the interval", {
  fit_full <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                           iter = 30, warmup = 10, thin = 1, chains = 2, seed = 2719, verbose = FALSE)
  fit_thin <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                           iter = 30, warmup = 10, thin = 2, chains = 2, seed = 2719, verbose = FALSE)

  expect_identical(fit_thin$thin, 2L)
  expect_identical(nrow(fit_thin$draws), 20L)
  expect_identical(nrow(fit_full$draws), 40L)

  chain1_full <- fit_full$draws[1:20, , drop = FALSE]
  chain1_thin <- fit_thin$draws[1:10, , drop = FALSE]
  expect_equal(
    unname(as.matrix(chain1_thin)),
    unname(as.matrix(chain1_full[c(1, 3, 5, 7, 9, 11, 13, 15, 17, 19), , drop = FALSE]))
  )
})
