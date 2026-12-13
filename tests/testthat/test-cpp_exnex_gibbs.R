testthat::local_edition(3)

expect_error_message <- function(expr, pattern) {
  err <- tryCatch(expr, error = function(e) e)
  testthat::expect_s3_class(err, "error")
  testthat::expect_match(conditionMessage(err), pattern, fixed = TRUE)
}

test_that("cpp_exnex_gibbs returns reproducible draws and diagnostics", {
  set.seed(2719)
  res1 <- exnexSurv:::cpp_exnex_gibbs(
    time = c(5, 8, 12),
    event = c(1, 0, 1),
    group = c(1, 2, 1),
    X = matrix(nrow = 3, ncol = 0),
    priors = list(alpha = 1),
    pooling = "exnex",
    verbose = FALSE,
    iter = 6,
    warmup = 2,
    thin = 1L,
    chains = 1,
    chain_label = ""
  )

  set.seed(2719)
  res2 <- exnexSurv:::cpp_exnex_gibbs(
    time = c(5, 8, 12),
    event = c(1, 0, 1),
    group = c(1, 2, 1),
    X = matrix(nrow = 3, ncol = 0),
    priors = list(alpha = 1),
    pooling = "exnex",
    verbose = FALSE,
    iter = 6,
    warmup = 2,
    thin = 1L,
    chains = 1,
    chain_label = ""
  )

  expect_type(res1, "list")
  expect_identical(
    names(res1),
    c("draws", "latent", "priors", "iter", "warmup", "thin", "chains", "diagnostics")
  )
  expect_null(res1$latent)
  expect_true(is.matrix(res1$draws))
  expect_identical(dim(res1$draws), c(4L, 3L))
  expect_identical(colnames(res1$draws), c("theta_1", "theta_2", "sigma2"))
  expect_true(all(is.finite(res1$draws)))
  expect_true(all(res1$draws[, "sigma2"] > 0))
  expect_identical(res1, res2)
  expect_equal(res1$diagnostics$n_obs, 3)
  expect_equal(res1$diagnostics$n_groups, 2)
  expect_equal(res1$diagnostics$n_covariates, 0)
  expect_equal(res1$diagnostics$n_censored, 1)
  expect_equal(res1$diagnostics$n_observed, 2)
  expect_identical(res1$priors, list(alpha = 1))
})

test_that("cpp_exnex_gibbs validates input edge cases", {
  base_args <- list(
    verbose = FALSE,
    time = c(5, 8, 12),
    event = c(1, 0, 1),
    group = c(1, 2, 1),
    X = matrix(c(60, 55, 62), ncol = 1),
    priors = list(),
    pooling = "exnex",
    iter = 4,
    warmup = 2,
    thin = 1L,
    chains = 1,
    chain_label = ""
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(time = numeric(0)))),
    "time must have positive length."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(time = c(5, Inf, 12)))),
    "All survival times must be positive and finite."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(time = c(5, 0, 12)))),
    "All survival times must be positive and finite."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(iter = 0))),
    "iter must be positive."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(warmup = -1))),
    "warmup must be non-negative."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(warmup = 4))),
    "warmup must be strictly less than iter."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(event = c(1, 0)))),
    "event must have the same length as time."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(event = c(1, 2, 0)))),
    "event must contain only 0/1 values."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(group = c(1, 2)))),
    "group must have the same length as time."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(group = c(1, Inf, 1)))),
    "group must contain finite integer ids."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(group = c(1, 4, 1)))),
    "group ids must be between 1 and n."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(X = matrix(c(60, 55), nrow = 2, ncol = 1)))),
    "X must have the same number of rows as time."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(X = matrix(c(60, NA_real_, 62), ncol = 1)))),
    "X must not contain NA or infinite values."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(group = c(1, 2.5, 1)))),
    "Group must contain integer values only."
  )

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, modifyList(base_args, list(group = c(0, 2, 1)))),
    "All group values must be >= 1."
  )
})

test_that("cpp_exnex_gibbs thins post-warmup draws", {
  args <- list(
    time = c(5, 8, 12),
    event = c(1, 0, 1),
    group = c(1, 2, 1),
    X = matrix(nrow = 3, ncol = 0),
    priors = list(),
    pooling = "exnex",
    verbose = FALSE,
    iter = 10,
    warmup = 4,
    chains = 1,
    chain_label = ""
  )

  set.seed(2719)
  full <- do.call(exnexSurv:::cpp_exnex_gibbs, c(args, list(thin = 1L)))
  set.seed(2719)
  thinned <- do.call(exnexSurv:::cpp_exnex_gibbs, c(args, list(thin = 2L)))

  expect_identical(dim(thinned$draws), c(3L, 3L))
  expect_identical(thinned$draws, full$draws[c(1, 3, 5), , drop = FALSE])
  expect_identical(thinned$thin, 2L)

  expect_error_message(
    do.call(exnexSurv:::cpp_exnex_gibbs, c(args, list(thin = 0L))),
    "thin must be a positive integer"
  )
})

test_that("cpp_exnex_gibbs stores latent draws and handles extreme right-tail censoring", {
  set.seed(42)
  res <- exnexSurv:::cpp_exnex_gibbs(
    time = c(1, 2, 1e6, 3),
    event = c(1, 1, 0, 1),
    group = c(1, 1, 2, 2),
    X = matrix(nrow = 4, ncol = 0),
    priors = list(p_mix = 0.7),
    pooling = "exnex",
    verbose = FALSE,
    iter = 12,
    warmup = 4,
    thin = 2L,
    chains = 1,
    chain_label = "",
    keep_latent = TRUE
  )

  expect_true(is.matrix(res$latent))
  expect_identical(dim(res$latent), c(4L, 4L))
  expect_identical(colnames(res$latent), c("z_1", "z_2", "mu", "tau2"))
  expect_true(all(is.finite(res$latent)))
  expect_true(all(res$latent[, c("z_1", "z_2")] %in% c(0, 1)))
  expect_true(all(res$latent[, "tau2"] > 0))
})
