#' @noRd
new_pooling_surv <- function(
  draws,
  data,
  pooling,
  priors,
  resolved_priors = priors,
  iter,
  warmup,
  thin = 1L,
  chains,
  blueprint = NULL,
  latent = NULL
) {
  checkmate::assert_choice(pooling, c("exnex", "complete", "none"))
  checkmate::assert_data_frame(draws, min.rows = 1, min.cols = 1)
  checkmate::assert_list(data, min.len = 1)

  n_per_chain <- ceiling((iter - warmup) / thin)
  expected_rows <- n_per_chain * chains
  if (nrow(draws) != expected_rows) {
    stop(
      "Number of draw rows (", nrow(draws),
      ") does not match the expected (iter - warmup) / thin (",
      expected_rows, ").",
      call. = FALSE
    )
  }

  expected_cols <- data$n_groups + data$n_covariates + 1L
  if (ncol(draws) != expected_cols) {
    stop(
      "Number of columns in draws (", ncol(draws),
      ") does not match expected K + P + 1 = ", expected_cols, ".",
      call. = FALSE
    )
  }

  structure(
    list(
      draws = draws,
      latent = latent,
      data = data,
      pooling = pooling,
      priors = priors,
      resolved_priors = resolved_priors,
      iter = iter,
      warmup = warmup,
      thin = as.integer(thin),
      chains = chains,
      blueprint = blueprint
    ),
    class = "pooling_surv"
  )
}
