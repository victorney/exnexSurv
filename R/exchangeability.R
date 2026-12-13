#' Posterior exchangeability probabilities for EXNEX fits
#'
#' Computes \eqn{\Pr(Z_j = 1 \mid D)}, the posterior probability that each
#' basket belongs to the exchangeable component rather than its
#' non-exchangeable prior. Requires fitting with \code{pooling = "exnex"} and
#' \code{keep_latent = TRUE}.
#'
#' @param fit A fitted \code{pooling_surv} object with \code{fit$latent} stored.
#'
#' @return A \code{data.frame} with columns \code{group}, \code{n} (sample size
#'   in each basket), and \code{prob_exchangeable}.
#'
#' @examples
#' d <- simulate_data(n = 25, K = 4, outlier_baskets = 4, resist_delta = -2.0,
#'                    censoring_rate = 0.25, seed = 10)
#' fit <- pooling_surv(Surv(time, event) ~ group, data = d,
#'                     iter = 300, warmup = 150, chains = 1,
#'                     keep_latent = TRUE, verbose = FALSE)
#' exchangeability_probabilities(fit)
#' @export
exchangeability_probabilities <- function(fit) {
  checkmate::assert_class(fit, "pooling_surv")
  if (is.null(fit$latent)) {
    stop('Refit with pooling = "exnex" and keep_latent = TRUE.', call. = FALSE)
  }

  levels <- .group_levels(fit)
  K <- length(levels)
  z_cols <- paste0("z_", seq_len(K))

  data.frame(
    group = levels,
    n = tabulate(fit$data$group, nbins = K),
    prob_exchangeable = as.numeric(colMeans(fit$latent[, z_cols, drop = FALSE])),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}
