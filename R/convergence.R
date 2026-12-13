#' Convergence diagnostics (R-hat and effective sample size)
#'
#' Computes split rank-normalized R-hat, bulk ESS, and tail ESS for every
#' parameter of a fitted \code{pooling_surv} object using \code{posterior}.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param ... Unused.
#'
#' @return A data frame with columns \code{parameter}, \code{rhat},
#'   \code{ess_bulk}, and \code{ess_tail}. Values are \code{NA} if
#'   \code{posterior} is not installed.
#'
#' @examples
#' trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
#' fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
#'                     iter = 300, warmup = 150, chains = 2, verbose = FALSE)
#' convergence_diagnostics(fit)
#' @export
convergence_diagnostics <- function(fit, ...) {
  checkmate::assert_class(fit, "pooling_surv")

  params <- colnames(fit$draws)
  out <- data.frame(
    parameter = params,
    rhat = NA_real_,
    ess_bulk = NA_real_,
    ess_tail = NA_real_,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  if (!requireNamespace("posterior", quietly = TRUE)) {
    warning(
      "Package 'posterior' is not installed; returning NAs. ",
      "Install it with install.packages('posterior').",
      call. = FALSE
    )
    return(out)
  }

  # Subset each variable individually to avoid multi-variable batch quirks
  arr <- .draws_array_pooling(fit)
  da <- posterior::as_draws_array(arr)
  for (v in seq_along(params)) {
    d_v <- posterior::subset_draws(da, variable = params[v])
    out$rhat[v] <- as.numeric(posterior::rhat(d_v))
    out$ess_bulk[v] <- as.numeric(posterior::ess_bulk(d_v))
    out$ess_tail[v] <- as.numeric(posterior::ess_tail(d_v))
  }
  out
}

#' @noRd
.draws_array_pooling <- function(fit) {
  m <- as.matrix(fit$draws)
  S <- nrow(m) / fit$chains
  if (S != floor(S)) {
    stop("draws rows are not an integer multiple of chains; draws frame is corrupt.", call. = FALSE)
  }
  a <- array(m, dim = c(as.integer(S), fit$chains, ncol(m)))
  dimnames(a) <- list(NULL, NULL, colnames(m))
  a
}

#' @noRd
.convergence_diagnostics_silent <- function(fit) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    return(NULL)
  }
  suppressWarnings(convergence_diagnostics(fit))
}
