#' Simulate basket-trial log-normal survival data
#'
#' Generates synthetic data from the log-normal AFT model used by
#' \code{exnexSurv}:
#' \deqn{\log T_i = \theta_{g[i]} + X_i^\top\beta + \varepsilon_i,\qquad
#'   \varepsilon_i\sim\mathcal N(0,\sigma^2).}
#'
#' @param n Patients per basket: a scalar (replicated across \code{K} baskets) or
#'   an integer vector of length \code{K}.
#' @param K Number of baskets (default \code{9}).
#' @param beta Numeric vector of covariate effects.
#' @param sigma Residual standard deviation (default \code{1.2}).
#' @param outlier_baskets Optional integer vector of basket indices shifted by
#'   \code{resist_delta} (used when \code{theta} is a scalar).
#' @param resist_delta Additive shift applied to \code{outlier_baskets}
#'   (default \code{-0.8}).
#' @param censoring_rate Target censoring proportion in \code{[0, 0.99]} achieved
#'   by solving for the uniform censoring upper bound. If \code{NULL} or
#'   \code{0} (and \code{censor_upper = NULL}), no censoring is applied.
#' @param censor_upper Optional upper bound for \code{Uniform(0, censor_upper)}
#'   censoring. Overrides \code{censoring_rate} if both are given.
#' @param theta Scalar baseline location for healthy baskets, or a numeric
#'   vector of length \code{K} giving exact basket locations.
#' @param seed Optional integer seed (does not alter the caller's RNG state).
#'
#' @return A \code{data.frame} with columns \code{time}, \code{event},
#'   \code{group} (a factor), and \code{x1}, ... per entry in \code{beta}, with
#'   attributes \code{true_theta}, \code{true_beta}, \code{true_sigma}, and
#'   \code{censor_upper}.
#' @export
simulate_data <- function(
  n = 30,
  K = 9,
  beta = c(0.5, -0.2),
  sigma = 1.2,
  outlier_baskets = NULL,
  resist_delta = -0.8,
  censoring_rate = NULL,
  censor_upper = NULL,
  theta = 0,
  seed = NULL
) {
  checkmate::assert_int(K, lower = 2)
  if (length(n) == 1L) {
    checkmate::assert_int(n, lower = 1)
    sizes <- rep(as.integer(n), K)
  } else if (length(n) == K) {
    checkmate::assert_integerish(n, lower = 1, any.missing = FALSE, len = K)
    sizes <- as.integer(n)
  } else {
    stop(
      "`n` must be a scalar (recycled to all baskets) or a vector of length K = ",
      K, ".",
      call. = FALSE
    )
  }
  checkmate::assert_numeric(beta, any.missing = FALSE, finite = TRUE)
  checkmate::assert_number(sigma, lower = 0, finite = TRUE)
  if (sigma <= 0) stop("`sigma` must be positive.", call. = FALSE)
  checkmate::assert_integerish(outlier_baskets, lower = 1, upper = K, any.missing = FALSE, null.ok = TRUE)
  checkmate::assert_number(resist_delta, finite = TRUE)
  checkmate::assert_number(censoring_rate, lower = 0, upper = 0.99, null.ok = TRUE)
  checkmate::assert_number(censor_upper, lower = 0, finite = TRUE, null.ok = TRUE)
  if (!is.null(censor_upper) && censor_upper <= 0) {
    stop("`censor_upper` must be positive.", call. = FALSE)
  }
  checkmate::assert_numeric(theta, any.missing = FALSE, finite = TRUE)
  if (!length(theta) %in% c(1L, K)) {
    stop("`theta` must be a scalar or a numeric vector of length K = ", K, ".", call. = FALSE)
  }
  checkmate::assert_int(seed, lower = 1, upper = 2147483647, null.ok = TRUE)

  if (!is.null(censor_upper) && !is.null(censoring_rate)) {
    warning("`censoring_rate` is ignored when `censor_upper` is supplied.", call. = FALSE)
  }

  .with_seed(seed, {
    n_total <- sum(sizes)
    group <- rep(seq_len(K), times = sizes)

    if (length(theta) == 1L) {
      true_theta <- theta + stats::rnorm(K, 0, 0.15)
      if (!is.null(outlier_baskets)) {
        true_theta[outlier_baskets] <- true_theta[outlier_baskets] + resist_delta
      }
    } else {
      true_theta <- as.numeric(theta)
    }

    P <- length(beta)
    X <- matrix(stats::rnorm(n_total * P), nrow = n_total, ncol = P)

    eta <- true_theta[group]
    if (P > 0L) {
      eta <- eta + as.numeric(X %*% beta)
    }

    true_time <- exp(stats::rnorm(n_total, mean = eta, sd = sigma))

    u_bound <- censor_upper
    if (is.null(u_bound) && !is.null(censoring_rate) && censoring_rate > 0) {
      target_fn <- function(u) mean(pmin(true_time / u, 1)) - censoring_rate
      lo <- min(true_time) * 1e-6
      hi <- max(true_time) / censoring_rate * 10
      u_bound <- stats::uniroot(target_fn, interval = c(lo, hi))$root
    }

    if (!is.null(u_bound)) {
      censor_time <- stats::runif(n_total, 0, u_bound)
      event <- as.integer(true_time <= censor_time)
      time <- pmin(true_time, censor_time)
    } else {
      event <- rep(1L, n_total)
      time <- true_time
    }

    out <- data.frame(time = time, event = event, group = factor(group))
    if (P > 0L) {
      cov_df <- stats::setNames(as.data.frame(X), paste0("x", seq_len(P)))
      out <- cbind(out, cov_df)
    }

    attr(out, "true_theta") <- true_theta
    attr(out, "true_beta") <- beta
    attr(out, "true_sigma") <- sigma
    attr(out, "censor_upper") <- u_bound
    out
  })
}
