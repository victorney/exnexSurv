#' Pointwise log-likelihood and WAIC from a pooling_surv fit
#'
#' Computes the Watanabe-Akaike Information Criterion (WAIC) for a fitted
#' \code{pooling_surv} model from posterior draws of the pointwise
#' log-likelihood \eqn{\log p(y_i \mid \theta^{(s)})}.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param ... Unused.
#'
#' @return A named list with elements \code{waic}, \code{se_waic},
#'   \code{se_elpd_waic}, \code{lpd}, \code{p_waic}, \code{elpd_waic}, and
#'   \code{pointwise} (an \code{n} by 4 matrix with columns \code{lpd},
#'   \code{p_waic}, \code{elpd_waic}, \code{waic}).
#' @export
compute_waic <- function(fit, ...) {
  checkmate::assert_class(fit, "pooling_surv")

  draws <- fit$draws
  data <- fit$data
  K <- data$n_groups
  P <- data$n_covariates

  theta_matrix <- as.matrix(draws[, paste0("theta_", seq_len(K)), drop = FALSE])
  sigma <- sqrt(draws$sigma2)
  n_draws <- nrow(draws)

  time <- data$time
  event <- data$event
  group <- data$group
  X <- data$X
  n <- data$n

  log_time <- log(time)
  eta <- t(theta_matrix[, group, drop = FALSE])
  if (P > 0L) {
    beta_matrix <- as.matrix(draws[, paste0("beta_", seq_len(P)), drop = FALSE])
    eta <- eta + tcrossprod(X, beta_matrix)
  }

  z <- sweep(log_time - eta, 2L, sigma, "/")
  logpd <- matrix(NA_real_, nrow = n, ncol = n_draws)
  obs_idx <- event == 1
  if (any(obs_idx)) {
    logpd[obs_idx, ] <- sweep(
      stats::dnorm(z[obs_idx, , drop = FALSE], log = TRUE),
      2L, log(sigma), "-"
    ) - log_time[obs_idx]
  }
  if (any(!obs_idx)) {
    logpd[!obs_idx, ] <- stats::pnorm(
      z[!obs_idx, , drop = FALSE],
      lower.tail = FALSE,
      log.p = TRUE
    )
  }

  lpd_vec <- apply(logpd, 1L, function(row) {
    m <- max(row)
    m + log(mean(exp(row - m)))
  })
  lpd <- sum(lpd_vec)

  # Sample variance across posterior draws (Gelman et al., 2014)
  p_waic_vec <- apply(logpd, 1L, stats::var)
  p_waic <- sum(p_waic_vec)

  elpd_vec <- lpd_vec - p_waic_vec
  elpd_waic <- sum(elpd_vec)
  waic_vec <- -2 * elpd_vec
  waic <- -2 * elpd_waic

  se_elpd_waic <- sqrt(n * stats::var(elpd_vec))
  se_waic <- 2 * se_elpd_waic

  n_high <- sum(p_waic_vec > 0.4, na.rm = TRUE)
  if (n_high > 0L) {
    warning(
      n_high, " observation(s) have p_waic > 0.4; WAIC may be unreliable.",
      call. = FALSE
    )
  }

  pointwise <- cbind(
    lpd = lpd_vec,
    p_waic = p_waic_vec,
    elpd_waic = elpd_vec,
    waic = waic_vec
  )

  list(
    waic = waic,
    se_waic = se_waic,
    se_elpd_waic = se_elpd_waic,
    lpd = lpd,
    p_waic = p_waic,
    elpd_waic = elpd_waic,
    pointwise = pointwise
  )
}

#' Compare multiple pooling_surv fits by WAIC
#'
#' Computes \code{\link{compute_waic}()} for each fit, checks that all fits use
#' the same data, and returns a comparison table sorted by ascending WAIC.
#'
#' @param ... Two or more fitted \code{pooling_surv} objects.
#' @param digit Number of decimal places for numeric columns. Default is 2.
#'
#' @return A \code{data.frame} with columns \code{model}, \code{waic},
#'   \code{se_waic}, \code{elpd_waic}, \code{elpd_diff}, \code{se_diff},
#'   \code{p_waic}, and \code{lpd}.
#' @export
compare_waic <- function(..., digit = 2) {
  fits <- list(...)
  if (length(fits) < 2L) {
    stop("`compare_waic()` requires at least two fits.", call. = FALSE)
  }
  for (f in fits) {
    checkmate::assert_class(f, "pooling_surv")
  }
  checkmate::assert_int(digit, lower = 0)

  ref_time <- fits[[1L]]$data$time
  ref_event <- fits[[1L]]$data$event
  for (f in fits[-1L]) {
    if (!isTRUE(all.equal(f$data$time, ref_time)) ||
        !isTRUE(all.equal(f$data$event, ref_event))) {
      stop("All fits must use the same data.", call. = FALSE)
    }
  }

  fit_names <- .default_compare_names(substitute(...()), fits)
  waics <- lapply(fits, compute_waic)

  ord <- order(vapply(waics, `[[`, numeric(1), "waic"))
  best_w <- waics[[ord[1L]]]
  best_pw <- best_w$pointwise[, "elpd_waic"]
  n <- length(best_pw)

  rows <- lapply(seq_along(ord), function(pos) {
    idx <- ord[pos]
    w <- waics[[idx]]
    elpd_diff <- w$elpd_waic - best_w$elpd_waic
    se_diff <- if (pos == 1L) 0 else sqrt(n * stats::var(w$pointwise[, "elpd_waic"] - best_pw))
    data.frame(
      model = fit_names[idx],
      waic = w$waic,
      se_waic = w$se_waic,
      elpd_waic = w$elpd_waic,
      elpd_diff = elpd_diff,
      se_diff = se_diff,
      p_waic = w$p_waic,
      lpd = w$lpd,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  num_cols <- setdiff(colnames(out), "model")
  out[, num_cols] <- round(out[, num_cols], digit)
  out
}

#' @noRd
.default_compare_names <- function(names_supplied, fits) {
  n <- length(fits)
  default <- rep("", n)

  if (!is.null(names_supplied) && length(names_supplied) == n) {
    tags <- names(names_supplied)
    unlabelled <- if (is.null(tags)) rep(TRUE, n) else ifelse(is.na(tags), TRUE, tags == "")
    default[!unlabelled] <- tags[!unlabelled]

    for (i in which(unlabelled)) {
      if (is.symbol(names_supplied[[i]])) {
        default[i] <- deparse(names_supplied[[i]])
      }
    }
  }

  missing <- !nzchar(default)
  if (any(missing)) {
    default[missing] <- vapply(fits[missing], function(f) f$pooling, character(1))
  }

  tabs <- table(default)
  for (nm in names(tabs)[tabs > 1]) {
    hits <- which(default == nm)
    default[hits] <- paste0(nm, "_", seq_along(hits))
  }
  default
}
