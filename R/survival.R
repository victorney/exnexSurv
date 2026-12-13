#' @noRd
resolve_newdata <- function(fit, newdata) {
  data <- fit$data
  levels <- .group_levels(fit)
  K <- length(levels)
  P <- data$n_covariates
  gcol <- if (is.null(data$group_col)) "group" else data$group_col

  if (is.null(newdata)) {
    return(list(
      nr = K,
      grp_i = seq_len(K),
      cov_rows = matrix(0, nrow = K, ncol = P),
      labels = levels
    ))
  }

  checkmate::assert_data_frame(newdata, min.rows = 1L)
  nr <- nrow(newdata)

  if (gcol %in% colnames(newdata)) {
    grp_i <- .resolve_group_index(fit, newdata[[gcol]], numeric_is_index = FALSE)
  } else if (K == 1L) {
    grp_i <- rep(1L, nr)
  } else {
    stop(
      "`newdata` needs a '", gcol, "' column saying which group each row belongs to.",
      call. = FALSE
    )
  }

  if (P > 0L) {
    if (!is.null(fit$blueprint)) {
      forged <- hardhat::forge(newdata, fit$blueprint)
      cov_rows <- as.matrix(forged$predictors)[, data$cov_names, drop = FALSE]
    } else {
      cov_rows <- as.matrix(newdata[, data$cov_names, drop = FALSE])
    }
    if (anyNA(cov_rows) || !all(is.finite(cov_rows))) {
      stop("`newdata` covariates must be finite and have no missing values.", call. = FALSE)
    }
  } else {
    cov_rows <- matrix(numeric(0), nrow = nr, ncol = 0L)
  }

  labels <- levels[grp_i]
  if (anyDuplicated(labels)) {
    labels <- stats::ave(
      labels, labels,
      FUN = function(x) if (length(x) > 1L) paste0(x, " [", seq_along(x), "]") else x
    )
  }

  list(nr = nr, grp_i = grp_i, cov_rows = cov_rows, labels = labels)
}

#' Survival curves from a pooling_surv fit
#'
#' Computes posterior survival curves \eqn{S(t) = \Pr(T > t)} for a log-normal
#' AFT fit:
#' \deqn{S(t) = 1 - \Phi\!\left(\frac{\log t - \eta}{\sigma}\right),}
#' where \eqn{\eta = \theta_{g[i]} + X_i^{\mathsf T}\beta}.
#'
#' When \code{newdata = NULL}, evaluates all \eqn{K} baskets at covariates equal
#' to zero. When \code{newdata} is supplied, each row is evaluated at its own
#' group and covariates.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param newdata Optional data frame of covariates and a group column (matching
#'   the group column used when fitting).
#' @param times Optional numeric vector of evaluation times. Defaults to a
#'   100-point grid from 0 to \code{max(fit$data$time)}.
#' @param level Credible-interval level (default \code{0.95}).
#' @param ... Unused.
#'
#' @return An object of class \code{survival_exnex} (a data frame) with columns
#'   \code{time}, \code{median}, \code{lower}, \code{upper}, and \code{group}.
#' @export
survival_curves <- function(fit, newdata = NULL, times = NULL, level = 0.95, ...) {
  checkmate::assert_class(fit, "pooling_surv")
  checkmate::assert_data_frame(newdata, null.ok = TRUE)
  checkmate::assert_numeric(times, lower = 0, any.missing = FALSE, min.len = 1L, null.ok = TRUE)
  checkmate::assert_number(level, lower = 0, upper = 1, finite = TRUE)

  if (is.null(times)) {
    times <- seq(0, max(fit$data$time), length.out = 100L)
  }

  nd <- resolve_newdata(fit, newdata)
  eta_mat <- .eta_draws(fit, nd$grp_i, nd$cov_rows)
  sigma <- sqrt(fit$draws$sigma2)
  log_t <- log(times)
  probs <- c((1 - level) / 2, 0.5, 1 - (1 - level) / 2)

  rows <- lapply(seq_len(nd$nr), function(i) {
    S_i <- stats::pnorm(outer(-eta_mat[, i], log_t, "+") / sigma, lower.tail = FALSE)
    qu <- apply(S_i, 2L, stats::quantile, probs = probs, na.rm = FALSE)
    data.frame(
      time = times,
      median = as.numeric(qu[2L, ]),
      lower = as.numeric(qu[1L, ]),
      upper = as.numeric(qu[3L, ]),
      group = nd$labels[i],
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "level") <- level
  class(out) <- c("survival_exnex", "data.frame")
  out
}

#' Plot survival curves from a pooling_surv fit
#'
#' Draws posterior median survival curves with credible bands. Requires
#' \code{ggplot2}.
#'
#' @param x An object of class \code{survival_exnex} returned by
#'   \code{\link{survival_curves}()}.
#' @param ... Unused.
#'
#' @return Invisibly returns \code{x}.
#' @export
plot.survival_exnex <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plot.survival_exnex().", call. = FALSE)
  }

  g <- ggplot2::ggplot(x, ggplot2::aes(
    x = time, y = median,
    ymin = lower, ymax = upper,
    group = group
  )) +
    ggplot2::geom_ribbon(ggplot2::aes(fill = group), alpha = 0.25) +
    ggplot2::geom_line(ggplot2::aes(colour = group)) +
    ggplot2::labs(
      x = "Time",
      y = "Survival probability S(t)",
      colour = "Group",
      fill = "Group"
    ) +
    ggplot2::theme_bw()

  print(g)
  invisible(x)
}

#' Posterior median survival time
#'
#' For the log-normal AFT model, median survival is \eqn{t_{\mathrm{med}} =
#' \exp(\eta)}. Summarizes posterior draws of \eqn{\exp(\eta)} per row of
#' \code{newdata} (or per basket at zero covariates when \code{newdata = NULL}).
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param newdata Optional data frame with covariates and group column.
#' @param level Credible-interval level (default \code{0.95}).
#' @param ... Unused.
#'
#' @return A \code{data.frame} with columns \code{group}, \code{median},
#'   \code{lower}, and \code{upper}.
#' @export
median_survival <- function(fit, newdata = NULL, level = 0.95, ...) {
  checkmate::assert_class(fit, "pooling_surv")
  checkmate::assert_data_frame(newdata, null.ok = TRUE)
  checkmate::assert_number(level, lower = 0, upper = 1, finite = TRUE)

  nd <- resolve_newdata(fit, newdata)
  t_med <- exp(.eta_draws(fit, nd$grp_i, nd$cov_rows))
  probs <- c((1 - level) / 2, 0.5, 1 - (1 - level) / 2)
  qu <- apply(t_med, 2L, stats::quantile, probs = probs)

  data.frame(
    group = nd$labels,
    median = as.numeric(qu[2L, ]),
    lower = as.numeric(qu[1L, ]),
    upper = as.numeric(qu[3L, ]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

#' Restricted mean survival time (RMST) from a pooling_surv fit
#'
#' Computes the restricted mean survival time up to horizon \code{tmax} using
#' the closed-form log-normal integral:
#' \deqn{\int_0^{t_{\max}} S(t)\,dt = t_{\max}\,\big(1 - \Phi(z)\big) +
#'   \exp(\eta + \sigma^2/2)\,\Phi(z - \sigma), \quad
#'   z = \frac{\log t_{\max} - \eta}{\sigma}.}
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param tmax Positive scalar horizon. Defaults to \code{max(fit$data$time)}.
#' @param newdata Optional data frame with covariates and group column.
#' @param level Credible-interval level (default \code{0.95}).
#' @param grid_points Deprecated; ignored because RMST is now exact.
#' @param ... Unused.
#'
#' @return A \code{data.frame} with columns \code{group}, \code{rmst},
#'   \code{lower}, and \code{upper}.
#' @export
rmst <- function(fit, tmax = NULL, newdata = NULL, level = 0.95, grid_points = NULL, ...) {
  checkmate::assert_class(fit, "pooling_surv")
  checkmate::assert_data_frame(newdata, null.ok = TRUE)
  checkmate::assert_number(level, lower = 0, upper = 1, finite = TRUE)
  if (!is.null(grid_points)) {
    warning("`grid_points` is ignored; RMST now uses the closed-form log-normal integral.", call. = FALSE)
  }

  if (is.null(tmax)) {
    tmax <- max(fit$data$time)
  }
  checkmate::assert_number(tmax, lower = 0, finite = TRUE)
  if (tmax <= 0) {
    stop("`tmax` must be positive.", call. = FALSE)
  }

  nd <- resolve_newdata(fit, newdata)
  eta_mat <- .eta_draws(fit, nd$grp_i, nd$cov_rows)
  sigma <- sqrt(fit$draws$sigma2)
  rmst_mat <- .rmst_lognormal(eta_mat, sigma, tmax)

  probs <- c((1 - level) / 2, 0.5, 1 - (1 - level) / 2)
  qu <- apply(rmst_mat, 2L, stats::quantile, probs = probs)

  data.frame(
    group = nd$labels,
    rmst = as.numeric(qu[2L, ]),
    lower = as.numeric(qu[1L, ]),
    upper = as.numeric(qu[3L, ]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}
