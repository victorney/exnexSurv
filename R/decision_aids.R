#' Visualize shrinkage of group effects
#'
#' Compares posterior estimates of \eqn{\theta_j} against unpooled Kaplan-Meier
#' log-median survival per basket.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param level Credible-interval level (default \code{0.95}).
#' @param ... Unused.
#'
#' @return Invisibly returns a data frame with \code{group},
#'   \code{posterior_mean}, \code{posterior_lwr}, \code{posterior_upr}, and
#'   \code{unpooled}. Requires \code{ggplot2}.
#'
#' @examples
#' \donttest{
#' trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
#' fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
#'                     iter = 300, warmup = 150, chains = 2, verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   shrinkage_plot(fit)
#' }
#' }
#' @export
shrinkage_plot <- function(fit, level = 0.95, ...) {
  checkmate::assert_class(fit, "pooling_surv")
  checkmate::assert_number(level, lower = 0, upper = 1, finite = TRUE)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for shrinkage_plot().", call. = FALSE)
  }

  levels <- .group_levels(fit)
  K <- length(levels)
  P <- fit$data$n_covariates

  theta_mat <- as.matrix(fit$draws[, paste0("theta_", seq_len(K)), drop = FALSE])
  post_mean <- colMeans(theta_mat)
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  ci <- apply(theta_mat, 2L, stats::quantile, probs = probs)

  df <- data.frame(
    time = fit$data$time,
    event = fit$data$event,
    group = fit$data$group
  )
  unpooled <- vapply(seq_len(K), function(j) {
    sub_df <- df[df$group == j, , drop = FALSE]
    if (nrow(sub_df) == 0L || all(sub_df$event == 0)) {
      return(NA_real_)
    }
    st <- survival::survfit(survival::Surv(time, event) ~ 1, data = sub_df)
    med <- unname(summary(st)$table["median"])
    if (length(med) != 1L || is.na(med) || med <= 0) NA_real_ else log(med)
  }, numeric(1))

  if (anyNA(unpooled)) {
    message(
      "Kaplan-Meier median not reached for group(s): ",
      paste(levels[is.na(unpooled)], collapse = ", "), "."
    )
  }

  out <- data.frame(
    group = levels,
    posterior_mean = as.numeric(post_mean),
    posterior_lwr = as.numeric(ci[1L, ]),
    posterior_upr = as.numeric(ci[2L, ]),
    unpooled = unpooled,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  obs_rows <- out[!is.na(out$unpooled), , drop = FALSE]
  subtitle <- if (P > 0L) {
    "Circles: posterior (theta_j at covariates = 0); red triangles: unpooled KM medians"
  } else {
    "Circles: posterior; red triangles: unpooled KM medians"
  }

  g <- ggplot2::ggplot(out, ggplot2::aes(x = posterior_mean, y = group)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = posterior_lwr, xmax = posterior_upr),
      width = 0.12, colour = "grey35", orientation = "y"
    ) +
    ggplot2::geom_point(size = 3.4) +
    ggplot2::labs(
      x = "log median survival (theta_j)",
      y = NULL,
      title = "Posterior estimates vs unpooled medians",
      subtitle = subtitle
    ) +
    ggplot2::theme_bw()

  if (nrow(obs_rows) > 0L) {
    g <- g +
      ggplot2::geom_segment(
        data = obs_rows,
        ggplot2::aes(x = posterior_mean, xend = unpooled, y = group, yend = group),
        linetype = 2, colour = "grey60"
      ) +
      ggplot2::geom_point(
        data = obs_rows,
        ggplot2::aes(x = unpooled, y = group),
        shape = 17, colour = "red", size = 3
      )
  }

  print(g)
  invisible(out)
}

#' @noRd
.km_at_times <- function(time, event, times) {
  if (length(time) == 0L) {
    return(rep(NA_real_, length(times)))
  }
  if (all(event == 0)) {
    return(rep(1, length(times)))
  }
  st <- survival::survfit(survival::Surv(time, event) ~ 1)
  stats::stepfun(st$time, c(1, st$surv))(times)
}

#' Posterior predictive survival curves
#'
#' Simulates replicated datasets from the posterior distribution (using each
#' patient's observed covariates and censoring pattern), computes Kaplan-Meier
#' curves per basket, and overlays the replicated credible band with the
#' observed Kaplan-Meier curve.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param times Evaluation times. Defaults to 100 points from 0 to
#'   \code{1.05 * max(fit$data$time)}.
#' @param n_replicates Number of posterior draws to simulate. Default is 200.
#' @param level Credible-interval level for the replicated band. Default is 0.95.
#' @param plot Should a \code{ggplot2} figure be drawn? Default is \code{TRUE}.
#' @param seed Optional integer seed for the predictive simulations.
#' @param newdata Deprecated; ignored because the check uses each patient's
#'   observed covariates.
#' @param ... Unused.
#'
#' @return Invisibly returns a list with \code{posterior} (data frame:
#'   \code{group}, \code{time}, \code{mean}, \code{lwr}, \code{upr}) and
#'   \code{observed} (data frame: \code{group}, \code{time}, \code{surv}).
#'
#' @examples
#' \donttest{
#' trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
#' fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
#'                     iter = 300, warmup = 150, chains = 2, verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   posterior_predictive_check(fit)
#' }
#' }
#' @export
posterior_predictive_check <- function(
  fit,
  times = NULL,
  n_replicates = 200,
  level = 0.95,
  plot = TRUE,
  seed = NULL,
  newdata = NULL,
  ...
) {
  checkmate::assert_class(fit, "pooling_surv")
  checkmate::assert_int(n_replicates, lower = 2)
  checkmate::assert_number(level, lower = 0, upper = 1, finite = TRUE)
  checkmate::assert_flag(plot)
  checkmate::assert_int(seed, lower = 1, upper = 2147483647, null.ok = TRUE)

  if (!is.null(newdata)) {
    warning("`newdata` is ignored; the check uses each patient's observed covariates.", call. = FALSE)
  }
  if (plot && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for posterior_predictive_check().", call. = FALSE)
  }

  if (is.null(times)) {
    times <- pretty(c(0, max(fit$data$time) * 1.05), n = 100)
  }
  checkmate::assert_numeric(times, lower = 0, any.missing = FALSE, min.len = 2)
  times <- sort(unique(times))

  levels <- .group_levels(fit)
  K <- length(levels)
  P <- fit$data$n_covariates
  S <- nrow(fit$draws)
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)

  sim_res <- .with_seed(seed, {
    draw_idx <- sample.int(S, size = n_replicates, replace = n_replicates > S)
    theta_sub <- as.matrix(fit$draws[draw_idx, paste0("theta_", seq_len(K)), drop = FALSE])
    eta_all <- theta_sub[, fit$data$group, drop = FALSE]
    if (P > 0L) {
      beta_sub <- as.matrix(fit$draws[draw_idx, paste0("beta_", seq_len(P)), drop = FALSE])
      eta_all <- eta_all + tcrossprod(beta_sub, fit$data$X)
    }
    sigma_sub <- sqrt(fit$draws$sigma2[draw_idx])

    post_list <- vector("list", K)
    obs_list <- vector("list", K)

    for (j in seq_len(K)) {
      idx_j <- which(fit$data$group == j)
      if (length(idx_j) == 0L) {
        next
      }

      st_obs <- survival::survfit(
        survival::Surv(fit$data$time[idx_j], fit$data$event[idx_j]) ~ 1
      )
      obs_list[[j]] <- data.frame(
        group = levels[j],
        time = c(0, st_obs$time),
        surv = c(1, st_obs$surv),
        stringsAsFactors = FALSE
      )

      c_j <- ifelse(fit$data$event[idx_j] == 0, fit$data$time[idx_j], Inf)
      rep_mat <- matrix(NA_real_, nrow = n_replicates, ncol = length(times))
      for (r in seq_len(n_replicates)) {
        t_true <- exp(stats::rnorm(length(idx_j), mean = eta_all[r, idx_j], sd = sigma_sub[r]))
        t_rep <- pmin(t_true, c_j)
        e_rep <- as.integer(t_true <= c_j)
        rep_mat[r, ] <- .km_at_times(t_rep, e_rep, times)
      }

      qu <- apply(rep_mat, 2L, stats::quantile, probs = probs, na.rm = TRUE)
      post_list[[j]] <- data.frame(
        group = levels[j],
        time = times,
        mean = colMeans(rep_mat, na.rm = TRUE),
        lwr = as.numeric(qu[1L, ]),
        upr = as.numeric(qu[2L, ]),
        stringsAsFactors = FALSE
      )
    }

    list(
      posterior = do.call(rbind, post_list),
      observed = do.call(rbind, obs_list)
    )
  })

  post <- sim_res$posterior
  obs <- sim_res$observed
  rownames(post) <- NULL
  rownames(obs) <- NULL

  if (plot) {
    p <- ggplot2::ggplot() +
      ggplot2::geom_ribbon(
        data = post,
        ggplot2::aes(x = time, ymin = lwr, ymax = upr, fill = group),
        alpha = 0.25
      ) +
      ggplot2::geom_line(
        data = post,
        ggplot2::aes(x = time, y = mean, colour = group),
        linetype = 2
      ) +
      ggplot2::geom_step(
        data = obs,
        ggplot2::aes(x = time, y = surv, colour = group),
        linewidth = 0.8
      ) +
      ggplot2::facet_wrap(~group) +
      ggplot2::labs(
        x = "Time",
        y = "Survival probability",
        title = "Posterior predictive check",
        subtitle = "Observed KM (solid) vs replicated KM mean and interval (dashed/shaded)"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(legend.position = "none")
    print(p)
  }

  invisible(list(posterior = post, observed = obs))
}

#' Posterior rank probabilities for each group
#'
#' Ranks the groups at every posterior draw by median survival, survival at
#' \code{times}, or RMST up to \code{tmax}, and returns the frequency of each
#' rank. Ties are broken at random.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param newdata Optional data frame with one row per group giving covariates
#'   for evaluation. If \code{NULL}, covariates are zero.
#' @param function_of One of \code{"median"}, \code{"survival"} (alias
#'   \code{"S_t"}), or \code{"rmst"}.
#' @param times Positive scalar time when \code{function_of = "survival"}.
#' @param tmax Positive horizon when \code{function_of = "rmst"}.
#' @param ... Unused.
#'
#' @return A data frame with columns \code{group}, \code{rank}, and \code{prob}.
#'   Rank 1 is the largest summary value.
#'
#' @examples
#' trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
#' fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
#'                     iter = 300, warmup = 150, chains = 2, verbose = FALSE)
#' rank_probabilities(fit)
#' @export
rank_probabilities <- function(
  fit,
  newdata = NULL,
  function_of = "median",
  times = NULL,
  tmax = NULL,
  ...
) {
  checkmate::assert_class(fit, "pooling_surv")
  function_of <- match.arg(function_of, c("median", "survival", "S_t", "rmst"))
  if (function_of == "S_t") function_of <- "survival"
  .check_summary_args(function_of, times, tmax)

  levels <- .group_levels(fit)
  K <- length(levels)

  if (K == 1L) {
    if (!is.null(newdata)) {
      nd <- resolve_newdata(fit, newdata)
      if (nd$nr != 1L) {
        stop("`newdata` must have 1 row for a single-group fit.", call. = FALSE)
      }
    }
    return(data.frame(
      group = levels,
      rank = 1L,
      prob = 1,
      row.names = NULL,
      stringsAsFactors = FALSE
    ))
  }

  if (fit$pooling == "complete") {
    warning(
      "Under complete pooling all groups share one effect, so rank probabilities are uniform.",
      call. = FALSE
    )
  }

  if (is.null(newdata)) {
    cov_rows <- resolve_newdata(fit, NULL)$cov_rows
  } else {
    nd <- resolve_newdata(fit, newdata)
    if (nd$nr != K || !setequal(nd$grp_i, seq_len(K))) {
      stop(
        "`newdata` must contain exactly one row per group: ",
        paste(levels, collapse = ", "), ".",
        call. = FALSE
      )
    }
    cov_rows <- nd$cov_rows[match(seq_len(K), nd$grp_i), , drop = FALSE]
  }

  eta_mat <- .eta_draws(fit, seq_len(K), cov_rows)
  sigma <- sqrt(fit$draws$sigma2)

  sm <- if (function_of == "median") {
    exp(eta_mat)
  } else if (function_of == "survival") {
    stats::pnorm((log(times) - eta_mat) / sigma, lower.tail = FALSE)
  } else {
    .rmst_lognormal(eta_mat, sigma, tmax)
  }

  ranks <- t(apply(-sm, 1L, rank, ties.method = "random"))
  counts <- matrix(0, nrow = K, ncol = K)
  for (j in seq_len(K)) {
    counts[j, ] <- tabulate(ranks[, j], nbins = K)
  }

  data.frame(
    group = rep(levels, times = K),
    rank = rep(seq_len(K), each = K),
    prob = as.numeric(counts / nrow(sm)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}
