#' Posterior probability that one group beats another
#'
#' Estimates the posterior probability that a survival summary for group
#' \code{a} exceeds the same summary for group \code{b}.
#'
#' @param fit A fitted \code{pooling_surv} object.
#' @param a Group label (character/factor) or integer position in
#'   \code{fit$data$group_levels}.
#' @param b Second group label or integer position.
#' @param newdata Optional two-row data frame (row 1 for \code{a}, row 2 for
#'   \code{b}). If \code{NULL}, covariates are set to zero.
#' @param function_of Summary to compare: \code{"median"}, \code{"survival"}
#'   (alias \code{"S_t"}), or \code{"rmst"}.
#' @param times Positive scalar time when \code{function_of = "survival"}.
#' @param tmax Positive horizon when \code{function_of = "rmst"}.
#' @param ... Unused.
#'
#' @return A named list with \code{prob}, \code{summary}, and \code{groups}
#'   (named character vector \code{c(a = ..., b = ...)}).
#' @export
probability_superiority <- function(
  fit,
  a,
  b,
  function_of = "median",
  newdata = NULL,
  times = NULL,
  tmax = NULL,
  ...
) {
  checkmate::assert_class(fit, "pooling_surv")
  function_of <- match.arg(function_of, c("median", "survival", "S_t", "rmst"))
  if (function_of == "S_t") function_of <- "survival"

  idx_a <- .resolve_group_index(fit, a)
  idx_b <- .resolve_group_index(fit, b)
  if (length(idx_a) != 1L || length(idx_b) != 1L) {
    stop("`a` and `b` must each identify a single group.", call. = FALSE)
  }
  if (idx_a == idx_b) {
    stop("`a` and `b` must be different groups.", call. = FALSE)
  }

  .check_summary_args(function_of, times, tmax)

  levels <- .group_levels(fit)
  lbl_a <- levels[idx_a]
  lbl_b <- levels[idx_b]

  if (is.null(newdata)) {
    cov_rows <- matrix(0, nrow = 2L, ncol = fit$data$n_covariates)
  } else {
    checkmate::assert_data_frame(newdata)
    if (nrow(newdata) != 2L) {
      stop(
        "`newdata` must have exactly 2 rows: row 1 for group '",
        lbl_a, "', row 2 for group '", lbl_b, "'.",
        call. = FALSE
      )
    }
    gcol <- if (is.null(fit$data$group_col)) "group" else fit$data$group_col
    if (gcol %in% colnames(newdata)) {
      got_idx <- .resolve_group_index(fit, newdata[[gcol]], numeric_is_index = FALSE)
      if (!identical(got_idx, c(idx_a, idx_b))) {
        stop(
          "`newdata$", gcol, "` must match c('", lbl_a, "', '", lbl_b, "').",
          call. = FALSE
        )
      }
    } else {
      newdata[[gcol]] <- c(lbl_a, lbl_b)
    }
    cov_rows <- resolve_newdata(fit, newdata)$cov_rows
  }

  eta_mat <- .eta_draws(fit, c(idx_a, idx_b), cov_rows)
  sigma <- sqrt(fit$draws$sigma2)

  summary_a <- draw_summary(eta_mat[, 1L], sigma, function_of, times, tmax)
  summary_b <- draw_summary(eta_mat[, 2L], sigma, function_of, times, tmax)

  list(
    prob = mean(summary_a > summary_b),
    summary = function_of,
    groups = c(a = lbl_a, b = lbl_b)
  )
}

#' @noRd
draw_summary <- function(eta_draw, sigma, function_of, times, tmax) {
  if (function_of == "median") {
    return(exp(eta_draw))
  }
  if (function_of == "survival") {
    return(stats::pnorm((log(times) - eta_draw) / sigma, lower.tail = FALSE))
  }
  if (function_of == "rmst") {
    return(.rmst_lognormal(eta_draw, sigma, tmax))
  }
  stop("Unknown summary function.", call. = FALSE)
}
