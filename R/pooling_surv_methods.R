#' @noRd
.format_quantile_names <- function(probs) {
  pct <- 100 * probs
  is_int <- abs(pct - round(pct)) < 1e-8
  nms <- ifelse(is_int, sprintf("q%02d", round(pct)), paste0("q", signif(pct, 6)))
  if (anyDuplicated(nms)) {
    stop("Quantile probabilities produce duplicate column names.", call. = FALSE)
  }
  nms
}

#' Summarize posterior draws from a pooling_surv fit
#'
#' @param object A fitted \code{pooling_surv} object.
#' @param probs Quantiles to report. Default is \code{c(0.05, 0.5, 0.95)}.
#' @param pars Optional character vector of parameter names to subset.
#' @param ... Unused.
#'
#' @return A data frame with posterior summaries and convergence diagnostics.
#' @export
summary.pooling_surv <- function(object, probs = c(0.05, 0.5, 0.95), pars = NULL, ...) {
  checkmate::assert_class(object, "pooling_surv")
  checkmate::assert_numeric(probs, lower = 0, upper = 1, any.missing = FALSE)

  draws <- object$draws
  if (!is.null(pars)) {
    checkmate::assert_character(pars, any.missing = FALSE, min.len = 1L)
    bad <- setdiff(pars, colnames(draws))
    if (length(bad) > 0L) {
      stop("Unknown parameter(s): ", paste(bad, collapse = ", "), ".", call. = FALSE)
    }
    draws <- draws[, pars, drop = FALSE]
  }

  out <- data.frame(
    parameter = colnames(draws),
    mean = colMeans(draws),
    sd = apply(draws, 2L, stats::sd),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  if (length(probs) > 0L) {
    q_names <- .format_quantile_names(probs)
    for (k in seq_along(probs)) {
      out[[q_names[k]]] <- apply(draws, 2L, stats::quantile, probs = probs[k])
    }
  }

  diag <- tryCatch(.convergence_diagnostics_silent(object), error = function(e) NULL)
  if (!is.null(diag)) {
    idx <- match(out$parameter, diag$parameter)
    out$rhat <- diag$rhat[idx]
    out$ess_bulk <- diag$ess_bulk[idx]
    out$ess_tail <- diag$ess_tail[idx]
  }

  out
}

#' Plot parameter traces from a pooling_surv fit
#'
#' Generates one \code{bayesplot} traceplot per parameter.
#'
#' @param x A fitted \code{pooling_surv} object.
#' @param parameters Optional character vector of parameter names to plot.
#' @param ask Should R pause between plots? Defaults to \code{interactive()}.
#' @param ... Unused.
#'
#' @return Invisibly returns \code{x}.
#' @export
plot.pooling_surv <- function(x, parameters = NULL, ask = interactive(), ...) {
  checkmate::assert_class(x, "pooling_surv")

  if (!requireNamespace("bayesplot", quietly = TRUE)) {
    stop("Package 'bayesplot' is required for plot.pooling_surv().", call. = FALSE)
  }
  if (!requireNamespace("viridisLite", quietly = TRUE)) {
    stop("Package 'viridisLite' is required for plot.pooling_surv().", call. = FALSE)
  }

  all_parameters <- colnames(x$draws)
  if (is.null(parameters)) {
    parameters <- all_parameters
  }
  checkmate::assert_character(parameters, any.missing = FALSE, min.len = 1L)

  missing_parameters <- setdiff(parameters, all_parameters)
  if (length(missing_parameters) > 0L) {
    stop("Unknown parameter(s): ", paste(missing_parameters, collapse = ", "), call. = FALSE)
  }

  old_scheme <- bayesplot::color_scheme_get()
  on.exit({
    nm <- attr(old_scheme, "scheme_name")
    if (!is.null(nm) && nzchar(nm) && nm != "custom") {
      bayesplot::color_scheme_set(nm)
    } else {
      bayesplot::color_scheme_set(unlist(old_scheme, use.names = FALSE))
    }
  }, add = TRUE)
  bayesplot::color_scheme_set(substr(viridisLite::viridis(6), 1, 7))

  old_ask <- graphics::par("ask")
  on.exit(graphics::par(ask = old_ask), add = TRUE)
  graphics::par(ask = ask)

  arr <- .draws_array_pooling(x)
  dimnames(arr) <- list(
    iteration = as.character(seq_len(dim(arr)[1L])),
    chain = paste0("chain_", seq_len(x$chains)),
    parameter = all_parameters
  )

  for (param in parameters) {
    print(bayesplot::mcmc_trace(arr, pars = param))
  }

  invisible(x)
}

#' Print a pooling_surv fit
#'
#' Prints a compact summary and optionally traceplots of posterior draws.
#'
#' @param x A fitted \code{pooling_surv} object.
#' @param show_trace Should traceplots be shown? Default is \code{FALSE}.
#' @param parameters Optional character vector of parameter names for traceplots.
#' @param max_parameters Maximum number of parameters to plot.
#' @param ... Unused.
#'
#' @return Invisibly returns \code{x}.
#' @export
print.pooling_surv <- function(
  x,
  show_trace = FALSE,
  parameters = NULL,
  max_parameters = Inf,
  ...
) {
  checkmate::assert_class(x, "pooling_surv")
  checkmate::assert_flag(show_trace)
  checkmate::assert_numeric(max_parameters, len = 1L, lower = 1, any.missing = FALSE)

  cat("<pooling_surv model>\n")
  cat("Pooling:", x$pooling, "\n")
  cat("Draws:", nrow(x$draws), "total post-warmup samples\n")
  cat("      ", nrow(x$draws) / x$chains, "post-warmup samples per chain\n")
  cat("Groups:", x$data$n_groups, "| Covariates:", x$data$n_covariates, "\n")
  cat(
    "MCMC:",
    "iter =", x$iter,
    ", warmup =", x$warmup,
    ", thin =", if (is.null(x$thin)) 1L else x$thin,
    ", chains =", x$chains, "\n"
  )
  if (!is.null(x$latent)) {
    cat("Latent EXNEX draws stored (z, mu, tau2).\n")
  }
  cat("\n")

  summ <- summary(x)
  show_cols <- intersect(
    c("parameter", "mean", "sd", "q05", "q50", "q95", "rhat", "ess_bulk", "ess_tail"),
    colnames(summ)
  )
  print(summ[, show_cols], row.names = FALSE)

  if ("rhat" %in% colnames(summ) && any(is.finite(summ$rhat))) {
    worst_rhat <- max(summ$rhat, na.rm = TRUE)
    ess_vals <- c(summ$ess_bulk, summ$ess_tail)
    ess_vals <- ess_vals[is.finite(ess_vals)]
    cat("\nConvergence: max R-hat =", formatC(worst_rhat, digits = 3))
    if (length(ess_vals) > 0L) {
      min_ess <- min(ess_vals)
      cat(" | min ESS =", formatC(min_ess, digits = 1, format = "f"))
      if (worst_rhat > 1.01 || min_ess < 100) {
        cat(" (consider longer chains or more warmup)")
      }
    } else if (worst_rhat > 1.01) {
      cat(" (consider longer chains or more warmup)")
    }
    cat("\n")
  }

  if (show_trace) {
    if (!requireNamespace("bayesplot", quietly = TRUE)) {
      cat("\nTraceplots skipped: package 'bayesplot' is not installed.\n")
    } else {
      if (is.null(parameters)) {
        parameters <- colnames(x$draws)
      }
      n_to_plot <- if (is.infinite(max_parameters)) {
        length(parameters)
      } else {
        min(length(parameters), as.integer(max_parameters))
      }
      cat("\nTraceplots (one parameter per panel):\n")
      plot(x, parameters = parameters[seq_len(n_to_plot)], ask = interactive())
    }
  }

  invisible(x)
}
