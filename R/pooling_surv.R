#' Fit Bayesian Pooling Survival Models
#'
#' Fits Bayesian models for right-censored log-normal survival data in basket
#' trials using a data-augmented Gibbs sampler. For patient \eqn{i}, the model
#' is
#' \deqn{\log T_i = \theta_{g[i]} + X_i^{\mathsf T}\beta + \varepsilon_i,\quad
#' \varepsilon_i\sim\mathcal N(0,\sigma^2),}
#' and \code{pooling} selects the prior on the basket effects \eqn{\theta_j}:
#' \describe{
#'   \item{\code{"exnex"} (default)}{EXNEX mixture hierarchy,
#'     \deqn{\theta_j\mid Z_j\sim Z_j\,\mathcal N(\mu,\tau^2)
#'     +(1-Z_j)\,\mathcal N(m_{0j},v_{0j}),\quad
#'     Z_j\sim\mathrm{Bern}(p_{\mathrm{exch},j}),}
#'     letting each basket borrow strength from the exchangeable component
#'     \eqn{\mathcal N(\mu,\tau^2)} or fall back to its own non-exchangeable
#'     prior \eqn{\mathcal N(m_{0j},v_{0j})}.}
#'   \item{\code{"complete"}}{complete pooling: one shared basket effect
#'     \eqn{\theta_j=\theta} with prior \eqn{\theta\sim\mathcal N(m_{\mu},v_{\mu})}.}
#'   \item{\code{"none"}}{no pooling: independent basket effects
#'     \eqn{\theta_j\sim\mathcal N(m_{0j},v_{0j})} for \eqn{j=1,\dots,K}.}
#' }
#' The first variable on the right-hand side of the formula (or \code{group_col})
#' defines the basket assignment. Other predictors become columns of \eqn{X},
#' with factor and character covariates dummy-coded via reference contrasts.
#'
#' @param x A model formula or a data frame of predictors.
#' @param ... Additional arguments passed to methods (unused arguments raise an
#'   error).
#'
#' @return An object of class \code{pooling_surv} with components:
#' \describe{
#'   \item{draws}{Data frame of post-warmup draws (\code{theta_1..theta_K},
#'     \code{beta_1..beta_P}, \code{sigma2}). Under \code{pooling = "complete"},
#'     all \code{theta_*} columns match the shared effect.}
#'   \item{latent}{When \code{keep_latent = TRUE} and \code{pooling = "exnex"},
#'     a data frame of draws for \code{z_1..z_K}, \code{mu}, and \code{tau2};
#'     otherwise \code{NULL}.}
#'   \item{data}{Processed data list (\code{time}, \code{event}, \code{group},
#'     \code{group_levels}, \code{group_col}, \code{X}, \code{n}, \code{n_groups},
#'     \code{n_covariates}, \code{cov_names}, \code{chain_seeds}).}
#'   \item{pooling}{Selected pooling mode.}
#'   \item{priors}{User-supplied prior overrides.}
#'   \item{resolved_priors}{Full list of prior values used by the sampler.}
#'   \item{iter, warmup, thin, chains}{MCMC settings.}
#'   \item{blueprint}{Covariate \code{hardhat} blueprint used for \code{newdata},
#'     or \code{NULL} when there are no covariates.}
#' }
#'
#' @examples
#' set.seed(1)
#' d <- simulate_data(n = 30, K = 3, beta = 0.5, sigma = 0.6,
#'                    censoring_rate = 0.25, seed = 1)
#'
#' fit <- pooling_surv(
#'   Surv(time, event) ~ group + x1,
#'   data = d,
#'   priors = list(p_mix = 0.7),
#'   iter = 300, warmup = 150, chains = 1, verbose = FALSE
#' )
#' print(fit)
#' summary(fit)
#'
#' fit_complete <- pooling_surv(
#'   Surv(time, event) ~ group + x1,
#'   data = d, pooling = "complete",
#'   iter = 300, warmup = 150, chains = 1, verbose = FALSE
#' )
#' fit_none <- pooling_surv(
#'   Surv(time, event) ~ group + x1,
#'   data = d, pooling = "none",
#'   iter = 300, warmup = 150, chains = 1, verbose = FALSE
#' )
#'
#' @export
pooling_surv <- function(x, ...) {
  UseMethod("pooling_surv")
}

#' @export
#' @rdname pooling_surv
pooling_surv.default <- function(x, ...) {
  stop(
    "`pooling_surv()` is not defined for a '",
    class(x)[1L],
    "'.",
    call. = FALSE
  )
}

#' @noRd
validate_args <- function(priors, iter, warmup, thin, chains, parallel_chains, group_col, seed, verbose, keep_latent) {
  checkmate::assert_list(priors)
  checkmate::assert_int(iter, lower = 1)
  checkmate::assert_int(warmup, lower = 0)
  checkmate::assert_int(thin, lower = 1)
  checkmate::assert_int(chains, lower = 1)
  checkmate::assert_flag(parallel_chains)
  checkmate::assert_character(group_col, len = 1, null.ok = TRUE)
  checkmate::assert_int(seed, lower = 1, upper = 2147483647, null.ok = TRUE)
  checkmate::assert_flag(verbose)
  checkmate::assert_flag(keep_latent)
  if (warmup >= iter) {
    stop("`warmup` (", warmup, ") must be less than `iter` (", iter, ").", call. = FALSE)
  }
}

#' @noRd
validate_pooling <- function(pooling) {
  checkmate::assert_choice(
    pooling,
    c("exnex", "complete", "none"),
    .var.name = "pooling"
  )
}

#' @param formula Two-sided formula \code{Surv(time, event) ~ group + covariates}.
#'   The first right-hand-side variable is the basket assignment unless
#'   \code{group_col} is given.
#' @param data Data frame containing the formula variables.
#' @param pooling Pooling mode: \code{"exnex"} (default), \code{"complete"}, or
#'   \code{"none"}.
#' @param priors Optional named list of prior hyperparameters. Supported fields:
#'   \code{a_sigma}, \code{b_sigma} (inverse-Gamma shape and scale for
#'   \eqn{\sigma^2}); \code{a_tau}, \code{b_tau} (inverse-Gamma for
#'   \eqn{\tau^2}); \code{p_mix} (EXNEX mixture weight in \code{[0, 1]});
#'   \code{m_mu}, \code{v_mu} (prior mean and variance for \eqn{\mu}, or the
#'   shared effect under \code{"complete"}); \code{m_nex}, \code{v_nex} (prior
#'   mean and variance for the non-exchangeable component, or independent effects
#'   under \code{"none"}); and \code{v_beta} (prior variance for \eqn{\beta}).
#'   \code{p_mix}, \code{m_nex}, and \code{v_nex} accept a scalar or a length-K
#'   vector. Defaults are inverse-Gamma(2, 2), \code{p_mix = 0.5},
#'   \code{m_mu = 0}, \code{v_mu = 1e4}, \code{m_nex = 0}, \code{v_nex = 1e4},
#'   and \code{v_beta = 1e4}. Unknown prior names raise an error; valid priors
#'   unused in the selected \code{pooling} mode raise a warning.
#' @param iter Total MCMC iterations per chain. Default is 2000.
#' @param warmup Warmup iterations discarded per chain. Default is 1000. Each
#'   chain keeps \code{ceiling((iter - warmup) / thin)} draws.
#' @param thin Thinning interval applied after warmup. Default is 1.
#' @param chains Number of MCMC chains. Default is 1.
#' @param parallel_chains If \code{TRUE}, run chains concurrently via
#'   \code{future}. Default is \code{FALSE}.
#' @param group_col Column name for the basket/group variable. When \code{NULL},
#'   defaults to the first right-hand-side variable (formula interface) or first
#'   column of \code{x} (data.frame interface).
#' @param seed Optional integer seed for reproducibility.
#' @param verbose If \code{TRUE} (default), show a \code{progressr} progress bar.
#' @param keep_latent If \code{TRUE} and \code{pooling = "exnex"}, store draws
#'   of \code{z_1..z_K}, \code{mu}, and \code{tau2} in \code{fit$latent}.
#'   Default is \code{FALSE}.
#'
#' @export
#' @rdname pooling_surv
pooling_surv.formula <- function(
  formula,
  data,
  pooling = "exnex",
  priors = list(),
  iter = 2000,
  warmup = 1000,
  thin = 1,
  chains = 1,
  parallel_chains = FALSE,
  group_col = NULL,
  seed = NULL,
  verbose = TRUE,
  keep_latent = FALSE,
  ...
) {
  .reject_extra_args(...)
  checkmate::assert_formula(formula)
  if (length(formula) != 3L) {
    stop("`formula` must be two-sided: Surv(time, event) ~ group + covariates.", call. = FALSE)
  }
  checkmate::assert_data_frame(data, min.rows = 1, min.cols = 2)
  validate_pooling(pooling)
  validate_args(priors, iter, warmup, thin, chains, parallel_chains, group_col, seed, verbose, keep_latent)

  tt <- stats::terms(formula, data = data)
  term_labels <- attr(tt, "term.labels")
  rhs_vars <- all.vars(stats::delete.response(tt))

  if (is.null(group_col)) {
    if (length(rhs_vars) == 0L) {
      stop("Formula must have at least one RHS variable (the group).", call. = FALSE)
    }
    group_col <- rhs_vars[1L]
  }
  if (!group_col %in% colnames(data)) {
    stop("Column '", group_col, "' not found in data.", call. = FALSE)
  }

  cov_terms <- character(0)
  dropped_terms <- character(0)
  for (lbl in term_labels) {
    term_vars <- all.vars(str2lang(lbl))
    if (group_col %in% term_vars) {
      if (length(term_vars) > 1L) {
        dropped_terms <- c(dropped_terms, lbl)
      }
    } else {
      cov_terms <- c(cov_terms, lbl)
    }
  }
  if (length(dropped_terms) > 0L) {
    warning(
      "Terms involving the group column are dropped: ",
      paste(dropped_terms, collapse = ", "), ".",
      call. = FALSE
    )
  }

  f_env <- environment(formula)
  eval_env <- if (exists("Surv", envir = f_env)) {
    f_env
  } else {
    e <- new.env(parent = f_env)
    e$Surv <- survival::Surv
    e
  }
  y <- eval(formula[[2L]], data, eval_env)
  outcome <- .split_outcome(y)
  molded <- .mold_covariates(cov_terms, data)

  pooling_surv_bridge(
    time = outcome$time,
    event = outcome$event,
    group = data[[group_col]],
    X = molded$X,
    blueprint = molded$blueprint,
    group_col = group_col,
    pooling = pooling,
    priors = priors,
    iter = iter,
    warmup = warmup,
    thin = thin,
    chains = chains,
    parallel_chains = parallel_chains,
    seed = seed,
    verbose = verbose,
    keep_latent = keep_latent
  )
}

#' @param y A \code{Surv(time, event)} object, 2-column matrix, or data frame.
#'
#' @export
#' @rdname pooling_surv
pooling_surv.data.frame <- function(
  x,
  y,
  pooling = "exnex",
  priors = list(),
  iter = 2000,
  warmup = 1000,
  thin = 1,
  chains = 1,
  parallel_chains = FALSE,
  group_col = NULL,
  seed = NULL,
  verbose = TRUE,
  keep_latent = FALSE,
  ...
) {
  .reject_extra_args(...)
  checkmate::assert_data_frame(x, min.rows = 1, min.cols = 1)

  if (!inherits(y, "Surv") && !is.data.frame(y) && !is.matrix(y)) {
    stop("`y` must be a Surv object, data frame, or matrix. Got ", class(y)[1L], ".", call. = FALSE)
  }

  validate_pooling(pooling)
  validate_args(priors, iter, warmup, thin, chains, parallel_chains, group_col, seed, verbose, keep_latent)

  if (nrow(x) != nrow(y)) {
    stop("Number of rows in predictors (", nrow(x), ") does not match outcomes (", nrow(y), ").", call. = FALSE)
  }

  if (is.null(group_col)) {
    group_col <- colnames(x)[1L]
  } else if (!group_col %in% colnames(x)) {
    stop("Column '", group_col, "' not found in predictors.", call. = FALSE)
  }

  outcome <- .split_outcome(y)
  cov_cols <- setdiff(colnames(x), group_col)
  cov_terms <- if (length(cov_cols) > 0L) paste0("`", cov_cols, "`") else character(0)
  molded <- .mold_covariates(cov_terms, x)

  pooling_surv_bridge(
    time = outcome$time,
    event = outcome$event,
    group = x[[group_col]],
    X = molded$X,
    blueprint = molded$blueprint,
    group_col = group_col,
    pooling = pooling,
    priors = priors,
    iter = iter,
    warmup = warmup,
    thin = thin,
    chains = chains,
    parallel_chains = parallel_chains,
    seed = seed,
    verbose = verbose,
    keep_latent = keep_latent
  )
}
