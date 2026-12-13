#' @noRd
.with_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(force(expr))
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

#' @noRd
.group_levels <- function(fit) {
  lv <- fit$data$group_levels
  if (is.null(lv)) {
    as.character(seq_len(fit$data$n_groups))
  } else {
    lv
  }
}

#' @noRd
.resolve_group_index <- function(fit, g, numeric_is_index = TRUE) {
  levels <- .group_levels(fit)
  K <- length(levels)

  if (is.numeric(g) && numeric_is_index) {
    checkmate::assert_integerish(g, lower = 1L, upper = K, any.missing = FALSE, min.len = 1L)
    return(as.integer(g))
  }

  if (is.factor(g)) {
    g <- as.character(g)
  }
  if (length(g) == 0L || anyNA(g)) {
    stop("Group values cannot be empty or NA.", call. = FALSE)
  }

  g_chr <- as.character(g)
  idx <- match(g_chr, levels)
  if (anyNA(idx)) {
    bad <- unique(g_chr[is.na(idx)])
    stop(
      "Unknown group(s): ", paste(bad, collapse = ", "),
      ". Valid groups: ", paste(levels, collapse = ", "), ".",
      call. = FALSE
    )
  }
  idx
}

#' @noRd
.eta_draws <- function(fit, grp_i, X) {
  draws <- fit$draws
  K <- fit$data$n_groups
  P <- fit$data$n_covariates
  theta_mat <- as.matrix(draws[, paste0("theta_", seq_len(K)), drop = FALSE])
  eta <- theta_mat[, grp_i, drop = FALSE]
  if (P > 0L) {
    beta_mat <- as.matrix(draws[, paste0("beta_", seq_len(P)), drop = FALSE])
    eta <- eta + tcrossprod(beta_mat, X)
  }
  eta
}

#' @noRd
.check_summary_args <- function(function_of, times, tmax) {
  if (function_of == "survival") {
    if (is.null(times)) {
      stop("`times` is required when function_of = \"survival\".", call. = FALSE)
    }
    checkmate::assert_number(times, lower = 0, finite = TRUE)
    if (times <= 0) {
      stop("`times` must be positive.", call. = FALSE)
    }
  }
  if (function_of == "rmst") {
    if (is.null(tmax)) {
      stop("`tmax` is required when function_of = \"rmst\".", call. = FALSE)
    }
    checkmate::assert_number(tmax, lower = 0, finite = TRUE)
    if (tmax <= 0) {
      stop("`tmax` must be positive.", call. = FALSE)
    }
  }
}

#' @noRd
.rmst_lognormal <- function(eta, sigma, tmax) {
  z <- (log(tmax) - eta) / sigma
  tmax * stats::pnorm(z, lower.tail = FALSE) +
    exp(eta + 0.5 * sigma^2 + stats::pnorm(z - sigma, log.p = TRUE))
}

#' @noRd
.mold_covariates <- function(term_labels, data) {
  if (length(term_labels) == 0L) {
    return(list(
      X = matrix(numeric(0), nrow = nrow(data), ncol = 0L),
      blueprint = NULL
    ))
  }
  m <- hardhat::mold(
    stats::reformulate(term_labels),
    data,
    blueprint = hardhat::default_formula_blueprint(intercept = TRUE)
  )
  X <- as.matrix(m$predictors)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  list(X = X, blueprint = m$blueprint)
}

#' @noRd
.split_outcome <- function(y) {
  if (inherits(y, "Surv")) {
    if (!identical(attr(y, "type"), "right") || ncol(y) != 2L) {
      stop("Only right-censored outcomes, Surv(time, event), are supported.", call. = FALSE)
    }
    mat <- unclass(y)
    return(list(time = as.numeric(mat[, 1L]), event = as.numeric(mat[, 2L])))
  }
  if (is.matrix(y)) {
    if (ncol(y) != 2L) {
      stop("Outcome matrix must have 2 columns (time and event).", call. = FALSE)
    }
    return(list(time = as.numeric(y[, 1L]), event = as.numeric(y[, 2L])))
  }
  if (is.data.frame(y) && ncol(y) >= 2L) {
    return(list(time = as.numeric(y[[1L]]), event = as.numeric(y[[2L]])))
  }
  stop(
    "Outcome must contain time and event status. ",
    "Use `Surv(time, event)` on the left-hand side of the formula.",
    call. = FALSE
  )
}

#' @noRd
.reject_extra_args <- function(...) {
  dots <- list(...)
  if (length(dots) > 0L) {
    nms <- names(dots)
    if (is.null(nms)) nms <- rep("", length(dots))
    lbl <- ifelse(nzchar(nms), nms, paste0("..", seq_along(dots)))
    stop("Unknown argument(s): ", paste(lbl, collapse = ", "), ".", call. = FALSE)
  }
}
