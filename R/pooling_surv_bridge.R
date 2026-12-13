#' @noRd
pooling_surv_bridge <- function(
  time,
  event,
  group,
  X,
  blueprint,
  group_col,
  pooling,
  priors,
  iter,
  warmup,
  thin,
  chains,
  parallel_chains,
  seed = NULL,
  verbose = TRUE,
  keep_latent = FALSE
) {
  n <- length(time)
  checkmate::assert_numeric(time, len = n, finite = TRUE, any.missing = FALSE)
  checkmate::assert_numeric(event, len = n, any.missing = FALSE)

  if (!all(time > 0)) {
    stop("All survival times must be positive.", call. = FALSE)
  }
  if (!all(event %in% c(0, 1))) {
    stop("Event status must be 0 (censored) or 1 (observed).", call. = FALSE)
  }

  if (is.list(group) && !inherits(group, "factor")) {
    stop(
      "group_col data is a list but not a factor. Got: ",
      class(group)[1L],
      call. = FALSE
    )
  }
  if (length(group) != n) {
    stop("Group variable length (", length(group), ") does not match outcome (", n, ").", call. = FALSE)
  }
  if (anyNA(group)) {
    stop("Group variable contains missing values.", call. = FALSE)
  }

  group_factor <- if (is.factor(group)) group else factor(group)
  used_levels <- unique(as.character(group_factor))
  dropped <- setdiff(levels(group_factor), used_levels)
  if (length(dropped) > 0L) {
    warning(
      "Dropping empty group level(s): ", paste(dropped, collapse = ", "), ".",
      call. = FALSE
    )
    group_factor <- droplevels(group_factor)
  }

  group_levels <- levels(group_factor)
  group_vec <- as.integer(group_factor)
  n_groups <- length(group_levels)
  checkmate::assert_int(n_groups, lower = 1)

  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  cov_names <- if (ncol(X) > 0L) colnames(X) else character(0)

  if (nrow(X) != n) {
    stop(
      "Covariate matrix has ", nrow(X),
      " rows but outcome has ", n, " rows.",
      call. = FALSE
    )
  }
  if (anyNA(X)) {
    stop(
      "Covariate matrix contains missing values. ",
      "Remove or impute them before fitting (e.g. na.omit()).",
      call. = FALSE
    )
  }
  if (!all(is.finite(X))) {
    stop("Covariate matrix contains non-finite values.", call. = FALSE)
  }

  n_covariates <- ncol(X)
  checkmate::assert_int(n_covariates, lower = 0)

  store_latent <- isTRUE(keep_latent)
  if (store_latent && pooling != "exnex") {
    warning('keep_latent only applies to pooling = "exnex"; ignoring it.', call. = FALSE)
    store_latent <- FALSE
  }

  .warn_ignored_priors(priors, pooling)

  cpp_data <- list(
    time = time,
    event = event,
    group = group_vec,
    X = X,
    n = n,
    n_groups = n_groups,
    n_covariates = n_covariates
  )

  chain_seeds <- .make_chain_seeds(chains = chains, seed = seed)

  chain_runs <- if (chains == 1L || !parallel_chains) {
    run_chains <- function(progressor = NULL) {
      lapply(seq_len(chains), function(chain_id) {
        hook <- if (!is.null(progressor)) function(msg) progressor(msg) else NULL
        .run_single_chain_pooling(
          cpp_data = cpp_data,
          priors = priors,
          pooling = pooling,
          iter = iter,
          warmup = warmup,
          thin = thin,
          seed = chain_seeds[chain_id],
          chain_label = as.character(chain_id),
          verbose = FALSE,
          progress_hook = hook,
          keep_latent = store_latent
        )
      })
    }
    if (verbose) {
      progressr::with_progress(
        run_chains(progressr::progressor(steps = 10L * chains)),
        enable = TRUE
      )
    } else {
      run_chains()
    }
  } else {
    .run_chains_parallel_pooling(
      cpp_data = cpp_data,
      priors = priors,
      pooling = pooling,
      verbose = verbose,
      iter = iter,
      warmup = warmup,
      thin = thin,
      chains = chains,
      chain_seeds = chain_seeds,
      keep_latent = store_latent
    )
  }

  draws <- do.call(rbind, lapply(chain_runs, `[[`, "draws"))
  rownames(draws) <- NULL
  if (!is.data.frame(draws)) {
    draws <- as.data.frame(draws)
  }
  checkmate::assert_data_frame(draws, min.rows = 1, min.cols = 1)

  latent <- NULL
  if (store_latent) {
    latent <- do.call(rbind, lapply(chain_runs, `[[`, "latent"))
    rownames(latent) <- NULL
    if (!is.data.frame(latent)) {
      latent <- as.data.frame(latent)
    }
  }

  chain_diagnostics <- lapply(chain_runs, `[[`, "diagnostics")

  clean_data <- list(
    time = time,
    event = event,
    group = group_vec,
    group_levels = group_levels,
    group_col = group_col,
    X = X,
    n = n,
    n_groups = n_groups,
    n_covariates = n_covariates,
    cov_names = cov_names,
    chain_seeds = chain_seeds
  )

  new_pooling_surv(
    draws = draws,
    data = clean_data,
    pooling = pooling,
    priors = priors,
    resolved_priors = chain_diagnostics[[1L]]$resolved_priors,
    iter = iter,
    warmup = warmup,
    thin = thin,
    chains = chains,
    blueprint = blueprint,
    latent = latent
  )
}

#' @noRd
.warn_ignored_priors <- function(priors, pooling) {
  known <- c(
    "a_sigma", "b_sigma", "a_tau", "b_tau", "p_mix",
    "m_mu", "v_mu", "m_nex", "v_nex", "v_beta"
  )
  used <- switch(pooling,
    exnex = known,
    complete = c("a_sigma", "b_sigma", "m_mu", "v_mu", "v_beta"),
    none = c("a_sigma", "b_sigma", "m_nex", "v_nex", "v_beta")
  )

  supplied <- names(priors)
  if (length(priors) > 0L && (is.null(supplied) || any(!nzchar(supplied)))) {
    stop("All elements in `priors` must be named.", call. = FALSE)
  }

  unknown <- setdiff(supplied, known)
  if (length(unknown) > 0L) {
    bad <- unknown[1L]
    guess <- agrep(bad, known, max.distance = 0.3, value = TRUE)
    if (length(guess) > 0L) {
      stop("Unknown prior '", bad, "'. Did you mean '", guess[1L], "'?", call. = FALSE)
    }
    stop(
      "Unknown prior(s): ", paste0("'", unknown, "'", collapse = ", "),
      ". Valid priors are: ", paste(known, collapse = ", "), ".",
      call. = FALSE
    )
  }

  ignored <- setdiff(supplied, used)
  if (length(ignored) > 0L) {
    warning(
      "Priors ", paste0("'", ignored, "'", collapse = ", "),
      " were specified but are ignored with pooling = \"", pooling, "\".",
      call. = FALSE
    )
  }
}

#' @noRd
.make_chain_seeds <- function(chains, seed = NULL) {
  .with_seed(seed, sample.int(.Machine$integer.max, size = chains, replace = FALSE))
}

#' @noRd
.wrap_progress_hook <- function(hook) {
  function(msg) {
    # progressr draws random condition ids; keep the worker RNG stream untouched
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
    hook(msg)
    invisible(NULL)
  }
}

#' @noRd
.run_single_chain_pooling <- function(
  cpp_data,
  priors,
  pooling,
  iter,
  warmup,
  seed,
  thin = 1L,
  verbose = TRUE,
  chain_label = "",
  progress_hook = NULL,
  rng_kind = NULL,
  keep_latent = FALSE
) {
  # Pin the RNG kind on future workers so sequential and parallel runs match
  if (!is.null(rng_kind)) {
    old_kind <- RNGkind()
    on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
    do.call(RNGkind, as.list(rng_kind))
  }

  out <- .with_seed(seed, {
    cpp_exnex_gibbs(
      time = cpp_data$time,
      event = cpp_data$event,
      group = cpp_data$group,
      X = cpp_data$X,
      priors = priors,
      pooling = pooling,
      verbose = verbose,
      iter = iter,
      warmup = warmup,
      thin = thin,
      chains = 1L,
      chain_label = chain_label,
      progress_hook = if (is.null(progress_hook)) NULL else .wrap_progress_hook(progress_hook),
      keep_latent = keep_latent
    )
  })

  list(
    draws = as.data.frame(out$draws),
    latent = if (is.null(out$latent)) NULL else as.data.frame(out$latent),
    diagnostics = out$diagnostics
  )
}

#' @noRd
.run_chains_parallel_pooling <- function(
  cpp_data,
  priors,
  pooling,
  verbose,
  iter,
  warmup,
  thin,
  chains,
  chain_seeds,
  keep_latent = FALSE
) {
  old_plan <- future::plan()
  old_rng_misuse <- getOption("future.rng.onMisuse")
  on.exit({
    future::plan(old_plan)
    options(future.rng.onMisuse = old_rng_misuse)
  }, add = TRUE)

  if (inherits(old_plan, "sequential")) {
    avail <- suppressWarnings(future::availableCores(omit = 1L))
    workers <- max(1L, min(as.integer(chains), as.integer(avail)))
    future::plan(future::multisession, workers = workers)
  }
  options(future.rng.onMisuse = "ignore")

  master_rng_kind <- RNGkind()

  relay_chains <- function(progressor = NULL) {
    future.apply::future_lapply(
      X = seq_len(chains),
      FUN = function(chain_id, cpp_data, priors, pooling, iter, warmup, thin,
                     chain_seeds, master_rng_kind, progressor, keep_latent) {
        hook <- if (!is.null(progressor)) function(msg) progressor(msg) else NULL
        .run_single_chain_pooling(
          cpp_data = cpp_data,
          priors = priors,
          pooling = pooling,
          iter = iter,
          warmup = warmup,
          thin = thin,
          seed = chain_seeds[chain_id],
          verbose = FALSE,
          chain_label = as.character(chain_id),
          progress_hook = hook,
          rng_kind = master_rng_kind,
          keep_latent = keep_latent
        )
      },
      cpp_data = cpp_data,
      priors = priors,
      pooling = pooling,
      iter = iter,
      warmup = warmup,
      thin = thin,
      chain_seeds = chain_seeds,
      master_rng_kind = master_rng_kind,
      progressor = progressor,
      keep_latent = keep_latent
    )
  }

  if (verbose) {
    progressr::with_progress(
      relay_chains(progressr::progressor(steps = 10L * chains)),
      enable = TRUE
    )
  } else {
    relay_chains()
  }
}
