# Main Gibbs Sampler for EXNEX Survival Models

Runs the data-augmented Gibbs sampler for Bayesian right-censored
log-normal survival models with optional covariates.

## Usage

``` r
cpp_exnex_gibbs(
  time,
  event,
  group,
  X,
  priors,
  pooling,
  verbose,
  iter,
  warmup,
  thin,
  chains,
  chain_label,
  progress_hook = NULL,
  keep_latent = FALSE
)
```

## Arguments

- time:

  Positive finite follow-up times (length n).

- event:

  Event indicators (0 or 1, length n).

- group:

  Integer group ids from 1 to K (length n).

- X:

  Covariate matrix (n x P); can have 0 columns.

- priors:

  Optional named list of prior hyperparameters. Supported fields:
  `a_sigma`, `b_sigma`, `a_tau`, `b_tau`, `p_mix` (in \[0, 1\]), `m_mu`,
  `v_mu`, `m_nex`, `v_nex`, and `v_beta`. `p_mix`, `m_nex`, and `v_nex`
  can be scalar or length K.

- pooling:

  One of `"exnex"`, `"complete"`, or `"none"`.

- verbose:

  If `TRUE`, print progress every 10% of iterations (or pass lines to
  `progress_hook`).

- iter:

  Total MCMC iterations.

- warmup:

  Warmup iterations to discard.

- thin:

  Keep every `thin`-th post-warmup draw.

- chains:

  Number of chains (kept for interface metadata).

- chain_label:

  Optional chain label for progress messages.

- progress_hook:

  Optional R callback taking one progress string.

- keep_latent:

  If `TRUE` and `pooling == "exnex"`, also return post-warmup draws of
  `z_1..z_K`, `mu`, and `tau2`.

## Value

List with `draws`, `latent` (or `NULL`), `priors`, `iter`, `warmup`,
`thin`, `chains`, and `diagnostics`.
