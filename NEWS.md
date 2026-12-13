# exnexSurv 1.5.0

## New features

* `pooling_surv()` now preserves the original basket labels in `fit$data$group_levels`
  and the grouping column name in `fit$data$group_col`. Downstream functions
  (`survival_curves()`, `median_survival()`, `rmst()`, `probability_superiority()`,
  `rank_probabilities()`, `shrinkage_plot()`, and `posterior_predictive_check()`)
  use those labels directly instead of sorting group numbers as text, which
  previously scrambled groups once `K >= 10`.
* Added `keep_latent = FALSE` to `pooling_surv()`. When `TRUE` under
  `pooling = "exnex"`, `fit$latent` stores post-warmup draws of `z_1..z_K`,
  `mu`, and `tau2`. Use `exchangeability_probabilities(fit)` to get posterior
  exchangeability probabilities `Pr(Z_j = 1 | data)` per basket.
* `survival::Surv()` is now imported and reexported so users can call
  `Surv(time, event)` after `library(exnexSurv)` without loading `survival`.
* `summary.pooling_surv()` gains a `pars` filter and preserves fractional
  quantiles such as `q2.5` and `q97.5`.

## Bug fixes and breaking changes

* Factor and character covariates now work in both formula and data.frame
  interfaces, as well as `newdata` passed to `survival_curves()`,
  `median_survival()`, and `rmst()` via `hardhat::forge()`. Dot formulas
  (`~ .`), `factor(group)`, and one-basket fits (`K = 1`) work as expected;
  one-sided formulas and non-right-censored `Surv` objects raise clear errors.
* `survival_curves()`, `median_survival()`, and `rmst()` with `newdata = NULL`
  now return all `K` baskets instead of dropping baskets `2..K` with a warning.
  When `newdata` is supplied for multi-group fits, it must include the group column.
* `rmst()` now evaluates the exact closed-form log-normal integral rather than a
  trapezoidal grid (`grid_points` is deprecated and ignored).
* `posterior_predictive_check()` now simulates `n_replicates` posterior
  predictive datasets with each patient's observed covariates and censoring,
  returns `lwr` and `upr` bands, plots observed Kaplan-Meier steps with
  `geom_step()`, and handles 100%-censored or empty baskets.
* `shrinkage_plot()` handles baskets whose Kaplan-Meier median is not reached
  without dropping posterior intervals.
* `rank_probabilities()` handles `K = 1` cleanly and breaks ties at random
  (warning when `pooling = "complete"`).
* `compute_waic()` fixes pointwise `waic` values, uses sample variance (`S - 1`)
  for `p_waic`, fixes `se_elpd_waic`, and adds `se_waic`. `compare_waic()`
  checks that all models share the same data and adds `elpd_diff` and `se_diff`.
* `simulate_data()` now calibrates the uniform censoring bound via `uniroot()` so
  realized censoring tracks `censoring_rate`, honors `censor_upper` on its own,
  accepts a length-`K` vector for `theta`, and leaves `.Random.seed` untouched.
* `priors$p_mix` now allows boundary values `0` and `1`. Unknown prior names in
  `pooling_surv()` now raise an error with typo suggestions instead of being
  silently ignored, and unknown arguments in `...` are rejected.
* `print.pooling_surv()` defaults to `show_trace = FALSE`, avoiding unwanted
  `Rplots.pdf` files during inspection.
* Sequential `pooling_surv()` and `simulate_data()` calls restore `.Random.seed`,
  and `plot.pooling_surv()` restores the `bayesplot` color scheme.
* Parallel execution respects an already-active non-sequential `future::plan()`
  and caps automatic `multisession` workers at `availableCores(omit = 1)`.
* Fitted objects saved with `exnexSurv` 1.4.0 should be refitted with 1.5.0 so
  `group_levels`, `group_col`, and the covariate blueprint are present.

# exnexSurv 1.4.0

_Released 2026-09-12_

## New features

* `pooling_surv()` is the new general entry point for fitting Bayesian
  pooling models for right-censored log-normal survival data. It runs the
  same data-augmented Gibbs sampler under three pooling modes, selected
  with the new `pooling` argument:
  * `pooling = "exnex"` — the EXNEX hierarchy (default, as in previous
    releases);
  * `pooling = "complete"` — a single shared basket effect with prior
    `N(m_mu, v_mu)` (complete pooling);
  * `pooling = "none"` — independent basket effects with priors
    `N(m_nex_j, v_nex_j)` (no pooling).

## Deprecation (soft)

* `exnex_surv()` is deprecated in favour of `pooling_surv()`; it now emits
  a one-line deprecation message and forces `pooling = "exnex"`. All
  existing calls continue to work.
* Fitted objects are of class `"pooling_surv"`; all methods
  (`summary()`, `print()`, `plot()`, `survival_curves()`,
  `median_survival()`, `rmst()`, `probability_superiority()`,
  `compute_waic()`, `compare_waic()`) accept them.

## Other

* Priors that are irrelevant for the chosen `pooling` mode (e.g. `p_mix`
  under `"complete"` or `"none"`) now trigger a warning naming the ignored
  fields.
* `print()` output now labels the fitted pooling variant.
* New `thin` argument in `pooling_surv()`: keep every `thin`-th
  post-warmup draw (default `1`, keep all). Thinning reduces memory and
  posterior autocorrelation without changing the sampler.
* New `verbose` argument in `pooling_surv()` (default `TRUE`): a live
  progress bar (`progressr`) reports progress while the chains run;
  silenced with `verbose = FALSE`.
* `compare_waic()` now names rows with the argument names used in the call
  (e.g. `fit_exnex`) instead of the anonymous `fit1`/`fit2` labels; when no
  informative name is available it falls back to the fitted `pooling`
  variant.
* `parallel_chains` in `pooling_surv()` is now a logical flag:
  `TRUE` runs all chains concurrently on background sessions through the
  `future` framework (progress from workers is relayed to your console,
  so it works in RStudio too); `FALSE` (default) runs chains sequentially.
* With `verbose = TRUE`, a live progress bar (`progressr`) now updates
  while the chains run, in both sequential and parallel execution; the
  per-chain text lines were removed.
* New `convergence_diagnostics()` computes split R-hat, bulk ESS and tail
  ESS per parameter; `summary()`/`print()` now include these columns and a
  one-line convergence verdict automatically.
* New `rank_probabilities()` gives the posterior probability of each rank
  position per basket (median survival, `S(t_0)`, or RMST summaries).
* New `posterior_predictive_check()` overlays the posterior predictive mean
  survival curve with the observed Kaplan-Meier curve per basket.
* New `shrinkage_plot()` contrasts EXNEX posterior estimates against
  unpooled Kaplan-Meier medians to visualise partial pooling.

# exnexSurv 1.3.1

## Breaking changes

* `compute_waic()` and `compare_waic()` now return `se_elpd_waic` instead
  of `se_waic`, matching the convention of the `loo` package.
* `simulate_data()` replaces argument `n_each` with `n` (scalar or
  per-basket vector) and adds argument `K` (number of baskets).

## Bug fixes

* `simulate_data()` now actually uses the `n` argument; previously `n_each`
  was accepted but ignored in favour of a hard-coded size sequence.
* `survival_curves()` now emits a warning when more than one group exists
  in the fitted model but `newdata` is not supplied.
* `rmst()` now correctly defaults `tmax` to `max(fit$data$time)` instead
  of requiring it.
* `probability_superiority()` no longer returns a useless `level = NULL`
  element; its `newdata` handling is now consistent and better documented.

# exnexSurv 1.3.0

* New inference and model-selection tools (all in pure R, no changes to the
  validated C++ sampler):
  * `survival_curves()` computes posterior survival curves `S(t)` (with
    `plot.survival_exnex()` for plotting);
  * `median_survival()` returns posterior median survival times;
  * `rmst()` returns the restricted mean survival time up to a horizon;
  * `compute_waic()`/`compare_waic()` provide WAIC model comparison;
  * `probability_superiority()` estimates the posterior probability that one
    group beats another on median, survival probability, or RMST;
  * `simulate_data()` generates log-normal basket-trial datasets (with
    resistant baskets) for studies and examples.
* New vignette *Tools for Experimenters* covering these utilities.
