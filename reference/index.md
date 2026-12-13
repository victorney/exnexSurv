# Package index

## Fitting

Fit a Bayesian pooling survival model: EXNEX (`pooling = "exnex"`),
complete pooling (`"complete"`), or no pooling (`"none"`).

- [`pooling_surv()`](https://victorney.github.io/exnexSurv/reference/pooling_surv.md)
  : Fit Bayesian Pooling Survival Models
- [`exnex_surv()`](https://victorney.github.io/exnexSurv/reference/exnex_surv.md)
  : Deprecated alias for EXNEX fitting
- [`Surv()`](https://victorney.github.io/exnexSurv/reference/reexports.md)
  : Objects exported from other packages

## Inference and model selection

Posterior summaries, survival curves, exchangeability checks, model
comparison, and simulation.

- [`survival_curves()`](https://victorney.github.io/exnexSurv/reference/survival_curves.md)
  : Survival curves from a pooling_surv fit
- [`plot(`*`<survival_exnex>`*`)`](https://victorney.github.io/exnexSurv/reference/plot.survival_exnex.md)
  : Plot survival curves from a pooling_surv fit
- [`median_survival()`](https://victorney.github.io/exnexSurv/reference/median_survival.md)
  : Posterior median survival time
- [`rmst()`](https://victorney.github.io/exnexSurv/reference/rmst.md) :
  Restricted mean survival time (RMST) from a pooling_surv fit
- [`compute_waic()`](https://victorney.github.io/exnexSurv/reference/compute_waic.md)
  : Pointwise log-likelihood and WAIC from a pooling_surv fit
- [`compare_waic()`](https://victorney.github.io/exnexSurv/reference/compare_waic.md)
  : Compare multiple pooling_surv fits by WAIC
- [`probability_superiority()`](https://victorney.github.io/exnexSurv/reference/probability_superiority.md)
  : Posterior probability that one group beats another
- [`rank_probabilities()`](https://victorney.github.io/exnexSurv/reference/rank_probabilities.md)
  : Posterior rank probabilities for each group
- [`exchangeability_probabilities()`](https://victorney.github.io/exnexSurv/reference/exchangeability_probabilities.md)
  : Posterior exchangeability probabilities for EXNEX fits
- [`convergence_diagnostics()`](https://victorney.github.io/exnexSurv/reference/convergence_diagnostics.md)
  : Convergence diagnostics (R-hat and effective sample size)
- [`simulate_data()`](https://victorney.github.io/exnexSurv/reference/simulate_data.md)
  : Simulate basket-trial log-normal survival data

## Model checking and visuals

Posterior predictive checks and shrinkage diagnostics for fitted
`pooling_surv` objects.

- [`posterior_predictive_check()`](https://victorney.github.io/exnexSurv/reference/posterior_predictive_check.md)
  : Posterior predictive survival curves
- [`shrinkage_plot()`](https://victorney.github.io/exnexSurv/reference/shrinkage_plot.md)
  : Visualize shrinkage of group effects

## Methods for fitted objects

Summarize, print, and plot fitted `pooling_surv` objects.

- [`summary(`*`<pooling_surv>`*`)`](https://victorney.github.io/exnexSurv/reference/summary.pooling_surv.md)
  : Summarize posterior draws from a pooling_surv fit
- [`print(`*`<pooling_surv>`*`)`](https://victorney.github.io/exnexSurv/reference/print.pooling_surv.md)
  : Print a pooling_surv fit
- [`plot(`*`<pooling_surv>`*`)`](https://victorney.github.io/exnexSurv/reference/plot.pooling_surv.md)
  : Plot parameter traces from a pooling_surv fit

## Internal functions

Internal C++ sampler; not exported.

- [`cpp_exnex_gibbs()`](https://victorney.github.io/exnexSurv/reference/cpp_exnex_gibbs.md)
  : Main Gibbs Sampler for EXNEX Survival Models
