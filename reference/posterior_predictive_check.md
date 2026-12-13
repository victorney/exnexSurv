# Posterior predictive survival curves

Simulates replicated datasets from the posterior distribution (using
each patient's observed covariates and censoring pattern), computes
Kaplan-Meier curves per basket, and overlays the replicated credible
band with the observed Kaplan-Meier curve.

## Usage

``` r
posterior_predictive_check(
  fit,
  times = NULL,
  n_replicates = 200,
  level = 0.95,
  plot = TRUE,
  seed = NULL,
  newdata = NULL,
  ...
)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- times:

  Evaluation times. Defaults to 100 points from 0 to
  `1.05 * max(fit$data$time)`.

- n_replicates:

  Number of posterior draws to simulate. Default is 200.

- level:

  Credible-interval level for the replicated band. Default is 0.95.

- plot:

  Should a `ggplot2` figure be drawn? Default is `TRUE`.

- seed:

  Optional integer seed for the predictive simulations.

- newdata:

  Deprecated; ignored because the check uses each patient's observed
  covariates.

- ...:

  Unused.

## Value

Invisibly returns a list with `posterior` (data frame: `group`, `time`,
`mean`, `lwr`, `upr`) and `observed` (data frame: `group`, `time`,
`surv`).

## Examples

``` r
# \donttest{
trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                    iter = 300, warmup = 150, chains = 2, verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  posterior_predictive_check(fit)
}

# }
```
