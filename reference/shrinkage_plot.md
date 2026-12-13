# Visualize shrinkage of group effects

Compares posterior estimates of \\\theta_j\\ against unpooled
Kaplan-Meier log-median survival per basket.

## Usage

``` r
shrinkage_plot(fit, level = 0.95, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- level:

  Credible-interval level (default `0.95`).

- ...:

  Unused.

## Value

Invisibly returns a data frame with `group`, `posterior_mean`,
`posterior_lwr`, `posterior_upr`, and `unpooled`. Requires `ggplot2`.

## Examples

``` r
# \donttest{
trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                    iter = 300, warmup = 150, chains = 2, verbose = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  shrinkage_plot(fit)
}

# }
```
