# Convergence diagnostics (R-hat and effective sample size)

Computes split rank-normalized R-hat, bulk ESS, and tail ESS for every
parameter of a fitted `pooling_surv` object using `posterior`.

## Usage

``` r
convergence_diagnostics(fit, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- ...:

  Unused.

## Value

A data frame with columns `parameter`, `rhat`, `ess_bulk`, and
`ess_tail`. Values are `NA` if `posterior` is not installed.

## Examples

``` r
trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                    iter = 300, warmup = 150, chains = 2, verbose = FALSE)
convergence_diagnostics(fit)
#>   parameter      rhat ess_bulk ess_tail
#> 1   theta_1 0.9980153 204.3631 220.4905
#> 2   theta_2 0.9983020 245.5335 206.2467
#> 3   theta_3 0.9996791 183.2989 216.8225
#> 4    sigma2 1.0153864 175.7049 190.6940
```
