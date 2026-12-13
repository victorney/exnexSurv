# Posterior exchangeability probabilities for EXNEX fits

Computes \\\Pr(Z_j = 1 \mid D)\\, the posterior probability that each
basket belongs to the exchangeable component rather than its
non-exchangeable prior. Requires fitting with `pooling = "exnex"` and
`keep_latent = TRUE`.

## Usage

``` r
exchangeability_probabilities(fit)
```

## Arguments

- fit:

  A fitted `pooling_surv` object with `fit$latent` stored.

## Value

A `data.frame` with columns `group`, `n` (sample size in each basket),
and `prob_exchangeable`.

## Examples

``` r
d <- simulate_data(n = 25, K = 4, outlier_baskets = 4, resist_delta = -2.0,
                   censoring_rate = 0.25, seed = 10)
fit <- pooling_surv(Surv(time, event) ~ group, data = d,
                    iter = 300, warmup = 150, chains = 1,
                    keep_latent = TRUE, verbose = FALSE)
exchangeability_probabilities(fit)
#>   group  n prob_exchangeable
#> 1     1 25         0.9733333
#> 2     2 25         0.9800000
#> 3     3 25         0.9800000
#> 4     4 25         0.9866667
```
