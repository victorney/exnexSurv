# Posterior rank probabilities for each group

Ranks the groups at every posterior draw by median survival, survival at
`times`, or RMST up to `tmax`, and returns the frequency of each rank.
Ties are broken at random.

## Usage

``` r
rank_probabilities(
  fit,
  newdata = NULL,
  function_of = "median",
  times = NULL,
  tmax = NULL,
  ...
)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- newdata:

  Optional data frame with one row per group giving covariates for
  evaluation. If `NULL`, covariates are zero.

- function_of:

  One of `"median"`, `"survival"` (alias `"S_t"`), or `"rmst"`.

- times:

  Positive scalar time when `function_of = "survival"`.

- tmax:

  Positive horizon when `function_of = "rmst"`.

- ...:

  Unused.

## Value

A data frame with columns `group`, `rank`, and `prob`. Rank 1 is the
largest summary value.

## Examples

``` r
trial_data <- simulate_data(n = 30, K = 3, censoring_rate = 0.3, seed = 2719)
fit <- pooling_surv(Surv(time, event) ~ group, data = trial_data,
                    iter = 300, warmup = 150, chains = 2, verbose = FALSE)
rank_probabilities(fit)
#>   group rank      prob
#> 1     1    1 0.2333333
#> 2     2    1 0.1066667
#> 3     3    1 0.6600000
#> 4     1    2 0.4500000
#> 5     2    2 0.3300000
#> 6     3    2 0.2200000
#> 7     1    3 0.3166667
#> 8     2    3 0.5633333
#> 9     3    3 0.1200000
```
