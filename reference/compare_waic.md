# Compare multiple pooling_surv fits by WAIC

Computes
[`compute_waic()`](https://victorney.github.io/exnexSurv/reference/compute_waic.md)
for each fit, checks that all fits use the same data, and returns a
comparison table sorted by ascending WAIC.

## Usage

``` r
compare_waic(..., digit = 2)
```

## Arguments

- ...:

  Two or more fitted `pooling_surv` objects.

- digit:

  Number of decimal places for numeric columns. Default is 2.

## Value

A `data.frame` with columns `model`, `waic`, `se_waic`, `elpd_waic`,
`elpd_diff`, `se_diff`, `p_waic`, and `lpd`.
