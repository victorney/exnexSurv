# Pointwise log-likelihood and WAIC from a pooling_surv fit

Computes the Watanabe-Akaike Information Criterion (WAIC) for a fitted
`pooling_surv` model from posterior draws of the pointwise
log-likelihood \\\log p(y_i \mid \theta^{(s)})\\.

## Usage

``` r
compute_waic(fit, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- ...:

  Unused.

## Value

A named list with elements `waic`, `se_waic`, `se_elpd_waic`, `lpd`,
`p_waic`, `elpd_waic`, and `pointwise` (an `n` by 4 matrix with columns
`lpd`, `p_waic`, `elpd_waic`, `waic`).
