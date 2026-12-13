# Summarize posterior draws from a pooling_surv fit

Summarize posterior draws from a pooling_surv fit

## Usage

``` r
# S3 method for class 'pooling_surv'
summary(object, probs = c(0.05, 0.5, 0.95), pars = NULL, ...)
```

## Arguments

- object:

  A fitted `pooling_surv` object.

- probs:

  Quantiles to report. Default is `c(0.05, 0.5, 0.95)`.

- pars:

  Optional character vector of parameter names to subset.

- ...:

  Unused.

## Value

A data frame with posterior summaries and convergence diagnostics.
