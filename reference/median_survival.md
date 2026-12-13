# Posterior median survival time

For the log-normal AFT model, median survival is \\t\_{\mathrm{med}} =
\exp(\eta)\\. Summarizes posterior draws of \\\exp(\eta)\\ per row of
`newdata` (or per basket at zero covariates when `newdata = NULL`).

## Usage

``` r
median_survival(fit, newdata = NULL, level = 0.95, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- newdata:

  Optional data frame with covariates and group column.

- level:

  Credible-interval level (default `0.95`).

- ...:

  Unused.

## Value

A `data.frame` with columns `group`, `median`, `lower`, and `upper`.
