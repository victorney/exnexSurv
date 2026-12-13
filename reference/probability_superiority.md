# Posterior probability that one group beats another

Estimates the posterior probability that a survival summary for group
`a` exceeds the same summary for group `b`.

## Usage

``` r
probability_superiority(
  fit,
  a,
  b,
  function_of = "median",
  newdata = NULL,
  times = NULL,
  tmax = NULL,
  ...
)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- a:

  Group label (character/factor) or integer position in
  `fit$data$group_levels`.

- b:

  Second group label or integer position.

- function_of:

  Summary to compare: `"median"`, `"survival"` (alias `"S_t"`), or
  `"rmst"`.

- newdata:

  Optional two-row data frame (row 1 for `a`, row 2 for `b`). If `NULL`,
  covariates are set to zero.

- times:

  Positive scalar time when `function_of = "survival"`.

- tmax:

  Positive horizon when `function_of = "rmst"`.

- ...:

  Unused.

## Value

A named list with `prob`, `summary`, and `groups` (named character
vector `c(a = ..., b = ...)`).
