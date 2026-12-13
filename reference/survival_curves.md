# Survival curves from a pooling_surv fit

Computes posterior survival curves \\S(t) = \Pr(T \> t)\\ for a
log-normal AFT fit: \$\$S(t) = 1 - \Phi\\\left(\frac{\log t -
\eta}{\sigma}\right),\$\$ where \\\eta = \theta\_{g\[i\]} + X_i^{\mathsf
T}\beta\\.

## Usage

``` r
survival_curves(fit, newdata = NULL, times = NULL, level = 0.95, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- newdata:

  Optional data frame of covariates and a group column (matching the
  group column used when fitting).

- times:

  Optional numeric vector of evaluation times. Defaults to a 100-point
  grid from 0 to `max(fit$data$time)`.

- level:

  Credible-interval level (default `0.95`).

- ...:

  Unused.

## Value

An object of class `survival_exnex` (a data frame) with columns `time`,
`median`, `lower`, `upper`, and `group`.

## Details

When `newdata = NULL`, evaluates all \\K\\ baskets at covariates equal
to zero. When `newdata` is supplied, each row is evaluated at its own
group and covariates.
