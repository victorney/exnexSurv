# Restricted mean survival time (RMST) from a pooling_surv fit

Computes the restricted mean survival time up to horizon `tmax` using
the closed-form log-normal integral: \$\$\int_0^{t\_{\max}} S(t)\\dt =
t\_{\max}\\\big(1 - \Phi(z)\big) + \exp(\eta + \sigma^2/2)\\\Phi(z -
\sigma), \quad z = \frac{\log t\_{\max} - \eta}{\sigma}.\$\$

## Usage

``` r
rmst(fit, tmax = NULL, newdata = NULL, level = 0.95, grid_points = NULL, ...)
```

## Arguments

- fit:

  A fitted `pooling_surv` object.

- tmax:

  Positive scalar horizon. Defaults to `max(fit$data$time)`.

- newdata:

  Optional data frame with covariates and group column.

- level:

  Credible-interval level (default `0.95`).

- grid_points:

  Deprecated; ignored because RMST is now exact.

- ...:

  Unused.

## Value

A `data.frame` with columns `group`, `rmst`, `lower`, and `upper`.
