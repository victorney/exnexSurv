# Simulate basket-trial log-normal survival data

Generates synthetic data from the log-normal AFT model used by
`exnexSurv`: \$\$\log T_i = \theta\_{g\[i\]} + X_i^\top\beta +
\varepsilon_i,\qquad \varepsilon_i\sim\mathcal N(0,\sigma^2).\$\$

## Usage

``` r
simulate_data(
  n = 30,
  K = 9,
  beta = c(0.5, -0.2),
  sigma = 1.2,
  outlier_baskets = NULL,
  resist_delta = -0.8,
  censoring_rate = NULL,
  censor_upper = NULL,
  theta = 0,
  seed = NULL
)
```

## Arguments

- n:

  Patients per basket: a scalar (replicated across `K` baskets) or an
  integer vector of length `K`.

- K:

  Number of baskets (default `9`).

- beta:

  Numeric vector of covariate effects.

- sigma:

  Residual standard deviation (default `1.2`).

- outlier_baskets:

  Optional integer vector of basket indices shifted by `resist_delta`
  (used when `theta` is a scalar).

- resist_delta:

  Additive shift applied to `outlier_baskets` (default `-0.8`).

- censoring_rate:

  Target censoring proportion in `[0, 0.99]` achieved by solving for the
  uniform censoring upper bound. If `NULL` or `0` (and
  `censor_upper = NULL`), no censoring is applied.

- censor_upper:

  Optional upper bound for `Uniform(0, censor_upper)` censoring.
  Overrides `censoring_rate` if both are given.

- theta:

  Scalar baseline location for healthy baskets, or a numeric vector of
  length `K` giving exact basket locations.

- seed:

  Optional integer seed (does not alter the caller's RNG state).

## Value

A `data.frame` with columns `time`, `event`, `group` (a factor), and
`x1`, ... per entry in `beta`, with attributes `true_theta`,
`true_beta`, `true_sigma`, and `censor_upper`.
