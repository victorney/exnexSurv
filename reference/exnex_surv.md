# Deprecated alias for EXNEX fitting

\`exnex_surv()\` is deprecated in favour of \[pooling_surv()\]. It emits
a deprecation message and fits with \`pooling = "exnex"\`.

## Usage

``` r
exnex_surv(x, ...)
```

## Arguments

- x:

  A model formula or a data frame of predictors.

- ...:

  Additional arguments passed to methods (unused arguments raise an
  error).

## Value

An object of class \`pooling_surv\` with \`pooling = "exnex"\`.

## Examples

``` r
# \donttest{
d <- simulate_data(n = 20, K = 3, censoring_rate = 0.2, seed = 1)
fit <- exnex_surv(Surv(time, event) ~ group, data = d,
                  iter = 200, warmup = 100, verbose = FALSE)
#> exnex_surv() is deprecated; use pooling_surv() instead. Fitting with pooling = 'exnex'.
# }
```
