# Plot survival curves from a pooling_surv fit

Draws posterior median survival curves with credible bands. Requires
`ggplot2`.

## Usage

``` r
# S3 method for class 'survival_exnex'
plot(x, ...)
```

## Arguments

- x:

  An object of class `survival_exnex` returned by
  [`survival_curves()`](https://victorney.github.io/exnexSurv/reference/survival_curves.md).

- ...:

  Unused.

## Value

Invisibly returns `x`.
