# exnexSurv

<!-- badges: start -->
[![R-CMD-check](https://github.com/victorney/exnexSurv/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/victorney/exnexSurv/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Fast Bayesian pooling survival analysis for basket trials via Rcpp Gibbs sampling
and data augmentation. The `pooling` argument of `pooling_surv()` selects between
the **EX**changeable-**N**on-**EX**changeable (EXNEX) hierarchy (`pooling = "exnex"`),
complete pooling (`pooling = "complete"`), and no pooling (`pooling = "none"`).

Under EXNEX, each basket's log-location effect comes from either a shared
exchangeable component or a basket-specific non-exchangeable prior, selected by
a latent indicator `Z_j`. Censored event times are imputed from their
truncated-Normal conditional distribution, keeping every full conditional conjugate.
The sampler runs in C++ via RcppArmadillo, about 25 times faster than a
marginalized Stan implementation on the paper's simulation study.

## Installation

```r
install.packages("exnexSurv")

# or the development version from GitHub
pak::pak("victorney/exnexSurv")
```

## Quick example

```r
library(exnexSurv)

d <- simulate_data(
  n = 30, K = 4, beta = 0.5, sigma = 0.7,
  outlier_baskets = 4, resist_delta = -1.5,
  censoring_rate = 0.25, seed = 1
)
levels(d$group) <- c("NSCLC", "Melanoma", "Breast", "Colorectal")

fit <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d,
  iter = 2000, warmup = 1000, chains = 2,
  parallel_chains = TRUE, keep_latent = TRUE,
  seed = 1
)

print(fit)
exchangeability_probabilities(fit)
```
