# Fit Bayesian Pooling Survival Models

Fits Bayesian models for right-censored log-normal survival data in
basket trials using a data-augmented Gibbs sampler. For patient \\i\\,
the model is \$\$\log T_i = \theta\_{g\[i\]} + X_i^{\mathsf T}\beta +
\varepsilon_i,\quad \varepsilon_i\sim\mathcal N(0,\sigma^2),\$\$ and
`pooling` selects the prior on the basket effects \\\theta_j\\:

- `"exnex"` (default):

  EXNEX mixture hierarchy, \$\$\theta_j\mid Z_j\sim Z_j\\\mathcal
  N(\mu,\tau^2) +(1-Z_j)\\\mathcal N(m\_{0j},v\_{0j}),\quad
  Z_j\sim\mathrm{Bern}(p\_{\mathrm{exch},j}),\$\$ letting each basket
  borrow strength from the exchangeable component \\\mathcal
  N(\mu,\tau^2)\\ or fall back to its own non-exchangeable prior
  \\\mathcal N(m\_{0j},v\_{0j})\\.

- `"complete"`:

  complete pooling: one shared basket effect \\\theta_j=\theta\\ with
  prior \\\theta\sim\mathcal N(m\_{\mu},v\_{\mu})\\.

- `"none"`:

  no pooling: independent basket effects \\\theta_j\sim\mathcal
  N(m\_{0j},v\_{0j})\\ for \\j=1,\dots,K\\.

The first variable on the right-hand side of the formula (or
`group_col`) defines the basket assignment. Other predictors become
columns of \\X\\, with factor and character covariates dummy-coded via
reference contrasts.

## Usage

``` r
pooling_surv(x, ...)

# Default S3 method
pooling_surv(x, ...)

# S3 method for class 'formula'
pooling_surv(
  formula,
  data,
  pooling = "exnex",
  priors = list(),
  iter = 2000,
  warmup = 1000,
  thin = 1,
  chains = 1,
  parallel_chains = FALSE,
  group_col = NULL,
  seed = NULL,
  verbose = TRUE,
  keep_latent = FALSE,
  ...
)

# S3 method for class 'data.frame'
pooling_surv(
  x,
  y,
  pooling = "exnex",
  priors = list(),
  iter = 2000,
  warmup = 1000,
  thin = 1,
  chains = 1,
  parallel_chains = FALSE,
  group_col = NULL,
  seed = NULL,
  verbose = TRUE,
  keep_latent = FALSE,
  ...
)
```

## Arguments

- x:

  A model formula or a data frame of predictors.

- ...:

  Additional arguments passed to methods (unused arguments raise an
  error).

- formula:

  Two-sided formula `Surv(time, event) ~ group + covariates`. The first
  right-hand-side variable is the basket assignment unless `group_col`
  is given.

- data:

  Data frame containing the formula variables.

- pooling:

  Pooling mode: `"exnex"` (default), `"complete"`, or `"none"`.

- priors:

  Optional named list of prior hyperparameters. Supported fields:
  `a_sigma`, `b_sigma` (inverse-Gamma shape and scale for \\\sigma^2\\);
  `a_tau`, `b_tau` (inverse-Gamma for \\\tau^2\\); `p_mix` (EXNEX
  mixture weight in `[0, 1]`); `m_mu`, `v_mu` (prior mean and variance
  for \\\mu\\, or the shared effect under `"complete"`); `m_nex`,
  `v_nex` (prior mean and variance for the non-exchangeable component,
  or independent effects under `"none"`); and `v_beta` (prior variance
  for \\\beta\\). `p_mix`, `m_nex`, and `v_nex` accept a scalar or a
  length-K vector. Defaults are inverse-Gamma(2, 2), `p_mix = 0.5`,
  `m_mu = 0`, `v_mu = 1e4`, `m_nex = 0`, `v_nex = 1e4`, and
  `v_beta = 1e4`. Unknown prior names raise an error; valid priors
  unused in the selected `pooling` mode raise a warning.

- iter:

  Total MCMC iterations per chain. Default is 2000.

- warmup:

  Warmup iterations discarded per chain. Default is 1000. Each chain
  keeps `ceiling((iter - warmup) / thin)` draws.

- thin:

  Thinning interval applied after warmup. Default is 1.

- chains:

  Number of MCMC chains. Default is 1.

- parallel_chains:

  If `TRUE`, run chains concurrently via `future`. Default is `FALSE`.

- group_col:

  Column name for the basket/group variable. When `NULL`, defaults to
  the first right-hand-side variable (formula interface) or first column
  of `x` (data.frame interface).

- seed:

  Optional integer seed for reproducibility.

- verbose:

  If `TRUE` (default), show a `progressr` progress bar.

- keep_latent:

  If `TRUE` and `pooling = "exnex"`, store draws of `z_1..z_K`, `mu`,
  and `tau2` in `fit$latent`. Default is `FALSE`.

- y:

  A `Surv(time, event)` object, 2-column matrix, or data frame.

## Value

An object of class `pooling_surv` with components:

- draws:

  Data frame of post-warmup draws (`theta_1..theta_K`, `beta_1..beta_P`,
  `sigma2`). Under `pooling = "complete"`, all `theta_*` columns match
  the shared effect.

- latent:

  When `keep_latent = TRUE` and `pooling = "exnex"`, a data frame of
  draws for `z_1..z_K`, `mu`, and `tau2`; otherwise `NULL`.

- data:

  Processed data list (`time`, `event`, `group`, `group_levels`,
  `group_col`, `X`, `n`, `n_groups`, `n_covariates`, `cov_names`,
  `chain_seeds`).

- pooling:

  Selected pooling mode.

- priors:

  User-supplied prior overrides.

- resolved_priors:

  Full list of prior values used by the sampler.

- iter, warmup, thin, chains:

  MCMC settings.

- blueprint:

  Covariate `hardhat` blueprint used for `newdata`, or `NULL` when there
  are no covariates.

## Examples

``` r
set.seed(1)
d <- simulate_data(n = 30, K = 3, beta = 0.5, sigma = 0.6,
                   censoring_rate = 0.25, seed = 1)

fit <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d,
  priors = list(p_mix = 0.7),
  iter = 300, warmup = 150, chains = 1, verbose = FALSE
)
print(fit)
#> <pooling_surv model>
#> Pooling: exnex 
#> Draws: 150 total post-warmup samples
#>        150 post-warmup samples per chain
#> Groups: 3 | Covariates: 1 
#> MCMC: iter = 300 , warmup = 150 , thin = 1 , chains = 1 
#> 
#>  parameter         mean         sd         q05          q50       q95      rhat
#>    theta_1 -0.007567275 0.11049392 -0.17471859 -0.008252183 0.1666599 0.9957728
#>    theta_2 -0.124689925 0.12755062 -0.34510809 -0.119881805 0.0701842 0.9960446
#>    theta_3  0.117780103 0.12789336 -0.08796158  0.115926443 0.3251702 0.9941797
#>     beta_1  0.439144532 0.08685285  0.29925632  0.447380756 0.5698618 1.0283402
#>     sigma2  0.380737668 0.06513846  0.28631268  0.374582923 0.5029278 0.9987788
#>   ess_bulk  ess_tail
#>   64.30293  98.38366
#>  123.85990 100.59847
#>  102.73454 107.71029
#>  125.35853 174.66342
#>  100.70624 125.69080
#> 
#> Convergence: max R-hat = 1.03 | min ESS = 64.3 (consider longer chains or more warmup)
summary(fit)
#>   parameter         mean         sd         q05          q50       q95
#> 1   theta_1 -0.007567275 0.11049392 -0.17471859 -0.008252183 0.1666599
#> 2   theta_2 -0.124689925 0.12755062 -0.34510809 -0.119881805 0.0701842
#> 3   theta_3  0.117780103 0.12789336 -0.08796158  0.115926443 0.3251702
#> 4    beta_1  0.439144532 0.08685285  0.29925632  0.447380756 0.5698618
#> 5    sigma2  0.380737668 0.06513846  0.28631268  0.374582923 0.5029278
#>        rhat  ess_bulk  ess_tail
#> 1 0.9957728  64.30293  98.38366
#> 2 0.9960446 123.85990 100.59847
#> 3 0.9941797 102.73454 107.71029
#> 4 1.0283402 125.35853 174.66342
#> 5 0.9987788 100.70624 125.69080

fit_complete <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d, pooling = "complete",
  iter = 300, warmup = 150, chains = 1, verbose = FALSE
)
fit_none <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d, pooling = "none",
  iter = 300, warmup = 150, chains = 1, verbose = FALSE
)
```
