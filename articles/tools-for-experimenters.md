# Tools for Experimenters

Beyond fitting, `exnexSurv` provides a small set of inference and
model-selection utilities that operate directly on the posterior draws
already stored in a fitted `pooling_surv` object. This vignette walks
through each of them using a small simulated example.

## A quick simulated example

We first generate a basket-trial dataset with
[`simulate_data()`](https://victorney.github.io/exnexSurv/reference/simulate_data.md).
By default it creates `K = 9` baskets with `n = 30` patients each, a
single covariate, and lets us flag some baskets as “resistant” (their
location is shifted away from the healthy population), which is the
setting EXNEX is built for.

``` r

library(exnexSurv)

set.seed(42)
d <- simulate_data(
  n = 20,
  beta = 0.5,
  sigma = 1.1,
  outlier_baskets = c(2, 8),
  resist_delta = -1.0,
  censoring_rate = 0.3,
  seed = 1
)

head(d)
#>        time event group         x1
#> 1 0.2821313     1     1 -0.3053884
#> 2 0.2112690     0     1  1.5117812
#> 3 1.7214492     1     1  0.3898432
#> 4 0.2983430     1     1 -0.6212406
#> 5 0.7498309     1     1 -2.2146999
#> 6 0.4229955     1     1  1.1249309
```

The dataset stores the true generating parameters as attributes:

``` r

attr(d, "true_theta")
#> [1] -0.09396807 -0.97245350 -0.12534429  0.23929212  0.04942617 -0.12307026
#> [7]  0.07311436 -0.88925129  0.08636720
attr(d, "true_beta")
#> [1] 0.5
attr(d, "true_sigma")
#> [1] 1.1
```

Now fit the model. We keep the chain short so the vignette builds
quickly; for real work use more iterations and multiple chains.

``` r

fit <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d,
  iter = 1500,
  warmup = 750,
  chains = 2,
  keep_latent = TRUE,
  seed = 7,
  verbose = FALSE
)
print(fit)
#> <pooling_surv model>
#> Pooling: exnex 
#> Draws: 1500 total post-warmup samples
#>        750 post-warmup samples per chain
#> Groups: 9 | Covariates: 1 
#> MCMC: iter = 1500 , warmup = 750 , thin = 1 , chains = 2 
#> Latent EXNEX draws stored (z, mu, tau2).
#> 
#>  parameter        mean        sd         q05         q50        q95      rhat
#>    theta_1  0.06287627 0.2752224 -0.39328741  0.06020367  0.5315311 1.0002673
#>    theta_2 -1.00073540 0.2704883 -1.45003476 -1.00903162 -0.5565444 0.9997380
#>    theta_3 -0.29166647 0.2893623 -0.78470547 -0.29608614  0.1838459 1.0013452
#>    theta_4  0.39183916 0.2882111 -0.09509874  0.38831618  0.8483303 0.9999356
#>    theta_5  0.01839118 0.2758963 -0.42098548  0.01494622  0.4728168 1.0003426
#>    theta_6  0.43544763 0.2941542 -0.04600679  0.43657951  0.9062382 1.0013358
#>    theta_7  0.21858777 0.3034181 -0.27496467  0.21585363  0.7306842 1.0031727
#>    theta_8 -0.76858656 0.2858411 -1.23923205 -0.77097450 -0.2677551 1.0016645
#>    theta_9  0.10873793 0.3217571 -0.41051136  0.09702576  0.6544699 1.0004275
#>     beta_1  0.57765009 0.1118190  0.39504812  0.57893867  0.7580410 1.0011906
#>     sigma2  1.50252121 0.2141270  1.17732042  1.48351930  1.8717070 0.9998738
#>   ess_bulk  ess_tail
#>   989.7636 1147.3614
#>  1241.5108 1164.1154
#>   753.8432 1231.1183
#>   982.1019 1308.1515
#>  1273.0812 1466.9482
#>   726.3968 1145.9885
#>   800.8532 1238.6008
#>   980.9691  936.8074
#>   779.4418 1026.4310
#>   828.5590  960.9460
#>   482.0253  861.0261
#> 
#> Convergence: max R-hat =    1 | min ESS = 482.0
```

## Survival curves

[`survival_curves()`](https://victorney.github.io/exnexSurv/reference/survival_curves.md)
evaluates the posterior survival function $`S(t) = \Pr(T > t)`$ on a
time grid, returning a data frame with the posterior median and a
credible band:

``` r

curves <- survival_curves(fit)
head(curves)
#>         time    median     lower     upper group
#> 1 0.00000000 1.0000000 1.0000000 1.0000000     1
#> 2 0.04904523 0.9942260 0.9777662 0.9990095     1
#> 3 0.09809046 0.9746895 0.9302378 0.9933476     1
#> 4 0.14713570 0.9477210 0.8768911 0.9829413     1
#> 5 0.19618093 0.9172159 0.8238813 0.9695472     1
#> 6 0.24522616 0.8856363 0.7721203 0.9540590     1
```

[`plot.survival_exnex()`](https://victorney.github.io/exnexSurv/reference/plot.survival_exnex.md)
draws the curves (requires `ggplot2`):

``` r

plot(curves)
```

![](tools-for-experimenters_files/figure-html/unnamed-chunk-6-1.png)

By default (`newdata = NULL`),
[`survival_curves()`](https://victorney.github.io/exnexSurv/reference/survival_curves.md)
returns all `K` baskets evaluated at zero covariates. Passing `newdata`
with a `group` column evaluates each row at its own group and covariate
values:

``` r

nd <- data.frame(group = d$group[c(1, 21, 41)], x1 = c(0, 0.2, -0.1))
curves_nd <- survival_curves(fit, newdata = nd)
table(curves_nd$group)
#> 
#>   1   2   3 
#> 100 100 100
```

## Posterior median survival time

For the log-normal AFT model the median survival time of a linear
predictor $`\eta`$ is simply $`\exp(\eta)`$.
[`median_survival()`](https://victorney.github.io/exnexSurv/reference/median_survival.md)
reports its posterior quantiles with credible intervals:

``` r

median_survival(fit)
#>   group    median     lower     upper
#> 1     1 1.0620531 0.6115343 1.8266890
#> 2     2 0.3645719 0.2188145 0.6192485
#> 3     3 0.7437234 0.4166026 1.3039888
#> 4     4 1.4744959 0.8360184 2.5581165
#> 5     5 1.0150585 0.6029882 1.7774431
#> 6     6 1.5474056 0.8810380 2.7970789
#> 7     7 1.2409208 0.6826180 2.2425422
#> 8     8 0.4625621 0.2571021 0.8163984
#> 9     9 1.1018888 0.5972922 2.1601136
```

## Restricted mean survival time (RMST)

[`rmst()`](https://victorney.github.io/exnexSurv/reference/rmst.md)
computes $`\mathrm{RMST}(t_{\max}) = \int_0^{t_{\max}} S(t)\,dt`$ in
closed form for every posterior draw and summarizes the distribution:

``` r

rmst(fit, tmax = 10)
#>   group      rmst     lower    upper
#> 1     1 1.9728958 1.2038865 3.041979
#> 2     2 0.7508489 0.4349082 1.285531
#> 3     3 1.4511125 0.8100531 2.421459
#> 4     4 2.5452205 1.5660958 3.862185
#> 5     5 1.8995977 1.1778254 2.967505
#> 6     6 2.6489921 1.6587237 4.076997
#> 7     7 2.2352117 1.3076834 3.501392
#> 8     8 0.9341968 0.5375251 1.691433
#> 9     9 2.0369381 1.1734165 3.436314
```

## Model comparison with WAIC

[`compute_waic()`](https://victorney.github.io/exnexSurv/reference/compute_waic.md)
evaluates the pointwise log-likelihood of the observed data (accounting
for censoring), returning WAIC, `se_waic`, `se_elpd_waic`, the log
pointwise predictive density (`lpd`), and the effective parameter count
`p_waic`:

``` r

w <- compute_waic(fit)
#> Warning: 2 observation(s) have p_waic > 0.4; WAIC may be unreliable.
str(w[c("waic", "se_waic", "se_elpd_waic", "lpd", "p_waic", "elpd_waic")])
#> List of 6
#>  $ waic        : num 278
#>  $ se_waic     : num 20
#>  $ se_elpd_waic: num 9.99
#>  $ lpd         : num -129
#>  $ p_waic      : num 9.62
#>  $ elpd_waic   : num -139
```

[`compare_waic()`](https://victorney.github.io/exnexSurv/reference/compare_waic.md)
checks that all models share the same data and returns them sorted by
ascending WAIC, with `elpd_diff` and `se_diff` relative to the top
model:

``` r

fit_group <- pooling_surv(
  Surv(time, event) ~ group,
  data = d,
  iter = 1500, warmup = 750, chains = 2, seed = 7, verbose = FALSE
)

compare_waic(without_covariate = fit_group, with_covariate = fit)
#> Warning: 3 observation(s) have p_waic > 0.4; WAIC may be unreliable.
#> Warning: 2 observation(s) have p_waic > 0.4; WAIC may be unreliable.
#>               model   waic se_waic elpd_waic elpd_diff se_diff p_waic     lpd
#> 1    with_covariate 277.56   19.98   -138.78      0.00    0.00   9.62 -129.16
#> 2 without_covariate 301.63   18.61   -150.81    -12.03    4.38   9.00 -141.82
```

## Probability that one group beats another

[`probability_superiority()`](https://victorney.github.io/exnexSurv/reference/probability_superiority.md)
estimates $`\Pr(\mathrm{summ}_a > \mathrm{summ}_b)`$ draw-by-draw for
one of three summaries: median survival, survival probability at a fixed
time, or RMST.

[`probability_superiority()`](https://victorney.github.io/exnexSurv/reference/probability_superiority.md)
accepts either integer positions or basket labels (character strings
match `fit$data$group_levels`; integers pick by position):

``` r

# Median survival (character labels or integer positions)
probability_superiority(fit, a = "1", b = "3", function_of = "median")
#> $prob
#> [1] 0.8153333
#> 
#> $summary
#> [1] "median"
#> 
#> $groups
#>   a   b 
#> "1" "3"

# Survival probability at t = 3
probability_superiority(fit, a = 1, b = 2, function_of = "survival", times = 3)
#> $prob
#> [1] 0.998
#> 
#> $summary
#> [1] "survival"
#> 
#> $groups
#>   a   b 
#> "1" "2"

# RMST up to t = 10
probability_superiority(fit, a = 1, b = 2, function_of = "rmst", tmax = 10)
#> $prob
#> [1] 0.998
#> 
#> $summary
#> [1] "rmst"
#> 
#> $groups
#>   a   b 
#> "1" "2"
```

In this example baskets 1 and 3 are both healthy (only 2 and 8 are
resistant), so
[`probability_superiority()`](https://victorney.github.io/exnexSurv/reference/probability_superiority.md)
comparing them has no reason to prefer one over the other and returns a
probability close to 0.5.

## Rank and exchangeability probabilities

[`rank_probabilities()`](https://victorney.github.io/exnexSurv/reference/rank_probabilities.md)
computes the posterior distribution of each basket’s rank, and
[`exchangeability_probabilities()`](https://victorney.github.io/exnexSurv/reference/exchangeability_probabilities.md)
reports $`\Pr(Z_j = 1 \mid \text{data})`$ when `keep_latent = TRUE`:

``` r

head(rank_probabilities(fit), 9)
#>   group rank       prob
#> 1     1    1 0.05066667
#> 2     2    1 0.00000000
#> 3     3    1 0.00200000
#> 4     4    1 0.31733333
#> 5     5    1 0.03666667
#> 6     6    1 0.38133333
#> 7     7    1 0.13133333
#> 8     8    1 0.00000000
#> 9     9    1 0.08066667
exchangeability_probabilities(fit)
#>   group  n prob_exchangeable
#> 1     1 20         0.9920000
#> 2     2 20         0.9766667
#> 3     3 20         0.9866667
#> 4     4 20         0.9873333
#> 5     5 20         0.9893333
#> 6     6 20         0.9926667
#> 7     7 20         0.9920000
#> 8     8 20         0.9853333
#> 9     9 20         0.9880000
```

## Model checking and shrinkage visuals

[`posterior_predictive_check()`](https://victorney.github.io/exnexSurv/reference/posterior_predictive_check.md)
simulates replicated Kaplan-Meier bands using each patient’s observed
covariates and censoring pattern, and
[`shrinkage_plot()`](https://victorney.github.io/exnexSurv/reference/shrinkage_plot.md)
contrasts posterior estimates of $`\theta_j`$ against unpooled
Kaplan-Meier medians:

``` r

posterior_predictive_check(fit, n_replicates = 50, seed = 1)
shrinkage_plot(fit)
```

![](tools-for-experimenters_files/figure-html/unnamed-chunk-14-1.png)![](tools-for-experimenters_files/figure-html/unnamed-chunk-14-2.png)
