# Simultaneous confidence bands over reporting targets

Computes an experimental studentized-maximum (sup-t) band that covers a
prespecified finite family of fitted reporting targets jointly. The band
reuses the frozen deletion rows that produce the fit's jackknife
standard errors and their cross-target covariance. It refits no nuisance
model and recomputes no ranks, weights or signals.

## Usage

``` r
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# Default S3 method
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# S3 method for class 'rdistnn_np_result'
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# S3 method for class 'rdistnn_cate_result'
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# S3 method for class 'rdistnn_affine_ratio_result'
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# S3 method for class 'rdistnn_gmm_result'
simultaneous_band(
  object,
  level = 0.95,
  target = NULL,
  parm = NULL,
  draws = 9999L,
  seed = NULL,
  ...
)

# S3 method for class 'rdistnn_simultaneous_band'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'rdistnn_simultaneous_band'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'rdistnn_simultaneous_band'
confint(object, parm = NULL, level = object$level, ...)
```

## Arguments

- object:

  For `simultaneous_band()`, a fitted single-scale DNN result from
  [`np_dnn()`](https://JakobJuergens.github.io/RdistNN/reference/np_dnn.md),
  [`cate_dnn()`](https://JakobJuergens.github.io/RdistNN/reference/cate_dnn.md),
  [`clate_dnn()`](https://JakobJuergens.github.io/RdistNN/reference/clate_dnn.md)
  or
  [`affine_ratio_dnn()`](https://JakobJuergens.github.io/RdistNN/reference/affine_ratio_dnn.md),
  or a
  [`candidate_fit()`](https://JakobJuergens.github.io/RdistNN/reference/candidate_fit.md)
  view of one. Fitted uncertainty (`se = TRUE` and an active jackknife)
  is required. For [`confint()`](https://rdrr.io/r/stats/confint.html),
  a band.

- level:

  Simultaneous confidence level in (0, 1).
  [`confint()`](https://rdrr.io/r/stats/confint.html) accepts only the
  band's own level.

- target:

  Optional distinct integer target indices that define the family, in
  reporting order. Defaults to every fitted target.

- parm:

  For `simultaneous_band()`, must be `NULL`; the supported fits have
  scalar parameters. For
  [`confint()`](https://rdrr.io/r/stats/confint.html), optional
  coordinate indices.

- draws:

  Number of Gaussian multiplier draws. The critical value is the order
  statistic of rank `ceiling(level * (draws + 1))`, which must not
  exceed `draws`.

- seed:

  Optional integer seed. When supplied, the draws use it and the
  caller's random-number state is restored afterwards. `NULL` draws
  from, and advances, the caller's stream.

- ...:

  Not used.

- x:

  A band from `simultaneous_band()`.

- digits:

  Printing precision.

- row.names, optional:

  Not used; present for
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  compatibility.

## Value

`simultaneous_band()` returns an `rdistnn_simultaneous_band` list:

- `table`:

  One row per coordinate: `coordinate_id`, `target_id`, `coef`,
  `estimate`, `std.error`, simultaneous `conf.low` and `conf.high`,
  pointwise bounds `pointwise.low` and `pointwise.high` at the same
  level, `included` and `reason` (`"ok"`, `"estimate_unavailable"`,
  `"zero_variance"`, `"covariance_unavailable"` or
  `"numerical_failure"`).

- `critical_value`, `level`:

  The estimated critical value and level.

- `diagnostics`:

  `pointwise` and `sidak` reference values (deterministic lower and
  upper bounds for the ideal critical value), a distribution-free 99
  percent `monte_carlo` interval for the ideal critical value, numerical
  `rank`, whether the rank-one result was `exact`, `included` and total
  `coordinates` counts, `order_rank`, `draws` and the draw `route`.

- `rng`:

  Whether the call was `seeded`, the `seed`, and the RNG `kind` and
  `normal_kind`. Repeating a seeded result also requires the same draw
  count and included coordinates.

- `meta`:

  The fit class, estimand, theory `scope` (`"affine_reference"` or
  `"computational"`), weight controls, deletion `route`, candidate
  identifier, effective sizes of the selected targets and creation
  version.

Printing returns its input invisibly.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
`table`; [`confint()`](https://rdrr.io/r/stats/confint.html) returns the
simultaneous bounds as a two-column matrix.
[`confint()`](https://rdrr.io/r/stats/confint.html) on a fitted result
stays pointwise.

## Details

For coordinates \\k\\ of the family, let \\r\_{ik}\\ be the centered
deletion row of observation \\i\\, so that the fit's covariance is
\\\hat V\_{kl}=\frac{n-1}{n}\sum_i r\_{ik}r\_{il}\\. Standardized rows
\\u\_{ik}=\sqrt{(n-1)/n}\\r\_{ik}/\widehat{se}\_k\\ have unit norm. For
independent standard normal multipliers \\\xi_i\\,
\\G_k^\*=\sum_i\xi_iu\_{ik}\\ has exactly the conditional law \\N(0,\hat
C)\\, where \\\hat C\\ is the jackknife correlation across coordinates.
The critical value \\\hat c\\ estimates the `level` quantile of
\\\max_k\|G_k^\*\|\\, and the band is \\\hat\theta_k\pm\hat
c\\\widehat{se}\_k\\.

Draws use a thin singular value decomposition of the standardized rows,
which handles singular correlation and more targets than observations
without a ridge. When the rows have numerical rank one (a single target
or perfectly correlated targets), the critical value is exactly the
pointwise normal quantile and no random numbers are consumed. A single
target therefore reproduces its pointwise interval.

Rows follow the fitted deletion route of the reported standard errors:
`"fast"` freezes fitted ranks and `"loo"` refits deletion geometry for
regression and CATE fits. Paired ratios and CLATE always freeze geometry
and use the frozen-score linearization of their ratio covariance.

## Scope

Simultaneous inference is experimental. Its theory for the affine score
class is under development and is not established by this computation.
Coverage requires conditions the package does not check, beyond those
for pointwise inference:

- Choose the family (`target`) before looking at outcome-based
  estimates.

- The band covers the evaluated targets only. Lines that join targets in
  a plot do not form a continuum band.

- Bias must be small enough for a maximum, which is stronger than for a
  pointwise interval. Default tuning yields small effective sizes, at
  which simultaneous coverage can fall well below `level`. The result
  reports the effective sizes of included targets.

- Ratio and CLATE bands assume a positive local first stage at every
  included target. They are not weak-instrument-uniform.

- Exact DNN weights with `k = 1` are the reference weighting. General
  `k` and asymptotic weights are computational support only.

- A band for a
  [`candidate_fit()`](https://JakobJuergens.github.io/RdistNN/reference/candidate_fit.md)
  view refers to that fixed order. Comparing bands across candidates is
  descriptive, not post-selection inference.

- Inference under persistent distance ties, clustered or survey sampling
  and nuisance learners that are unstable uniformly over targets is not
  established.

[`plot_estimates()`](https://JakobJuergens.github.io/RdistNN/reference/plot_estimates.md),
[`plot_data_estimates()`](https://JakobJuergens.github.io/RdistNN/reference/plot_data_estimates.md)
and the estimates panel of
[`plot_dashboard()`](https://JakobJuergens.github.io/RdistNN/reference/plot_dashboard.md)
accept a precomputed band through their `band` argument and draw it
around the pointwise intervals without new draws.

Coordinates without an available estimate or a positive finite standard
error remain in the table with missing simultaneous bounds and a
`reason`. One `partial_result` warning summarizes them, and the band is
simultaneous over the included coordinates only. If none is included,
the critical value is missing. TDNN, PLQR and local IV-GMM fits are not
supported.

## Examples

``` r
set.seed(4)
n <- 60
x_mat <- matrix(rnorm(n * 2), n, 2)
fit <- cate_dnn(X = x_mat, X0 = rbind(c(0, 0), c(.4, 0), c(.8, 0)),
  pseudo_outcome = rnorm(n), s = 8)
band <- simultaneous_band(fit, draws = 999, seed = 1)
band
#> <rdistnn_simultaneous_band> 95% simultaneous band over 3 of 3 coordinate(s)
#>   critical value: 2.329 (pointwise 1.96, Sidak 2.388)
#>   draws  : 999 (order statistic 950); Monte Carlo 99% interval 2.186 to 2.474
#>   route  : fast, numerical rank 3
#>   scope  : exact single-scale DNN with k = 1 (reference weighting); coverage conditions are not checked; simultaneous over evaluated targets only
#>          estimate std.error conf.low conf.high reason
#> target_1  0.13290    0.3796  -0.7510    1.0170     ok
#> target_2  0.12240    0.3594  -0.7145    0.9592     ok
#> target_3  0.09143    0.3328  -0.6835    0.8664     ok
confint(band)
#>            conf.low conf.high
#> target_1 -0.7510369 1.0168665
#> target_2 -0.7144764 0.9592049
#> target_3 -0.6835438 0.8663994
confint(fit)
#>            conf.low conf.high
#> target_1 -0.6110778 0.8769075
#> target_2 -0.5819766 0.8267051
#> target_3 -0.5608400 0.7436955
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_estimates(fit, band = band)
}
```
