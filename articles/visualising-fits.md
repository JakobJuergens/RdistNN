# Visualising fitted local estimators

RdistNN’s plotting functions return ggplot objects that can be extended
with `+`. The examples below run when ggplot2 is installed; the composed
dashboard also uses patchwork.

Plots consume complete current fitted state. Influence panels use the
retained fitted signal, calibration uses the retained below-threshold
indicator, and CLATE overlap uses retained instrument information.
Missing or inconsistent required state needs a refit.

The running example is a CATE fit with oracle nuisance columns,
evaluated along a profile in the first covariate.

``` r

library(RdistNN)

set.seed(42)
n <- 400
X <- cbind(X1 = runif(n, -2, 2), X2 = rnorm(n))
e <- plogis(0.4 * X[, "X1"])
tau <- 1 + sin(X[, "X1"])
m0 <- X[, "X1"] - 0.5 * X[, "X2"]
treat <- as.integer(runif(n) < e)
Y <- m0 + treat * tau + rnorm(n, sd = 0.5)

df <- data.frame(X, T = treat, Y = Y, e = e, m0 = m0, m1 = m0 + tau)
X0 <- cbind(X1 = seq(-1.5, 1.5, length.out = 11), X2 = 0)

fit <- cate_dnn(
  data = df, x_cols = c("X1", "X2"), y_col = "Y", t_col = "T",
  e_col = "e", m0_col = "m0", m1_col = "m1",
  X0 = X0, k = 1L, se = TRUE, jackknife = "fast",
  return = c("W", "dx")
)
```

## The estimate panel

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (equivalently
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
or
[`plot_estimates()`](https://JakobJuergens.github.io/RdistNN/reference/plot_estimates.md)
with more options) draws the profile with pointwise jackknife confidence
bounds, a zero reference line, and a caption reporting the median
effective sample size across targets and the kernel order `s` with its
provenance — here the default paper rule, since neither `s` nor `tuning`
was supplied.

``` r

plot(fit)
```

![](visualising-fits_files/figure-html/estimates-1.png)

Small non-profile target sets render as a forest layout with labels
built from the stored coordinates, and `style =`/`x_var =` override the
automatic choices.

### Simultaneous bands

An experimental simultaneous band from
[`simultaneous_band()`](https://JakobJuergens.github.io/RdistNN/reference/simultaneous_band.md)
covers a prespecified family of targets jointly. Pass it to the estimate
panel to draw it around the pointwise intervals; plotting reuses the
band and never draws new multipliers.

``` r

band <- simultaneous_band(fit, draws = 999, seed = 1)
plot_estimates(fit, band = band)
```

![](visualising-fits_files/figure-html/estimates-band-1.png)

The lighter outer ribbon is the simultaneous band and the darker inner
ribbon the pointwise intervals at the same level. The caption reports
the number of included targets and the critical value beside the
pointwise one. Coverage is simultaneous at the evaluated targets only;
the ribbon between targets is a visual guide, not a continuum band.
Forest and pointrange styles draw thin simultaneous intervals around
thicker pointwise ones, and `shade_significant = TRUE` marks targets
where the band excludes zero. The band must come from the plotted fit or
candidate view, so a band cannot be combined with `candidates =`
comparisons. `plot_data_estimates(fit, band = band)` returns the same
bounds as `sim_lower` and `sim_upper` columns.

## Weight geometry

The weight panels show what the estimator averaged over. The effective
kernel view plots weight against distance, with the rank-`s` radius
marked as a scale diagnostic. That marker is not the DNN support radius.

Profiles and cumulative views use the final block-averaged observation
weights, so profiles can differ across targets when represented
distances tie. The profile guide marks the nominal unaveraged exact
rank-table edge; an exact-distance group can carry nonzero weights
beyond it. `targets` also selects target panels in candidate comparisons
such as `plot_weights(grid_fit, candidates = "all", targets = 2L)`. For
these comparisons, plot data include `target_id` when profiles vary by
target or `targets` is supplied. With untied distances the default
candidate profile is shared and shown once. The [weight
guide](https://JakobJuergens.github.io/RdistNN/articles/dnn-weights.html#exact-distance-ties)
explains the averaging rule and its warning about the paper’s theory.

Target selectors are integer-valued numeric positions. Fractional,
logical, complex and character selectors are rejected; repeated
positions are removed in first-occurrence order. A public plot or
dashboard call emits the distance-tie warning once, even when it
reconstructs several panels.

``` r

plot_weights(fit, type = "kernel", targets = 6L)
```

![](visualising-fits_files/figure-html/weights-kernel-1.png)

``` r

plot_weights(fit, type = "cumulative", targets = c(1L, 6L, 11L))
```

![](visualising-fits_files/figure-html/weights-cumulative-1.png)

## Overlap diagnostics

For CATE fits,
[`plot_overlap()`](https://JakobJuergens.github.io/RdistNN/reference/plot_overlap.md)
shows whether both treatment arms carry weight near each target. With
simplex weights the treated and control masses partition one, so the
treated mass is the local treated share; shaded bands mark shares
outside `share_limits`. These visual guides are not calibrated tests of
overlap.

``` r

plot_overlap(fit, type = "mass")
```

![](visualising-fits_files/figure-html/overlap-mass-1.png)

The propensity view draws the weighted propensity distribution at
selected targets when observation-level propensities are available (as
here, through `e_col`), and a weighted q10–q90 summary otherwise.

``` r

plot_overlap(fit, type = "propensity", targets = c(1L, 6L, 11L))
```

![](visualising-fits_files/figure-html/overlap-propensity-1.png)

## Weight diagnostics facets

`autoplot()` on a
[`diagnostics()`](https://JakobJuergens.github.io/RdistNN/reference/diagnostics.md)
frame tracks the effective sample size (with the degenerate-weights
guide at `0.9 n`), the maximum weight, and the top-5 weight share across
targets.

``` r

ggplot2::autoplot(diagnostics(fit))
```

![](visualising-fits_files/figure-html/diagnostics-1.png)

## The dashboard

[`plot_dashboard()`](https://JakobJuergens.github.io/RdistNN/reference/plot_dashboard.md)
composes the panels with a metadata annotation. It requires patchwork;
without it the panels are returned as a named list. Unavailable panels
are substituted or omitted. For example, a supplied-signal CATE fit
without treatment inputs gets diagnostics in place of overlap.

``` r

plot_dashboard(fit)
```

![](visualising-fits_files/figure-html/dashboard-1.png)

## Customising panels

Every builder returns a plain ggplot object; add layers, scales, or a
different theme as usual.

``` r

plot_estimates(fit, level = 0.9) +
  ggplot2::labs(title = "CATE profile, 90% intervals") +
  ggplot2::theme_classic(base_size = 11)
```

![](visualising-fits_files/figure-html/custom-1.png)

For fully custom figures, the tidy frames behind the panels are
exported:
[`plot_data_estimates()`](https://JakobJuergens.github.io/RdistNN/reference/plot_data_estimates.md),
[`plot_data_weights()`](https://JakobJuergens.github.io/RdistNN/reference/plot_data_weights.md),
and
[`plot_data_diagnostics()`](https://JakobJuergens.github.io/RdistNN/reference/plot_data_diagnostics.md).

## Related Articles

- [Notation and
  conventions](https://JakobJuergens.github.io/RdistNN/articles/notation-and-conventions.md):
  fields and uncertainty scales.
- [Diagnostics and
  reporting](https://JakobJuergens.github.io/RdistNN/articles/diagnostics-reporting.md):
  diagnostic inputs and availability.
- [Getting
  started](https://JakobJuergens.github.io/RdistNN/articles/getting-started.md):
  first CATE and regression fits.
