# Plot estimates with confidence bounds across target points

The estimate panel of the plotting layer: point estimates with normal
confidence bounds from the stored estimator-specific standard errors,
drawn as a pointwise ribbon when the targets vary along a single stored
coordinate, as a forest layout for small non-profile target sets, and as
pointranges otherwise. `autoplot()` and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on
`rdistnn_np_result`, `rdistnn_cate_result` and
`rdistnn_affine_ratio_result` objects delegate here, as does the
estimates panel of
[`plot_dashboard()`](https://JakobJuergens.github.io/RdistNN/reference/plot_dashboard.md).

## Usage

``` r
plot_estimates(
  object,
  level = 0.95,
  style = c("auto", "profile", "pointrange", "forest"),
  x_var = NULL,
  shade_significant = FALSE,
  candidates = "default",
  band = NULL,
  ...
)

autoplot.rdistnn_np_result(object, ...)

autoplot.rdistnn_cate_result(object, ...)

autoplot.rdistnn_affine_ratio_result(object, ...)

autoplot.rdistnn_plqr_result(object, ...)

autoplot.rdistnn_gmm_result(object, ...)

# S3 method for class 'rdistnn_np_result'
plot(x, ...)

# S3 method for class 'rdistnn_cate_result'
plot(x, ...)

# S3 method for class 'rdistnn_affine_ratio_result'
plot(x, ...)

# S3 method for class 'rdistnn_plqr_result'
plot(x, ...)

# S3 method for class 'rdistnn_gmm_result'
plot(x, ...)
```

## Arguments

- object:

  A fitted result object accepted by
  [`plot_data_estimates()`](https://JakobJuergens.github.io/RdistNN/reference/plot_data_estimates.md).

- level:

  Confidence level for the bounds (default `0.95`). With a `band`, an
  omitted `level` adopts the band's level; a supplied level must equal
  it.

- style:

  One of `"auto"`, `"profile"`, `"pointrange"`, or `"forest"`. `"auto"`
  picks a profile ribbon when a profile axis exists and there are at
  least four targets, a forest layout for `2..12` non-profile targets,
  and pointranges otherwise.

- x_var:

  Optional profile-axis override: a stored coordinate name (see
  `attr(plot_data_estimates(object), "x0_names")`), an `x0_*` column
  name, or a coordinate index.

- shade_significant:

  Logical (default `FALSE`); for profile-style CATE/CLATE panels, add a
  rug along the axis where the confidence interval excludes zero.
  Intervals are marked, never point estimates. With a `band`, the rug
  marks targets where the simultaneous band excludes zero.

- candidates:

  Candidate rows to compare for grid fits. The default `"default"`
  preserves the scalar-fit display. Use `"all"` or a character vector of
  candidate ids to compare stored grid candidates without refitting.
  Candidate comparisons do not accept a `band`.

- band:

  Optional `rdistnn_simultaneous_band` from
  [`simultaneous_band()`](https://JakobJuergens.github.io/RdistNN/reference/simultaneous_band.md)
  computed from `object`; see Simultaneous bands.

- ...:

  Passed to methods (for
  `autoplot()`/[`plot()`](https://rdrr.io/r/graphics/plot.default.html))
  or ignored.

- x:

  A fitted result object (for the
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods).

## Value

A ggplot object.

## Details

Every panel carries an honesty caption with the median effective sample
size across targets (when weight diagnostics are available) and the
kernel order `s` with its provenance (`paper_default` or `manual`). CATE
and CLATE panels draw a dashed zero reference line.

## Simultaneous bands

A precomputed `band` from the experimental
[`simultaneous_band()`](https://JakobJuergens.github.io/RdistNN/reference/simultaneous_band.md)
adds a simultaneous layer around the pointwise intervals: a lighter
outer ribbon in profile panels, and thin outer segments around thicker
pointwise segments in forest and pointrange panels. Plotting never draws
multipliers. The band must come from the plotted fit (or candidate
view); it may cover a subset of targets, and the remaining targets keep
their pointwise intervals. The caption states the level, the number of
included targets, the critical value beside the pointwise value and any
excluded targets. Lines joining profile targets do not form a continuum
band: coverage is simultaneous at the evaluated targets only.

## Experimental methods

Methods for `rdistnn_plqr_result` objects are experimental, as is all
PLQR functionality in this release; see
[`plqr_dnn()`](https://JakobJuergens.github.io/RdistNN/reference/plqr_dnn.md).

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  set.seed(1)
  n <- 80
  x_mat <- matrix(rnorm(n * 2), n, 2,
                  dimnames = list(NULL, c("X1", "X2")))
  y_vec <- x_mat[, 1] + rnorm(n, sd = 0.3)
  X0 <- cbind(seq(-1, 1, length.out = 6), 0)
  fit <- np_dnn(X = x_mat, X0 = X0, Y = y_vec, k = 1L, s = 12L)
  plot_estimates(fit)
  plot_estimates(fit, band = simultaneous_band(fit, draws = 999, seed = 1))
}
```
