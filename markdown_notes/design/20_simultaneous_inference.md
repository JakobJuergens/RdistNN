# Simultaneous inference over reporting targets

**Status: layer 1 and the plotting layer implemented; experimental.**
`simultaneous_band()` covers single-scale DNN fits of NP regression, CATE,
CLATE and supplied-signal paired ratios (Section 4.1), paired-ratio `vcov()`
returns the joint target covariance, and the estimate plots draw a supplied
band (Section 6). The remaining later layers stay proposed. The feature is
experimental under the [lifecycle policy](07_lifecycle_and_deprecation_policy.md);
fitted-result `confint()` stays pointwise.

This note specifies a uniform-inference layer that every existing estimator
can reach through one shared engine. It consumes the frozen deletion rows that
already produce each estimator's jackknife standard errors. The statistical
theory for the affine score class is being developed in a follow-up to the
[conditional Z-estimation paper](https://jakobjuergens.com/research/#orthogonal-inference-conditional-z)
and has not been published. Accordingly, this note records the computational
object, interfaces, statuses, tests and scope limits. It does not certify
coverage.

Read it with the [result architecture](13_estimator_and_result_architecture.md),
the [ratio contract](17_clate_ratio_inference.md), the
[PLQR variance rationale](15_plqr_variance_estimation_rationale.md) and the
[covariance arithmetic](18_geometry_and_covariance_arithmetic.md).

## 1. Purpose, goals and non-goals

A simultaneous band at level `1 - alpha` covers every coordinate of a finite,
prespecified family of reporting targets (and, for vector parameters,
selected coefficients) jointly rather than one at a time. Pointwise Wald
intervals and per-target covariances do not supply it, and the marginal
variances alone do not determine the distribution of a maximum.

Design goals:

1. **No nuisance training or refitting.** Nuisance predictions already enter
   every estimator as supplied inputs. The band reuses the retained signals,
   geometry and deletion route of the fit. No draw recomputes ranks, weights,
   signals or roots.
2. **One engine, per-class adapters.** As with the
   [grid engine](14_integrated_tuning_grid_reuse.md), structural policy is
   shared and estimator meaning stays in adapters. A new estimator obtains
   simultaneous inference by supplying one row adapter.
3. **Exact conditional law.** Conditional on the data, the simulated law
   equals the law of a Gaussian multiplier applied to the frozen deletion
   rows, with exactly the reported jackknife covariance across targets.
4. **Statuses survive.** Unavailable coordinates are reported with reasons,
   never silently dropped or given zero width.
5. **One definition across R and Stata**, with deterministic cross-language
   fixtures.

Non-goals, each requiring its own justification: continuum bands between
evaluated targets; bands across tuning candidates or after data-driven order
selection; weak-instrument-uniform ratio bands; simultaneous inversion of
candidate-specific ratio tests; nuisance-refitting bootstraps; clustered or
dependent sampling.

## 2. The statistical object

### Coordinates and deletion rows

Index the family by coordinates `k = 1, ..., K`. A coordinate is a pair of a
reporting target and a parameter component: one per target for scalar
estimators and `p` per target for vector coefficients. Each coordinate has an
estimate $\hat\theta_k$ and a reported estimator-scale standard error
$\widehat{\mathrm{se}}_k$.

Every supported estimator computes its standard error from delete-one
quantities. The adapter turns these into a centered, parameter-scale row
$r_{ik}$ for each observation `i`, such that

$$
\widehat V_{kl}=\frac{n-1}{n}\sum_{i=1}^n r_{ik}r_{il},\qquad
\widehat{\mathrm{se}}_k=\sqrt{\widehat V_{kk}} .
$$

The off-diagonal entries are the cross-target (and cross-component) jackknife
covariances. Rows share observation identities across all coordinates; this
common indexing carries the dependence between targets.

The rows are equivalent to centered deletion pseudo-values. With
$Q_{ik}=n\hat\theta_k-(n-1)\hat\theta_{k,-i}$ and $r_{ik}$ built from the
centered deletion estimates, $Q_{ik}-\bar Q_k=-(n-1)r_{ik}$ and

$$
\frac{1}{n(n-1)}\sum_i(Q_{ik}-\bar Q_k)(Q_{il}-\bar Q_l)
=\frac{n-1}{n}\sum_i r_{ik}r_{il}.
$$

The sign is irrelevant under a symmetric multiplier, so a multiplier on
pseudo-values and one on deletion rows define the same law. This identity is
literal for scalar local averages (NP, CATE). Ratio and PLQR rows are the
corresponding linearizations: centered component or moment deletions frozen
at the fitted value and mapped through the fitted inverse coefficient, exactly
as in their existing covariance calculations.

### Multiplier law, statistic and band

Standardize each coordinate before forming any product:

$$
u_{ik}=\sqrt{\frac{n-1}{n}}\;\frac{r_{ik}}{\widehat{\mathrm{se}}_k},
\qquad \sum_i u_{ik}^2=1 .
$$

For independent standard normal multipliers $\xi_i$, independent of the data,
$G_k^*=\sum_i\xi_iu_{ik}$ is, conditionally on the data, exactly
$N(0,\widehat C)$, where $\widehat C=U'U$ is the jackknife correlation matrix.
The critical value $\hat c_{1-\alpha}$ is the conditional $1-\alpha$ quantile
of $\max_k|G_k^*|$, and the band is

$$
\hat\theta_k\pm\hat c_{1-\alpha}\,\widehat{\mathrm{se}}_k,\qquad k=1,\dots,K .
$$

It targets the studentized maximum
$\max_k|\hat\theta_k-\theta_k|/\widehat{\mathrm{se}}_k$. Because $\widehat C$
has unit diagonal, $\hat c_{1-\alpha}$ lies between the pointwise normal
quantile $z_{1-\alpha/2}$ and the Šidák value
$z_{(1+(1-\alpha)^{1/K})/2}$. The upper bound follows from Šidák's inequality
for Gaussian vectors with arbitrary correlation.

Centering is essential. Uncentered score rows change with a constant shift of
the score while the estimation error does not, so they lose shift invariance.
Using marginal variances alone (independent-normal or Bonferroni critical
values) ignores the dependence that neighboring targets share through common
neighbors.

### Scientific basis and limits

The engine is the Gaussian-multiplier approximation for maxima of
high-dimensional sums ([Chernozhukov, Chetverikov and Kato, 2013](https://arxiv.org/abs/1212.6906);
[Chernozhukov, Chetverikov, Kato and Koike, 2022](https://arxiv.org/abs/1912.10529)).
Its application to fixed fitted influence scores with estimated Jacobians in
same-sample Z-estimation is due to
[Belloni, Chernozhukov, Chetverikov and Wei (2018)](https://arxiv.org/abs/1512.07619).
The studentized maximum and its use as a sup-t band follow
[Montiel Olea and Plagborg-Møller (2019)](https://doi.org/10.1002/jae.2656).

What the package adds is computational: frozen DNN deletion rows, shared
across targets, with the existing tie, range and status contracts. Validity
for an actual fit needs conditions the package does not check, as for
pointwise inference. These include:

- a prespecified target family;
- bounded score rows with nondegenerate studentized variances;
- nuisance comparisons that hold uniformly over targets, which are stronger
  than the pointwise deletion-stability conditions;
- bias small enough for a maximum;
- for ratios, a positive local first stage at every included target.

Section 7 records these limits for users.

## 3. Architecture

Three layers keep scientific meaning in adapters and arithmetic in one place.

| Layer | Owner | Responsibility |
| --- | --- | --- |
| Row adapters | Internal S3 generic `.dnn_simultaneous_rows()` in `R/utils-simultaneous.R`, with one method per supported class beside the estimator's retained-state owner (`user-dnn-np-core.R`, `user-dnn-cate-core.R`, `user-dnn-affine-ratio.R`) | Rebuild centered parameter-scale rows from retained state on the fitted deletion route; assign coordinate statuses |
| Engine | `R/utils-simultaneous.R` | Validate the row object, standardize, factor, draw, take the order statistic, compute diagnostics |
| Public surface | Exported generic `simultaneous_band()` in `R/simultaneous-band.R`, with class methods delegating to the adapter and engine; band print/frame/interval methods | Argument validation, target/parameter selection, seed scope, result assembly, plotting integration |

The adapter generic stays internal while the schema matures. Its methods are
registered through roxygen `@exportS3Method ... @noRd`, so dispatch does not
depend on the calling frame (for example, `RdistNN:::` fixture exporters);
the generic itself is not exported. Exporting it as an extension point later
requires a lifecycle decision and documentation of the row schema, as for the
existing `new_*()` registries. A new class adds one registered method that
calls `.simultaneous_rows()`, plus a public `simultaneous_band()` method.

### Row-object schema

Adapters return an internal `rdistnn_simultaneous_rows` list built by
`.simultaneous_rows()`, which enforces the schema with `internal_invariant`:

| Field | Meaning |
| --- | --- |
| `rows` | `n x K` numeric matrix of centered parameter-scale rows, columns in coordinate order, rows in training order |
| `coordinates` | Data frame: `coordinate_id` (`target_j`, or `target_j:coef` when a target has several coordinates), integer fitted `target_id`, `coef` label (`mu`, `tau`, `theta`), `estimate`, `std.error`, `included`, `reason` |
| `n`, `factor` | Training count and the jackknife factor `(n-1)/n` |
| `route` | Deletion route that produced the rows: `fast`, `loo` or `frozen` (paired ratios), and `prediction` for frozen prediction geometry |
| `meta` | Result `class`, `estimand`, theory-`scope` code (Section 4), `method`, `k`, `s`, `distance`, `jackknife`, `candidate_id`, `effective_size` of the selected targets (weight concentration, or `neff` for ratios) and `tie_rule` |

`included` is `FALSE` for coordinates the engine must exclude. Their rows may
be `NA` and are never read. `reason` uses the vocabulary of Section 5.1.

### Adapter obligations

1. **Same route as the reported standard error.** `fast` rows use frozen ranks
   with rank-shift deletions; NP/TDNN/CATE/PLQR `loo` rows use the retained
   original metric and context for deletion-specific geometry; paired ratios
   always freeze geometry. Prediction targets always use frozen training
   geometry and fast deletions, matching `predict(se.fit = TRUE)`.
2. **Standard-error invariant.** For every included coordinate,
   `sqrt(factor * colSums(rows^2))` equals the class's reported standard error
   up to the arithmetic tolerance of the existing covariance path. This is the
   primary regression check for each adapter and needs no new reference.
3. **On-demand computation.** Rows are rebuilt from retained state when the
   band is requested, as NP and CATE `vcov()` already rebuild joint
   covariance. Fits do not store an `n x K` array. Missing or inconsistent
   required state is a state error with refit guidance. A fit whose
   uncertainty was disabled reports `extra_unavailable`.
4. **Status mapping.** Class-specific availability facts map to `included`
   and `reason` without recomputing estimates.
5. **Candidate views.** A `candidate_fit()` view is an ordinary fit, so its
   adapter rebuilds rows for that candidate's order. The engine never reads
   `tuning_grid`.

Deletion engines continue to return support-shifted deletion arrays (design
13). Adapters center per coordinate before scaling, so the numerical reference
cancels exactly as it does in covariance assembly.

## 4. Adapters by result class

| Class | Rows $r_{ik}$ | Reproduces | Theory scope | Layer |
| --- | --- | --- | --- | --- |
| `rdistnn_np_result`, DNN | Centered columns of `.np_covariance_deletions()` | `se`, `vcov()` | Affine, unit coefficient: local mean with score `a - Y` | 1 |
| `rdistnn_np_result`, TDNN | The same deletions with signed two-scale weights | `se`, `vcov()` | Computational only: signed two-scale weights lie outside the single-scale development | Later |
| `rdistnn_cate_result` | Centered columns of the deletion array built by `vcov.rdistnn_cate_result()` | `se`, `vcov()` | Affine, unit coefficient; the simple benchmark | 1 |
| `rdistnn_affine_ratio_result` | $\{\hat\theta_t(L^D_{it}-\bar L^D_t)-(L^Y_{it}-\bar L^Y_t)\}/\hat\Delta_{D,t}$, the vector `g` in `.affine_ratio_covariance()` | `se`, `theta_vcov[[t]]` | Scalar affine with an observation-varying coefficient | 1, through the shared ratio adapter |
| `rdistnn_clate_result` | Inherited from the ratio adapter | As for ratios | Affine; the running example of the development | 1, first-stage caveat |
| `rdistnn_plqr_result` | $J_t^{-1}(L_{it}-\bar L_t)$ from the vector moment deletions, `p` coordinates per target | `theta_vcov[[t]]` under `theta_meat = "jackknife"` | Computational only: nonsmooth quantile score, centered at supplied `theta_eval` | Later, jackknife meat only |
| `rdistnn_gmm_result` | None (no deletion rows) | Not applicable | Overidentified two-step local GMM; separate calculation | Not planned |

The theory-scope code in the row `meta` is descriptive and never filters
output. It is `affine_reference` for exact single-scale DNN with `k = 1` in
the NP, CATE, ratio and CLATE classes. It is `computational` for TDNN, PLQR,
general `k` and asymptotic weights. Printing and plot captions use it to
state the scope. It is not a validity certificate.

**Score constructors and the registry.** Bands attach to fitted results,
because only fitted results retain the deletion rows. The exported score
constructors (`score_np_y()`, `score_cate_rho()`, `score_plqr_component()`)
are pure subset kernels for the U-statistic primitives (`score_eval()`,
`score_eval_batch()`, `score_diff_path()`). The estimators do not call them,
and the registry starts empty. Each built-in score reaches a band through its
estimator:

| Score or signal constructor | Estimator and adapter |
| --- | --- |
| `score_np_y()` | `np_dnn()` / `np_tdnn()`, NP adapter |
| `score_cate_rho()` | `cate_dnn()`, CATE adapter |
| `iv_augmented_signals()` | `clate_dnn()` / `affine_ratio_dnn()`, ratio adapter |
| `score_plqr_component()` | `plqr_dnn()`, PLQR adapter (jackknife meat) |

A custom kernel built with `new_score()` has no localized estimator, and so no
retained deletion rows, and is not covered. A scalar affine custom score can
use `affine_ratio_dnn()` with its two signals (below). General registered
scores need the unified score-localize-solve-report front end that the
[package scope](../rdistnn_roadmap.md) lists as not implemented. That front
end would supply the row adapter of Section 3 once for every score it solves.

**Scalar affine scores.** `affine_ratio_dnn()` with supplied signals
$(-b, B)$ represents every scalar affine score $\psi=Ba+b$, including
observation-varying coefficients such as the residualized slope. No separate
scalar affine adapter is needed. The coordinate schema still supports `p > 1`,
so a future matrix-affine estimator supplies rows
$-\widehat B(x_t)^{-1}(\text{centered coefficient deletion rows at the root})$
for its selected contrasts without engine changes.

**Ratios.** The adapter uses the same division-before-combination as
`.affine_ratio_covariance()`. That avoids squaring the denominator and keeps
the numerator–denominator cross term. Deleted denominators may be zero
without making the rows undefined. Never form deleted ratios.

**PLQR.** Under `theta_meat = "jackknife"`,
`theta_vcov[[t]] = J^-1 moment_vcov[[t]] J^-T`, with `moment_vcov` the
`(n-1)/n` deletion covariance of the localized vector moment, so the stated
rows reproduce it exactly. The analytic meat
`tau(1-tau) sum_i w_i tilde_D_i tilde_D_i'` has no deletion rows and no
defined cross-target analogue. Requests under it report `extra_unavailable`
with the refit action `theta_meat = "jackknife"`. The band is centered at the
supplied `theta_eval`, exactly as `confint()` is, and inherits its
`theta_source` attribute. The density-backed bread gate of design 15 applies
unchanged.

**GMM.** The reported covariance is $(\hat D'\hat\Omega^{-1}\hat D)^{-1}/n_{\mathrm{eff}}$
with $\hat\Omega=\sum_iw_ig_ig_i'$ on the limit scale. Influence rows
$w_iAg_i$ would give $\sum_iw_i^2Ag_ig_i'A'$ instead, so they do not reproduce
the reported covariance. That is a weighted score-cross-product calculation
distinct from the frozen jackknife, as design 17 already distinguishes for
ratios. `simultaneous_band()` has an explicit GMM method that rejects the
object with this explanation, rather than falling through to a generic
dispatch error.

### 4.1 Implementation layers

**Layer 1** delivers single-scale DNN fits from `np_dnn()`, `cate_dnn()` and
`clate_dnn()`:

- Exact and asymptotic DNN weights and every supported `k` produce rows
  through the same code. Fits outside exact `k = 1` carry the `computational`
  scope code.
- The ratio adapter is implemented once on `rdistnn_affine_ratio_result`,
  which CLATE inherits. Supplied-signal ratios from `affine_ratio_dnn()`
  therefore use the same adapter and tests. Adding a class gate to exclude
  them would only remove a working path.

Layer 1 contains:

- the engine of Section 5;
- `simultaneous_band()` for fitted targets, including `candidate_fit()` views;
- the band's `print()`, `as.data.frame()` and `confint()` methods;
- the joint ratio `vcov()` decision of Section 6;
- the tests of Section 10 for these classes;
- the documentation updates listed in Section 8.

**Later layers**, each with its own scope statement and tests, add:

- TDNN fits from `np_tdnn()`;
- PLQR under the jackknife meat;
- bands at prediction targets (`newdata`, `X0`, `x0`);
- the Stata companion.

The plotting `band` argument, originally listed here, is implemented for the
layer-1 classes (Section 6).

In layer 1, `simultaneous_band()` rejects TDNN, PLQR and GMM fits before any
row construction. It signals `argument_invalid` for `object`, naming the
supported fits. TDNN shares `rdistnn_np_result`, so the NP method checks the
validated retained `.model$kind` and accepts only `"dnn"`.

## 5. The shared engine

### 5.1 Inclusion and statuses

A coordinate is included when its estimate is finite, its standard error is
finite and strictly positive, its class availability fact holds, and its
standardized row is finite. Class facts are `status$wald_available` for
ratios, finite coefficient covariance for PLQR, and a finite `se` for NP and
CATE.

| `reason` | Meaning |
| --- | --- |
| `ok` | Included |
| `estimate_unavailable` | Nonfinite estimate, including ratio statuses other than `ok`, recorded with the original status |
| `zero_variance` | Standard error exactly zero; no studentized coordinate exists |
| `covariance_unavailable` | Covariance failed or was unavailable for this coordinate |
| `numerical_failure` | Standardization produced a nonfinite entry, or a standardized column whose norm departs from one by more than `sqrt(.Machine$double.eps)`, which identifies rows inconsistent with the reported standard error |

Excluded coordinates remain in the result table with missing simultaneous
bounds. One `partial_result` warning per public call summarizes them under the
bounded-copy rules of design 05. The band is simultaneous over the included
coordinates only, and the result records that set. If no coordinate is
included, the result is returned with a missing critical value and the same
warning. Paired ratios can legitimately be unavailable at every target, so
this is not an error.

### 5.2 Standardization and range

Form $u_{ik}$ by dividing each centered row by its standard error and
multiplying by $\sqrt{(n-1)/n}$ before any product or square. This mirrors
the ratio adapter's division-before-combination. The division of a finite row
entry by a positive finite standard error is correctly rounded and, for
consistent rows, bounded by one in magnitude, so standardization needs no
binary range normalization; every later product acts on unit-scale entries.
Rows of subnormal magnitude carry only the precision they already have, which
scaling cannot restore. Columns then have unit norm up to rounding, and the
engine does not renormalize them silently (Section 5.1).

Adapters center deletion arrays with `.simultaneous_center()`, which subtracts
an observed reference (`.numeric_signal_level()`) before the mean. Ratio rows
keep the existing `.affine_ratio_centered()` and `.affine_ratio_score_rows()`
arithmetic shared with `.affine_ratio_covariance()`, so their marginal
variances are bit-identical to the stored ones.

### 5.3 Factorization and draws

Let $U$ be the `n x K_inc` standardized matrix of included coordinates. Compute
the thin singular value decomposition $U=PSQ'$ and keep singular values above
`max(n, K_inc) * 2^-52 * max(S)`. This is the same relative cutoff convention
as the fitted Mahalanobis geometry (design 18), and it defines the numerical
rank `r`. Draws are

$$
G^*=Q_rS_r\eta,\qquad \eta\sim N(0,I_r),
$$

which has exactly the conditional law of $U'\xi$, because $P_r'\xi\sim N(0,I_r)$.
This one route handles singular correlation, `K_inc > n` and near-duplicate
targets without adding a ridge to the statistical law. A Gram eigendecomposition
would square the conditioning and is not used.

Cost is $O(nK_{inc}\min(n,K_{inc}))$ for the decomposition and $O(BK_{inc}r)$
for `B` draws. Memory for the rows is the same order as the existing joint
`vcov()` path. Draws are generated and reduced to maxima in deterministic
column-major chunks, so the `B x K_inc` draw matrix is never held at once. The
chunk size does not affect the random stream; results agree up to BLAS rounding.

### 5.4 Rank-one exactness

If `r = 1` (one coordinate, or coordinates that are perfectly correlated up to
sign), $\max_k|G^*_k|=|\eta|$ exactly. The critical value is then
$z_{1-\alpha/2}$ and no random numbers are consumed. A single target therefore
reproduces its pointwise Wald interval exactly.

### 5.5 Critical value and Monte Carlo accuracy

With maxima $M_1,\dots,M_B$, the critical value is the order statistic
$M_{(k^*)}$ with $k^*=\lceil(1-\alpha)(B+1)\rceil$. Validation requires
$k^*\le B$. The default `draws = 9999` gives $k^*=9500$ at the 95 percent
level. With exchangeable draws, the rank-$k^*$ order statistic exceeds an
independent draw from the same conditional law with probability exactly
$k^*/(B+1)$. This choice fixes the finite-draw calibration of the simulated
quantile.

The result reports a distribution-free Monte Carlo interval for the ideal
quantile. It uses order statistics $M_{(k_{lo})}$ and $M_{(k_{hi})}$, with
ranks from the 0.5 and 99.5 percent binomial$(B,1-\alpha)$ quantiles. It also
reports the pointwise and Šidák values from Section 2, the numerical rank and
the included/total coordinate counts. A Monte Carlo endpoint whose rank falls
outside `1..B` is missing. The rank uses
`ceiling(level * (B + 1) * (1 - 2 * .Machine$double.eps))`, so rounding of the
product cannot raise it by one. Estimated values can fall slightly
outside the deterministic bounds through Monte Carlo error. They are reported
as computed and never clamped.

### 5.6 Random-number scope

`seed = NULL` draws from, and advances, the caller's stream. An integer
`seed` follows the package convention for public seeded entry points: capture
with `.rdistnn_rng_restore()` before seeding, register restoration with
`on.exit()`, then call `set.seed(seed)`. The result records the seed, the RNG
kind and normal kind, `draws`, and the rank `r`. Repetition requires the same
seed, RNG configuration, draw count and included coordinate set in the same
order, because `r` determines how many normals each draw consumes.

### 5.7 Supplied multipliers for deterministic fixtures

The internal entry point `.simultaneous_band_multipliers()` accepts a supplied
`B x n` multiplier matrix $\Xi$.
It computes maxima of the rows of $\Xi U$ through the same standardization,
reduction and order-statistic code. The decomposition is not involved, so
results do not depend on rank decisions or singular-vector signs. This route
supplies cross-language fixtures and exact equality tests. Equal seed values
in R and Stata do not produce equal draws (design 09). The public route is
always the decomposition.

## 6. Public interface

### Generic and arguments

```r
simultaneous_band(object, level = 0.95, target = NULL, parm = NULL,
                  draws = 9999L, seed = NULL, ...)
```

| Argument | Contract |
| --- | --- |
| `object` | A supported fitted result or `candidate_fit()` view |
| `level` | Scalar in (0, 1), validated by the shared probability validator |
| `target` | Integer-valued target indices, validated like plot selectors; defaults to all targets |
| `parm` | Coefficient names or indices for vector-parameter classes; must be `NULL` for scalar classes |
| `draws` | Integer count with $\lceil(\mathrm{level})(B+1)\rceil\le B$ |
| `seed` | `NULL` or an integer scalar, scoped as in Section 5.6 |

All validation precedes row construction (design 03). `target` and `parm`
define the family. Documentation states that the family must be chosen before
seeing outcome-based results.

In a later layer, classes that support uncertainty for new profiles (NP,
CATE and paired ratios) accept exactly one of `newdata`, `X0` or `x0`. They resolve it
through `.dnn_resolve_prediction_targets()` and build rows on the prediction
route. This reuses the shared prediction boundary without adding a target
convention.

### Result

`simultaneous_band()` returns `rdistnn_simultaneous_band`:

| Field | Meaning |
| --- | --- |
| `table` | One row per selected coordinate: `coordinate_id`, `target_id`, `coef`, `estimate`, `std.error`, simultaneous `conf.low`/`conf.high`, `pointwise.low`/`pointwise.high` at the same level, `included`, `reason` |
| `critical_value`, `level` | $\hat c_{1-\alpha}$ (missing when nothing is included) and the level |
| `diagnostics` | `pointwise`, `sidak`, `monte_carlo` interval, numerical `rank`, rank-one `exact`, `included` and total `coordinates`, `order_rank` ($k^*$), `draws`, draw `route` (`decomposition` or `supplied`) |
| `rng` | `seeded`, `seed`, RNG `kind` and `normal_kind` |
| `meta` | Adapter `meta`, deletion `route`, `created_with_version` |

Methods: `print()` (critical value, counts, rank, draws, scope caption),
`as.data.frame()` (the table), and `confint()` (simultaneous bounds as a
matrix). `confint()` accepts only the band's own `level` and signals
`argument_invalid` otherwise, because a band cannot be rescaled to another
level without new draws. The original fit is not modified.

### Existing generics

`confint()` on fits stays deterministic and pointwise. Bands are a separate
object because they carry Monte Carlo state, diagnostics and an inclusion set
that a matrix of bounds cannot represent. There is no `type =` switch on
`confint()` and no alias.

**Plotting (implemented).** `plot_estimates()` and the `plot_data_estimates()`
methods accept a precomputed band through a `band` argument placed before
`...`; `autoplot()`, `plot()` and the estimates panel of `plot_dashboard()`
pass it through. Plotting never draws multipliers.

- *Fit identity.* A band attaches only to the computation that produced it:
  the same result class, `n`, `m`, `method`, `k`, `s`, `jackknife` and
  `candidate_id`, and identical `estimate` and standard error at every band
  coordinate (`.plot_check_band()`). The class check matters because a
  regression and a CATE fit on the same signal have identical estimates. A
  band may cover a subset of the plotted targets; the remaining targets keep
  their pointwise intervals. Otherwise the call signals `argument_invalid`
  for `band`.
- *Level.* An omitted `level` adopts the band's level; a different supplied
  level signals `argument_invalid` for `level`, as for the band's `confint()`.
- *Frame.* With a band, `plot_data_estimates()` adds `sim_lower`, `sim_upper`
  and `sim_reason`, joined by target and coefficient, and an
  `attr(, "simultaneous")` summary. Without a band the frame, layers and
  captions are unchanged.
- *Layers.* Profile panels draw a lighter outer simultaneous ribbon under the
  pointwise ribbon, split at unavailable or unselected targets with the shared
  run splitting. Forest and pointrange panels draw thin simultaneous segments
  around thicker pointwise segments. `shade_significant` marks targets where
  the simultaneous band excludes zero.
- *Captions.* They name each drawn interval and report the level, included
  and plotted targets, the critical value beside the pointwise value and
  excluded targets. Profile captions add that coverage holds at the evaluated
  targets only, not between them. The honesty caption stays last.
- *Exclusions.* Candidate comparisons (`candidates =`), PLQR and local IV-GMM
  frames reject a band with `argument_invalid`; a candidate view plots with
  a band computed from that view.

**Decision on ratio `vcov()` (implemented in layer 1).**
`vcov.rdistnn_affine_ratio_result()` previously returned a list of `1 x 1`
matrices, while NP and CATE return the joint target covariance. Stata CLATE
already posts the joint `m x m` matrix in `e(theta_vcov)`. The ratio method now
returns the joint matrix built from the same rows (`.affine_ratio_rows()`),
named by target, and `target` selects indices. Its diagonal is bit-identical
to the stored marginal `theta_vcov`, which is unchanged. Targets without an
available ratio variance have missing rows and columns; exact zero score
variance stays zero. This is a documented public change under the
early-development policy, with no compatibility shim. The engine does not
depend on any `vcov()` shape. PLQR and GMM keep their per-target lists.

## 7. Scope of the inferential claim

Package documentation for the band repeats these limits. They are not runtime
filters.

- **Prespecified finite family.** Targets fixed by design or by covariates
  alone. Targets chosen after looking at outcome-based estimates are not
  covered.
- **Evaluated targets only.** The band says nothing between targets. A
  continuum band would need certified grid approximation or rank-face
  arguments, which the package does not provide.
- **Default tuning.** `tuning_dnn_paper()` uses
  $s=\lambda n^{(k_x+1)/(k_x+2)}$, which is $n^{3/4}$ for $k_x=2$. That
  schedule yields small effective sizes. Exploratory simulations in the
  follow-up research found substantial simultaneous undercoverage at small
  effective sizes, even with known nuisances. The result reports the
  effective sizes of included targets. No effective-size cutoff is imposed,
  consistent with the absence of other automatic thresholds.
- **Candidates.** A band for a `candidate_fit()` view refers to that fixed
  order. Comparing bands across grid candidates is descriptive sensitivity
  analysis, not post-selection inference.
- **Bias.** A maximum needs smaller bias than a pointwise interval.
  Undersmoothing and spatial bias are not checked.
- **Ratios.** A positive local first stage is assumed at every included
  target. The band is not weak-instrument-uniform, and `ratio_confidence_set()`
  remains a pointwise inversion.
- **Weighting.** Exact single-scale DNN with `k = 1` is the reference
  development. General `k`, asymptotic weights and TDNN are computational
  support only.
- **Ties and sampling.** Inference with persistent distance ties is not
  established, and the existing tie warning applies once per call. Rows assume
  independent observations, without cluster or survey design.
- **Nuisance learners.** Predictions are frozen. No learner condition is
  checked, and uniform validity requires stronger nuisance conditions than the
  pointwise theorem.

## 8. Conditions, messages and lifecycle

| Situation | Condition |
| --- | --- |
| Fit without active uncertainty (`se = FALSE`, `jackknife = "none"`) | `extra_unavailable`, refit with `se = TRUE` and an active jackknife |
| Fit outside the implemented layer: TDNN and PLQR in layer 1, GMM always | `argument_invalid` for `object`, naming the supported fits; the GMM message explains the weighted-moment covariance (Section 4) |
| PLQR without `theta_meat = "jackknife"` or density, once PLQR is supported | `extra_unavailable` naming the required refit options |
| Invalid `level`, `draws`, `seed`, `target`, `parm` | `argument_invalid` before row construction |
| Missing or inconsistent retained state | State error with refit guidance |
| Excluded coordinates | One `partial_result` warning per call |
| Exact distance ties, weak localization | Existing per-call notices reused from the reporting context, not repeated per consumer |

Mark the generic, methods and plot argument as experimental in help, articles
and pkgdown without runtime warnings solely for the label (design 07). Layer 1
updated every statement that bands are not supplied: the roadmap, design notes
07, 13 and 17, the getting-started, notation, conditional-LATE and
conditional-LATE inference articles, and the CATE, NP, ratio and package help.

## 9. Stata companion

Stata shares the definition: centered parameter-scale rows, standardization,
the `(n-1)/n` factor, the rank cutoff, rank-one exactness and the
$\lceil(1-\alpha)(B+1)\rceil$ order statistic. Stata CATE already posts the
joint `e(V)` and CLATE the joint `e(theta_vcov)`. Those posted matrices
determine the same conditional law, so a postestimation routine may factor the
posted correlation matrix if rows are not retained. Its draws then differ from
R's even in law-equivalent cases, so parity is tested through the following
fixtures, never through seeds:

- exported deterministic fixtures for the supplied-multiplier route when rows
  are available;
- the rank-one and pointwise/Šidák bounds;
- the order-statistic rule.

Command naming and display follow the Stata repository's conventions and its
implementation guidance. The Stata routine follows once the R layer-1
interface is stable, and it covers the same fit families.

## 10. Testing contract

Each item extends the existing behavior owner in `tests/testthat/` (design 09).

1. **Standard-error invariant** for every class and route of the implemented
   layer. Layer 1 covers:
   - NP DNN `fast` and `loo`;
   - CATE `fast` and `loo`;
   - ratio and CLATE frozen;
   - candidate views.

   Later layers add TDNN, the PLQR jackknife meat and prediction targets.
2. **Joint covariance identity:** `factor * crossprod(rows)` equals NP/CATE
   `vcov()` and the new joint ratio `vcov()`.
3. **Rank one:** a single target, and proportional rows, give exactly
   $z_{1-\alpha/2}$ and leave the RNG state unchanged.
4. **Orthogonal rows:** standardized columns orthogonal by construction give a
   critical value within its Monte Carlo interval of the Šidák value at large
   `draws`.
5. **Deterministic bounds:** pointwise value no larger than the critical value,
   and the critical value no larger than the Šidák value, both within Monte
   Carlo tolerance; never clamped.
6. **Law equivalence:** $Q_rS_r^2Q_r'=U'U$ to rounding. The decomposition and
   supplied-multiplier routes agree within Monte Carlo tolerance.
7. **Reductions on identical multipliers:** CLATE with $\phi_D=1$ and the CATE
   fit on the same signal give identical bands through the supplied-multiplier
   route.
8. **Invariances:**
   - permuting observations (with the multiplier matrix permuted the same way)
     leaves maxima unchanged;
   - adding a constant to NP outcomes or CATE signals leaves widths unchanged.
9. **RNG scope:**
   - seeded calls repeat;
   - seeded calls restore an existing or absent `.Random.seed`;
   - unseeded calls consume the caller's stream.
10. **Mixed statuses:** zero-denominator, zero-variance and failed-covariance
    targets are excluded with reasons, with one warning and unaffected
    neighbors. An all-excluded fit returns a missing critical value.
11. **Serialization:** bands from a saved and restored fit equal those from the
    original under the same seed.
12. **Validation and conditions:** every argument and unsupported-object
    branch, with condition codes, including layer-1 rejection of TDNN, PLQR
    and GMM fits.
13. **Plotting:** rendered band layers and captions; rejection of a band from
    another fit, class, candidate or selection.
14. **Performance:** a `tools/bench/` case for scaling in `n` and `K`, with
    chunked draws keeping memory bounded.

Layer 1 covers items 1–12 and 14; the plotting layer covers item 13 in
`test-plot-data-contracts.R`, `test-plot-builders-contracts.R`,
`test-plot-estimate-rendering.R`, `test-clate-plots.R` and the opt-in vdiffr
baselines. Engine items live in
`test-simultaneous-engine.R`; adapter, public-interface and status items in
`test-simultaneous-band.R`; the joint ratio covariance in
`test-user-affine-ratio-methods.R`; and the shared seed contract in
`test-seeded-rng-scope.R`. Independent row oracles in `helper-simultaneous.R`
use explicit finite-subset deletion weights. The benchmark is
`tools/bench/bench_simultaneous.R` (`run_bench.R simultaneous`).

## 11. Compatible extensions

The row abstraction supports these without engine changes:

- **Contrast matrices.** Linear combinations across targets or coefficients
  use rows `R %*% t(L)`, for example differences between reporting profiles.
- **Multi-parameter affine estimators.** These supply inverse-coefficient rows
  for selected contrasts.
- **A unified score front end.** Solving registered scores locally needs only
  one row adapter to give every such score a band.
- **Alternative laws on the same rows.** With-replacement frozen-row resampling
  is one example; it needs its own justification.
- **One-sided bands.** These use $\max_kG_k^*$ or $\max_k(-G_k^*)$.

Each needs its own scope statement and tests. Continuum bands, simultaneous
score-test inversion for ratios and a GMM adapter need new statistical
justification first.
