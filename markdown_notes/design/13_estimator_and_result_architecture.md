# Estimator and result architecture

This document describes the shared implementation and presentation contracts.
Read the [interface policy](01_interface_standardization_decisions.md),
[shape contract](04_api_shapes_and_input_formats.md) and
[validation policy](03_input_validation_contract.md) for boundary rules.

## Computation layers

High-level estimators validate options and the selected input interface, resolve
columns and targets, and convert inputs to numeric matrices and vectors. Core
computation then builds weights, evaluates signals or moments, calculates the
estimate and uncertainty, and assembles a classed result. Optional `return`
fields are additive. Lower-level primitives keep explicit numeric interfaces.

Reuse the distance/ranking, rank-weight, tuning, validation and jackknife layers.
Compiled routines implement the same numerical contract as their R fallbacks;
they do not define another API. Keep user-facing validation at the R boundary.

Estimator files own public input resolution and fit assembly. NP, CATE and
PLQR tuning callbacks live in their respective `user-dnn-*-grid.R` modules,
alongside the existing affine-ratio grid adapter. Retained-state and numerical
support live in `*-core.R`; public reporting and prediction methods live in
`*-methods.R`. Keep inference differences in the estimator adapters when
sharing structural grid policy.

Jackknife covariance paths subtract a common numerical reference per target
and signal before summing deletions. Choose that reference only from the union
of observations with nonzero weight in any deletion. A nonzero entry at rank
`r` in the `n-1` table can use original ranks `r` and `r+1`; support must include
both and expand to every member of an intersecting target-specific
exact-distance group.
Ignore unused observations before subtraction, including extreme values
that could overflow despite their zero weights. Signed TDNN tables use nonzero
support. Asymptotic tables retain all represented nonzero weights without an
extra cutoff or normalization. Covariance calculations keep the shifted values;
requested raw deletion estimates restore the common weighted offset. Explicit
deletion algorithms remain available and use the same centering rule. When a
reference path recomputes geometry, determine its union from the actual deletion
weights rather than imposing frozen full-sample ranks.

## Distinct result classes and common interfaces

| Result | Main quantity | Uncertainty and interpretation |
| --- | --- | --- |
| `rdistnn_np_result` (including TDNN) | `mu` | Conditional mean, `se`, joint target covariance |
| `rdistnn_cate_result` | `tau` | Conditional effect, `se` and on-demand joint target covariance |
| `rdistnn_affine_ratio_result` / `rdistnn_clate_result` | `theta`, paired `components` | Component covariance, ratio variance and per-target computational status |
| `rdistnn_plqr_result` | `moment`, supplied `theta_eval` | Moment diagnostics; coefficient inference requires the documented sandwich |
| `rdistnn_gmm_result` | Solved `theta` | GMM covariance, convergence and identification diagnostics |

CLATE inherits from `rdistnn_affine_ratio_result`, not `rdistnn_cate_result`. A shared display
does not make distinct estimands or covariance calculations interchangeable.
PLQR evaluated moments must remain distinguishable from solved coefficients.

Preserve finite estimates when a documented partial-inference route encounters
arithmetic range limits. GMM finite differences can overflow after valid finite
callback evaluations; requested Jacobian diagnostics may retain that arithmetic
state only with unavailable or disabled coefficient uncertainty. Callback
returns remain strictly finite. PLQR checks the final assembled sandwich as
well as its bread/inverse, retaining coefficients and moments with unavailable
uncertainty and an accurate rescaling warning. A current fit returned by the
constructor must remain reportable with or without optional diagnostics.

Existing generics select the relevant adapter from the result class:
`summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `diagnostics()`,
`plot_data_estimates()`, `candidate_fit()` and `candidate_fits()`, where each
class documents support. Builders consume common tables rather than guessing
the meaning of similarly named raw fields. Do not change a fit's class merely
to reuse another estimator's methods.

CATE and ratio summaries use a coefficient table with `estimate`, `std.error`,
`statistic`, `p.value`, `conf.low` and `conf.high`. Ratios additionally retain
component uncertainty and target-status tables. Undefined or zero-score
variance targets can have unavailable Wald bounds even when covariance was
requested; retain these rows and report their status.

## Shared prediction boundary and retained state

NP, CATE and paired-ratio/CLATE methods validate their own fitted scientific
state, then resolve `newdata`, `X0` or `x0` through
`.dnn_resolve_prediction_targets()` in `R/user-dnn-prediction.R`. The shared
boundary owns interface exclusivity, tabular column extraction and finite
canonical target matrices. Explicit target resolution delegates to the same
`.dnn_resolve_targets()` used by estimator wrappers. Tabular models retain
resolved covariate names, so numeric fit-time selectors do not become positional
selectors in reordered prediction data.

Retained state follows the same structural grammar: canonical `x_mat`, resolved
`x_cols`, weight controls (`method`, `k`, `s`, `normalize`) and geometry
(`distance`, `ctx`, cached ranks where available). Signal fields remain
explicit about their meaning: NP uses `y_vec`, CATE uses `psi`, and paired
ratios use a two-column `signal`. TDNN adds `s1`, `s2` and `dim`. Common
candidate adapters update the retained order; estimator adapters own the
resulting means, effects or paired covariance/status quantities. Sharing the
target boundary does not change these inference contracts.

Keep one canonical model-level localization cache in `ranks`, `dx` and
`groups`, including paired-ratio and CLATE fits. Diagnostics, tuning and
candidate views consume those fields; derive order permutations from the
validated ranks when needed. Do not retain or read an alternative nested
geometry record, or rebuild missing current fields from an older layout.

`R/user-dnn-geometry.R` owns `.dnn_fitted_geometry()` for NP/TDNN, CATE, PLQR,
GMM and paired-ratio/CLATE fits. It resolves the specification and training context once,
retains a setup-free specification for prediction, and separately retains the
original resolved specification/context for explicit deletion refitting. Registry
replacement therefore cannot change a saved fit. NP/TDNN, CATE and PLQR `loo` keep
their established deletion-specific geometry; paired-ratio `loo` remains the
frozen-rank reference. Custom closures with mutable external state retain their
own reproducibility obligations.

GMM resolves optimizer starts independently for each target: an explicit
vector or target-column matrix takes precedence over the model callback, then
zero is the fallback. Do not introduce an implicit previous-target warm start.
Discover moment dimensions at the first actual target start and reuse that
start once. Invalid start/moment/Jacobian returns and unexpected callback errors
stop immediately; do not retry at zero or search later targets to conceal a
callback failure. Models must supply evaluators defined at the starts and trial
values requested by their optimizer. A finite-moment quadratic calculation
outside numeric range can receive the optimizer's finite penalty; an arbitrary
callback exception or promoted warning cannot.
Its retained fitted geometry also supplies later weight reconstruction.
Nonfinite local information cannot produce a valid zero covariance through
matrix inversion: retain fitted coefficients, warn about rescaling, and leave
coefficient uncertainty unavailable. A finite singular information matrix keeps
the existing unavailable-inference behavior.

An explicitly detected unavailable local moment-covariance inversion can retain
a failed target row and its numerical reason. This is a returned numerical
fact, not recovery from an arbitrary condition. Summarize these rows once per
public call. Nonfinite operands and the existing reciprocal-condition cutoff
identify unavailable inversion; unexpected host solver/resource errors propagate.

Tie policy is retained with the fitted state as
`exact_distance_block_averaging_v1`. High-level rankings use exact represented
selected-metric distance, then original row index. For each target, average the
assigned weights over every observation with the same represented distance;
the groups can differ across targets. Equal raw covariates are one special case,
and distinct profiles at equal distance belong to the same group. No tolerance
or rounding merges nearby distances. Signals and nuisance values never define
groups. Preserve each group's signed or unnormalized mass, including assigned
zero weights beyond nominal support. Individual weights, support and ESS can change.

Distance-aware weight results retain an `n x m` group matrix internally; fitted models retain
`.model$groups` alongside cached ranks and the policy. Reuse validates the
policy, dimensions, rank permutations and target-specific group membership.
Incomplete state or an earlier policy requires a clear refit error, including
objects created by 0.1.2. Bare supplied rank/order APIs retain strict-order
semantics unless distances are retained alongside those orders; then distances
define groups while the supplied permutations remain authoritative.

The reporting architecture reuses these groups and derived tie facts
across candidate, diagnostics, prediction and plot consumers within one public
operation. After current-state validation, prepare call-local facts once;
reporting must not recompute distances, sort or rebuild groups for each
consumer. Do not store an unchecked derived tie flag or reporting scope in a
fit. Recompute facts when geometry actually changes, including deletion-specific
refitting. Keep the reporting context separate from scientific distance `ctx`;
[the message policy](05_error_messages_and_warnings.md) owns warning scope and
[the testing policy](09_testing_and_regression_policy.md) owns reuse evidence.

For a group occupying ranks `a:b`, give each observation
`sum(w_n[a:b]) / (b-a+1)`. Every deletion removes the actual observation,
updates ranks, and repeats this operation on survivors with `w_(n-1)`. Deleting
a member leaves `b-a` survivors, each using the corresponding mass divided by
`b-a`; a deleted singleton contributes no signal. Use existing shared block
kernels per target rather than rebuilding an `n x n` deletion-weight matrix.
Common deletions retain paired-signal and cross-target covariance. Signed TDNN
weights follow the same averaging without absolute values or renormalization.
PLQR/GMM calculations use the actual averaged localization weights.

Fit, prediction, candidate, diagnostics and weight-plot paths agree on these
weights. A rank table alone does not supply realized ESS or concentration when
distances tie. Warn once per public call: the paper assumes a continuous distance
distribution, under which old and new policies agree almost surely, while
inference for persistent distance ties is not established. Averaging does not
establish a uniform MSE improvement. Preserve the existing fast frozen-geometry versus
NP/TDNN/CATE/PLQR `loo` deletion-refitting distinction; paired ratios freeze
geometry on every route and share the same groups and weights for both signals.

## CATE joint covariance

CATE descriptive metadata are `meta$signal_source` (`"aipw"` or `"supplied"`)
and `meta$created_with_version` (the original fit's loaded package version).
The constructor classifies its
actual input branch: a supplied vector takes precedence over nuisance selectors
and remains supplied regardless of its values or column name. Resolve the
creation version from the executing namespace, without an installed-copy lookup,
Git or network. Candidate views preserve the original creation version.
`.cate_result_meta()` in `R/user-dnn-cate-core.R` validates current metadata for
summaries, candidate views and printed descriptions. Objects from older
development schemas require refitting. Prediction outputs retain their ordinary vector, matrix
or `list(fit, se.fit)` types and attributes.

Fresh built-in CATE uses AIPW with propensity and both arm-specific outcome means;
the pooled-mean normalized Robinson constructor remains removed. Supported
retained-state operations reuse the current fitted signal. Source labels describe entry routes;
neither provenance nor numerical reuse establishes identification, nuisance
accuracy/stability, localization bias or pointwise inference. The detailed
[CATE input guide](https://JakobJuergens.github.io/RdistNN/articles/getting-started.html#conditional-average-treatment-effects)
owns user guidance.

CATE also exposes `vcov()` from retained frozen signals, without requiring
optional weights. Common deletion rows supply cross-target covariance;
`fast` freezes fitted geometry while `loo` uses the retained original metric
and inference context for deletion-specific refitting. A missing original
context field differs from an explicitly retained `NULL`. Covariance requires
an active fitted jackknife, preserves zero/singular matrices and follows
coefficient target names. This calculation does not establish joint inference
assumptions. Printing reports order fractions descriptively and causal
diagnostics summarize existing quantities without warning thresholds or schema changes.

## Nonparametric regression reporting and prediction

DNN and TDNN regression share `rdistnn_np_result` methods for `summary()`, `coef()`,
`confint()`, `vcov()`, `nobs()` and `predict()`. For NP/TDNN and CATE, `nobs()`
returns the training observation count, distinct from target count or local
effective sample size. The adapter retains canonical training
outcomes/covariates, resolved weight controls, column names and fitted distance
specification/context independently of optional extras. Resolving a registered
metric at fitting time protects saved fits from subsequent registry changes.
Prediction passes the full retained training matrix and fitted context to the
metric, never the new targets as a training sample. Custom metrics own the
contract to respect their supplied context; arbitrary callable side effects
cannot be frozen by the package.

`vcov()` constructs the full joint estimator covariance across targets from
common deletion rows, preserving off-diagonal dependence. It calculates this
on request instead of retaining an additional quadratic target-size matrix in
every fit. Candidate views update the retained order, so covariance and
prediction reconstruct the selected candidate.
Required retained signals, nuisance arrays, provenance and inference declarations
are validated at the common reporting/reuse boundary. Duplicated metadata/model
controls must agree; a feasible order alone does not establish that both views
use the same order. Compare actual duplicated controls, retaining legitimate
registered aliases and single-owner settings. These checks validate schema and
redundant declarations without recomputing estimates or invoking user callbacks. The fitted covariance matches
the stored SE calculation: `fast` uses frozen ranks, while the explicit `loo`
reference recomputes deletion geometry using the original context. Prediction
uncertainty always uses frozen training geometry and fast rank deletions.

NP summaries follow the CATE coefficient-table grammar, labeling local means.
Absent uncertainty stays missing; covariance/interval extraction requires an
active fitted jackknife. Prediction can independently request uncertainty from
a fit with `se = FALSE` when deletion orders are feasible. Exact zero variance
is retained as zero SE/covariance. The shared computational Wald grammar
reports collapsed bounds; nonzero means give infinite statistics and zero
p-values, while zero-over-zero statistics and p-values are undefined. These
outputs do not establish negligible bias or valid coverage. This is pointwise
reporting. Experimental simultaneous bands over prespecified fitted targets are
a separate result (`simultaneous_band()`), built from the same deletion rows
under [design 20](20_simultaneous_inference.md); fitted `confint()` stays
pointwise.

Stored prediction selectors retain original data-frame column names, including
repeated selectors and matrix-valued columns, separately from canonical matrix
column labels. Neighbor extras request ranks internally without exposing
unrequested extras.

## Implementation ownership

| Responsibility | Shared module or helper | Estimator adapter owns |
| --- | --- | --- |
| Covariance arithmetic | `R/utils-covariance.R` | Statistical normalization, result classes and per-target failure statuses |
| Fit input routes and canonical matrices | `R/user-dnn-inputs.R` | Allowed signal/selector combinations and estimator-specific validation |
| Mahalanobis geometry | `R/dist_mahal.R` | Retained fitted context; existing L2 engines evaluate projected norms |
| Prediction target interface | `.dnn_resolve_prediction_targets()` in `R/user-dnn-prediction.R` | Fitted-state validation and method-specific signal/uncertainty |
| NP retained state and joint covariance | `R/user-dnn-np-core.R` | Local means and DNN/TDNN controls; public methods in `R/user-dnn-np-methods.R` |
| CATE retained-state and deletion adapter | `R/user-dnn-cate-core.R` | Frozen signal meaning, geometry requirements and descriptive provenance; public methods in `R/user-dnn-cate-methods.R` |
| PLQR score arithmetic, coefficient sandwich and retained prediction state | `R/user-dnn-plqr-core.R` | Density-backed bread, distinct moment/coefficient uncertainty and supported prediction inputs |
| Exact-distance groups, weight averaging and policy validation | `R/distance-blocks.R` | Retain per-target distances/groups; choose geometry refitting versus frozen geometry |
| DNN rank weights | `.dnn_rank_weight_spec()` in `R/user-dnn-core.R` | Exact/asymptotic rule, `k`, `s`, normalization |
| Order and candidate identities | `.dnn_resolve_s()` in `R/user-dnn-tuning.R` | Statistical feasibility and tuning specification |
| Grid evaluation, cache reuse and common descriptive policy | `R/user-dnn-grid.R` | Estimate/SE callbacks and target-specific statuses in `user-dnn-np-grid.R`, `user-dnn-cate-grid.R`, `user-dnn-plqr-grid.R` and `user-dnn-affine-ratio-grid.R` |
| Shared deletion orchestration | `R/user-dnn-jackknife.R` | Signal meaning, geometry refitting and statistical normalization |
| Paired ratios | `.affine_ratio_evaluate()` | CLATE signal construction and IV metadata |
| Candidate views | `R/candidate-fit.R` | Every candidate-dependent estimate, covariance and optional extra |
| Tidy estimate frames | `R/plot-data.R`, `R/plot-common.R` | Estimate scale, coefficient names and unavailable bounds |
| Estimate and weight panels | `R/plot-estimates.R`, `R/plot-weights.R` | Tidy extractor and meaningful reference lines |
| Overlap and influence | `R/plot-overlap.R`, `R/plot-influence.R` | Treatment versus instrument arms; single versus paired score residuals |
| Tuning and dashboards | `R/plot-tuning.R`, `R/plot-dashboard.R` | Frozen-state grid adapter and appropriate diagnostics |

The [tuning contract](14_integrated_tuning_grid_reuse.md) specifies grid
schemas and reuse. The [ratio contract](17_clate_ratio_inference.md) specifies
paired uncertainty. The [PLQR rationale](15_plqr_variance_estimation_rationale.md)
explains why moment uncertainty does not suffice for coefficient inference.

## CATE and CLATE presentation

Both methods use `plot_estimates()`, `plot()` and `ggplot2::autoplot()` with
profile, forest and pointrange styles, optionally around a precomputed
simultaneous band ([design 20](20_simultaneous_inference.md)); `plot_weights()` with profile,
cumulative and kernel views; and the common overlap, influence, tuning and
dashboard calls. Weight panels require the documented retained `W`/`dx`
extras. Optional ggplot2 and patchwork behavior follows the same policy.
Plotting validates the required current fitted state: influence uses retained
signals, calibration uses the retained below-threshold indicator, and CLATE
overlap uses retained instrument inputs. Missing or inconsistent state requires refitting; plot
adapters do not repair old objects from caller-supplied replacements.

CATE overlap uses treatment arms and treatment propensity. CLATE uses
instrument arms and instrument propensity. CATE influence panels show
weighted pseudo-outcome residuals; CLATE uses
`w * (phi_y - theta * phi_d)`. These score contributions are not individual
causal effects or deletion pseudo-values. Ratio plots keep finite estimates
visible when their interval is unavailable, and explain unavailable output
in captions. The tidy tables retain all target rows.

Exact and asymptotic single-scale DNN are the CATE/CLATE weighting choices.
Two-scale TDNN remains NP-regression functionality. Supporting a computational
choice does not establish its statistical assumptions or extend a theorem.

## Extending an estimator

1. Define the estimate, covariance scale, class and retained numerical state.
   Preserve the shared input/validation grammar and additive optional outputs.
2. Implement the scientifically meaningful existing generic methods and tidy
   extractors. Reuse validators and frame builders before adding a new API.
3. Supply grid callbacks using frozen signals and geometry. Candidate views
   must rebuild every dependent field, including covariance and deletion
   arrays, without training nuisances or recomputing a retained ranker.
4. Reuse plot builders, keeping score, uncertainty and label differences in
   explicit adapters. Preserve candidate selection and dependency guards.
5. Test independent analytic references, special-case reductions, supported
   weighting controls, candidate/scalar equality, mixed target statuses,
   tabular inputs, serialization, prediction and R/compiled parity. Check
   actual plot rendering as well as tidy data.

See [the test-suite map](../../tests/README.md) for focused runs and
[CONTRIBUTING.md](../../CONTRIBUTING.md) for documentation generation and checks.
