#' Simultaneous confidence bands over reporting targets
#'
#' Computes an experimental studentized-maximum (sup-t) band that covers a
#' prespecified finite family of fitted reporting targets jointly. The band
#' reuses the frozen deletion rows that produce the fit's jackknife standard
#' errors and their cross-target covariance. It refits no nuisance model and
#' recomputes no ranks, weights or signals.
#'
#' @param object For `simultaneous_band()`, a fitted single-scale DNN result
#'   from [np_dnn()], [cate_dnn()], [clate_dnn()] or [affine_ratio_dnn()], or a
#'   [candidate_fit()] view of one. Fitted uncertainty (`se = TRUE` and an
#'   active jackknife) is required. For `confint()`, a band.
#' @param level Simultaneous confidence level in (0, 1). `confint()` accepts
#'   only the band's own level.
#' @param target Optional distinct integer target indices that define the
#'   family, in reporting order. Defaults to every fitted target.
#' @param parm For `simultaneous_band()`, must be `NULL`; the supported fits
#'   have scalar parameters. For `confint()`, optional coordinate indices.
#' @param draws Number of Gaussian multiplier draws. The critical value is the
#'   order statistic of rank `ceiling(level * (draws + 1))`, which must not
#'   exceed `draws`.
#' @param seed Optional integer seed. When supplied, the draws use it and the
#'   caller's random-number state is restored afterwards. `NULL` draws from,
#'   and advances, the caller's stream.
#' @param x A band from `simultaneous_band()`.
#' @param row.names,optional Not used; present for `as.data.frame()`
#'   compatibility.
#' @param digits Printing precision.
#' @param ... Not used.
#'
#' @details
#' For coordinates \eqn{k} of the family, let \eqn{r_{ik}} be the centered
#' deletion row of observation \eqn{i}, so that the fit's covariance is
#' \eqn{\hat V_{kl}=\frac{n-1}{n}\sum_i r_{ik}r_{il}}. Standardized rows
#' \eqn{u_{ik}=\sqrt{(n-1)/n}\,r_{ik}/\widehat{se}_k} have unit norm. For
#' independent standard normal multipliers \eqn{\xi_i},
#' \eqn{G_k^*=\sum_i\xi_iu_{ik}} has exactly the conditional law
#' \eqn{N(0,\hat C)}, where \eqn{\hat C} is the jackknife correlation across
#' coordinates. The critical value \eqn{\hat c} estimates the `level` quantile
#' of \eqn{\max_k|G_k^*|}, and the band is
#' \eqn{\hat\theta_k\pm\hat c\,\widehat{se}_k}.
#'
#' Draws use a thin singular value decomposition of the standardized rows,
#' which handles singular correlation and more targets than observations
#' without a ridge. When the rows have numerical rank one (a single target or
#' perfectly correlated targets), the critical value is exactly the pointwise
#' normal quantile and no random numbers are consumed. A single target
#' therefore reproduces its pointwise interval.
#'
#' Rows follow the fitted deletion route of the reported standard errors:
#' `"fast"` freezes fitted ranks and `"loo"` refits deletion geometry for
#' regression and CATE fits. Paired ratios and CLATE always freeze geometry
#' and use the frozen-score linearization of their ratio covariance.
#'
#' @section Scope:
#' Simultaneous inference is experimental. Its theory for the affine score
#' class is under development and is not established by this computation.
#' Coverage requires conditions the package does not check, beyond those for
#' pointwise inference:
#' - Choose the family (`target`) before looking at outcome-based estimates.
#' - The band covers the evaluated targets only. Lines that join targets in a
#'   plot do not form a continuum band.
#' - Bias must be small enough for a maximum, which is stronger than for a
#'   pointwise interval. Default tuning yields small effective sizes, at which
#'   simultaneous coverage can fall well below `level`. The result reports
#'   the effective sizes of included targets.
#' - Ratio and CLATE bands assume a positive local first stage at every
#'   included target. They are not weak-instrument-uniform.
#' - Exact DNN weights with `k = 1` are the reference weighting. General `k`
#'   and asymptotic weights are computational support only.
#' - A band for a [candidate_fit()] view refers to that fixed order. Comparing
#'   bands across candidates is descriptive, not post-selection inference.
#' - Inference under persistent distance ties, clustered or survey sampling
#'   and nuisance learners that are unstable uniformly over targets is not
#'   established.
#'
#' [plot_estimates()], [plot_data_estimates()] and the estimates panel of
#' [plot_dashboard()] accept a precomputed band through their `band` argument
#' and draw it around the pointwise intervals without new draws.
#'
#' Coordinates without an available estimate or a positive finite standard
#' error remain in the table with missing simultaneous bounds and a `reason`.
#' One `partial_result` warning summarizes them, and the band is simultaneous
#' over the included coordinates only. If none is included, the critical value
#' is missing. TDNN, PLQR and local IV-GMM fits are not supported.
#'
#' @return `simultaneous_band()` returns an `rdistnn_simultaneous_band` list:
#'   \describe{
#'     \item{`table`}{One row per coordinate: `coordinate_id`, `target_id`,
#'       `coef`, `estimate`, `std.error`, simultaneous `conf.low` and
#'       `conf.high`, pointwise bounds `pointwise.low` and `pointwise.high`
#'       at the same level, `included` and `reason` (`"ok"`,
#'       `"estimate_unavailable"`, `"zero_variance"`,
#'       `"covariance_unavailable"` or `"numerical_failure"`).}
#'     \item{`critical_value`, `level`}{The estimated critical value and level.}
#'     \item{`diagnostics`}{`pointwise` and `sidak` reference values
#'       (deterministic lower and upper bounds for the ideal critical value),
#'       a distribution-free 99 percent `monte_carlo` interval for the ideal
#'       critical value, numerical `rank`, whether the rank-one result was
#'       `exact`, `included` and total `coordinates` counts, `order_rank`,
#'       `draws` and the draw `route`.}
#'     \item{`rng`}{Whether the call was `seeded`, the `seed`, and the RNG
#'       `kind` and `normal_kind`. Repeating a seeded result also requires the
#'       same draw count and included coordinates.}
#'     \item{`meta`}{The fit class, estimand, theory `scope`
#'       (`"affine_reference"` or `"computational"`), weight controls,
#'       deletion `route`, candidate identifier, effective sizes of the
#'       selected targets and creation version.}
#'   }
#'   Printing returns its input invisibly. `as.data.frame()` returns `table`;
#'   `confint()` returns the simultaneous bounds as a two-column matrix.
#'   [confint()] on a fitted result stays pointwise.
#' @examples
#' set.seed(4)
#' n <- 60
#' x_mat <- matrix(rnorm(n * 2), n, 2)
#' fit <- cate_dnn(X = x_mat, X0 = rbind(c(0, 0), c(.4, 0), c(.8, 0)),
#'   pseudo_outcome = rnorm(n), s = 8)
#' band <- simultaneous_band(fit, draws = 999, seed = 1)
#' band
#' confint(band)
#' confint(fit)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_estimates(fit, band = band)
#' }
#' @export
simultaneous_band <- function(object, level = 0.95, target = NULL, parm = NULL,
                              draws = 9999L, seed = NULL, ...) {
  UseMethod("simultaneous_band")
}

.simultaneous_unsupported <- function(object, detail = NULL) {
  .abort_bad_arg("object", paste0(sprintf(
    "of class '%s' is not supported; supported fits are ", class(object)[1L]),
    "single-scale DNN results from np_dnn(), cate_dnn(), clate_dnn() and affine_ratio_dnn()",
    if (is.null(detail)) "" else paste0("; ", detail)), quoted = FALSE)
}

# Layer 1 covers single-scale DNN fits; TDNN shares the regression result class.
.simultaneous_check_layer <- function(object) {
  if (inherits(object, "rdistnn_np_result") &&
      !identical(.np_prediction_state(object)$kind, "dnn")) {
    .simultaneous_unsupported(object, "TDNN fits from np_tdnn() are not yet supported")
  }
  invisible(NULL)
}

#' @rdname simultaneous_band
#' @export
simultaneous_band.default <- function(object, level = 0.95, target = NULL, parm = NULL,
                                      draws = 9999L, seed = NULL, ...) {
  .simultaneous_unsupported(object)
}

#' @rdname simultaneous_band
#' @export
simultaneous_band.rdistnn_np_result <- function(object, level = 0.95, target = NULL, parm = NULL,
                                                draws = 9999L, seed = NULL, ...) {
  .dnn_reuse_scope(object)
  .simultaneous_check_layer(object)
  .simultaneous_band_impl(object, level, target, parm, draws, seed)
}

#' @rdname simultaneous_band
#' @export
simultaneous_band.rdistnn_cate_result <- function(object, level = 0.95, target = NULL, parm = NULL,
                                                  draws = 9999L, seed = NULL, ...) {
  .dnn_reuse_scope(object)
  .simultaneous_band_impl(object, level, target, parm, draws, seed)
}

#' @rdname simultaneous_band
#' @export
simultaneous_band.rdistnn_affine_ratio_result <- function(object, level = 0.95, target = NULL,
                                                          parm = NULL, draws = 9999L,
                                                          seed = NULL, ...) {
  .dnn_reuse_scope(object)
  .simultaneous_band_impl(object, level, target, parm, draws, seed)
}

#' @rdname simultaneous_band
#' @export
simultaneous_band.rdistnn_gmm_result <- function(object, level = 0.95, target = NULL, parm = NULL,
                                                 draws = 9999L, seed = NULL, ...) {
  .simultaneous_unsupported(object, paste0(
    "local IV-GMM covariance uses weighted moment cross-products, not frozen ",
    "deletion rows, and has no row representation for a multiplier band"))
}

.simultaneous_validate_target <- function(target, m) {
  if (is.null(target)) return(seq_len(m))
  target <- .validate_index_vector(target, m, "target", label = "target indices")
  if (anyDuplicated(target)) {
    .abort_bad_arg("target", "must not repeat a target index", quoted = FALSE)
  }
  target
}

.simultaneous_validate_draws <- function(draws, level) {
  draws <- .validate_scalar_int(draws, "draws", min = 1L)
  if (.simultaneous_rank(level, draws) > draws) {
    .abort_bad_arg("draws", "is too small for the requested level",
      expected = sprintf("ceiling(level * (draws + 1)) <= draws, at least %s draws",
        format(ceiling(level / (1 - level)), scientific = FALSE)),
      actual = draws)
  }
  draws
}

# Shared public orchestration after class dispatch and the reporting scope.
# Every argument is validated before any row is rebuilt or any normal drawn.
.simultaneous_band_impl <- function(object, level, target, parm, draws, seed,
                                    multipliers = NULL) {
  level <- .validate_scalar_prob(level, "level")
  target <- .simultaneous_validate_target(target, length(stats::coef(object)))
  if (is.null(multipliers)) {
    draws <- .simultaneous_validate_draws(draws, level)
    if (!is.null(seed)) seed <- .validate_scalar_int(seed, "seed", min = -.Machine$integer.max)
  }
  rows <- .dnn_simultaneous_rows(object, target, parm)
  if (!is.null(seed)) {
    restore_rng <- .rdistnn_rng_restore()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }
  kind <- RNGkind()
  band <- .simultaneous_engine(rows, level, draws, multipliers)
  .simultaneous_warn_excluded(band$table)
  structure(list(
    table = band$table, critical_value = band$critical_value, level = level,
    diagnostics = band$diagnostics,
    rng = list(seeded = !is.null(seed), seed = if (is.null(seed)) NA_integer_ else seed,
      kind = kind[[1L]], normal_kind = kind[[2L]]),
    meta = c(rows$meta, list(route = rows$route,
      created_with_version = as.character(getNamespaceVersion(environment(simultaneous_band)))))
  ), class = "rdistnn_simultaneous_band")
}

# Deterministic fixture route (design 20, Section 5.7). Supplied B x n
# multipliers replace random draws; selection, statuses and reduction match
# the public route. Cross-language fixtures use this route, never seeds.
.simultaneous_band_multipliers <- function(object, multipliers, level = 0.95, target = NULL) {
  .dnn_reuse_scope(object)
  .simultaneous_check_layer(object)
  .simultaneous_band_impl(object, level, target, NULL, NULL, NULL, multipliers = multipliers)
}

.simultaneous_check_band <- function(x) {
  fields <- c("table", "critical_value", "level", "diagnostics", "rng", "meta")
  if (!is.list(x) || !all(fields %in% names(x)) || !is.data.frame(x$table)) {
    .dnn_abort("state_invalid", paste0("This simultaneous band lacks its current fields. ",
      "Recompute it with simultaneous_band()."))
  }
  invisible(x)
}

#' @rdname simultaneous_band
#' @export
print.rdistnn_simultaneous_band <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  .simultaneous_check_band(x)
  d <- x$diagnostics
  number <- function(value) format(signif(value, digits), trim = TRUE)
  cat("<rdistnn_simultaneous_band> ", number(100 * x$level), "% simultaneous band over ",
    d$included, " of ", d$coordinates, " coordinate(s)\n", sep = "")
  if (is.finite(x$critical_value)) {
    cat("  critical value: ", number(x$critical_value), " (pointwise ", number(d$pointwise),
      ", Sidak ", number(d$sidak), ")\n", sep = "")
    if (isTRUE(d$exact)) {
      cat("  draws  : none; rank-one rows give the pointwise value exactly\n", sep = "")
    } else {
      cat("  draws  : ", d$draws, " (order statistic ", d$order_rank, "); Monte Carlo 99% interval ",
        number(d$monte_carlo[[1L]]), " to ", number(d$monte_carlo[[2L]]), "\n", sep = "")
    }
  } else {
    cat("  critical value: unavailable; no coordinate is included\n", sep = "")
  }
  rank <- if (is.na(d$rank)) "" else paste0(", numerical rank ", d$rank)
  cat("  route  : ", x$meta$route, rank, "\n", sep = "")
  cat("  scope  : ", if (identical(x$meta$scope, "affine_reference")) {
    "exact single-scale DNN with k = 1 (reference weighting)"
  } else {
    "computational support (general k or asymptotic weights)"
  }, "; coverage conditions are not checked; simultaneous over evaluated targets only\n", sep = "")
  columns <- c("estimate", "std.error", "conf.low", "conf.high", "reason")
  table <- x$table[columns]
  numeric_columns <- vapply(table, is.numeric, logical(1L))
  table[numeric_columns] <- lapply(table[numeric_columns], signif, digits = digits)
  print(table)
  invisible(x)
}

#' @rdname simultaneous_band
#' @export
as.data.frame.rdistnn_simultaneous_band <- function(x, row.names = NULL, optional = FALSE, ...) {
  .simultaneous_check_band(x)
  x$table
}

#' @rdname simultaneous_band
#' @export
confint.rdistnn_simultaneous_band <- function(object, parm = NULL, level = object$level, ...) {
  .simultaneous_check_band(object)
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level == object$level)) {
    .abort_bad_arg("level", "must equal the band's level; recompute the band with simultaneous_band(level = )",
      expected = format(object$level), actual = .dnn_message_examples(level)$text)
  }
  idx <- if (is.null(parm)) {
    seq_len(nrow(object$table))
  } else {
    .validate_index_vector(parm, nrow(object$table), "parm", label = "coordinate indices")
  }
  ci <- as.matrix(object$table[idx, c("conf.low", "conf.high"), drop = FALSE])
  rownames(ci) <- object$table$coordinate_id[idx]
  ci
}
