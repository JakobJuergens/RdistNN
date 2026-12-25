# Data extractors for the plotting layer (Phase 0).
#
# Design contract: every extractor returns a plain data.frame that the
# ggplot2-based builders (later phases) consume, and that users can consume
# directly to build their own figures. No plotting dependency is used here.
# See markdown_notes/design/13_estimator_and_result_architecture.md.

# ── Internal helpers ──────────────────────────────────────────────────────────

.plot_data_se_qxm <- function(se, q, m) {
  if (is.null(se)) {
    return(matrix(NA_real_, nrow = q, ncol = m))
  }
  se_mat <- if (is.matrix(se)) se else matrix(as.numeric(se), nrow = q, ncol = m)
  if (nrow(se_mat) != q || ncol(se_mat) != m) {
    .dnn_abort("state_invalid", sprintf(
      "stored `se` has dimensions %d x %d; expected %d x %d.",
      nrow(se_mat), ncol(se_mat), q, m
    ), hint = "Refit with the current estimator before reusing this fit.")
  }
  se_mat
}

.plot_data_estimates_frame <- function(est, se, x0, coef_names, level) {
  level <- .validate_scalar_prob(level, arg = "level")
  est <- as.matrix(est)
  q <- nrow(est)
  m <- ncol(est)
  se_mat <- .plot_data_se_qxm(se, q = q, m = m)
  z <- .dnn_normal_critical(level)

  out <- data.frame(
    target_id = rep(seq_len(m), each = q),
    coef = rep(as.character(coef_names), times = m),
    estimate = as.numeric(est),
    se = as.numeric(se_mat),
    stringsAsFactors = FALSE
  )
  out$ci_lower <- out$estimate - z * out$se
  out$ci_upper <- out$estimate + z * out$se

  if (!is.null(x0)) {
    x0 <- as.matrix(x0)
    p <- ncol(x0)
    x0_df <- as.data.frame(matrix(
      as.numeric(x0[rep(seq_len(m), each = q), , drop = FALSE]),
      nrow = q * m, ncol = p
    ))
    names(x0_df) <- paste0("x0_", seq_len(p))
    out <- cbind(out, x0_df)
    attr(out, "x0_names") <- colnames(x0)
  }
  attr(out, "level") <- level
  out
}

# A band carries its own level; pointwise columns are drawn at the same level.
# An omitted `level` adopts the band's level, as the band's confint() does.
.plot_band_level <- function(level, band, adopt) {
  if (is.null(band)) return(level)
  if (!inherits(band, "rdistnn_simultaneous_band")) {
    .abort_bad_arg("band", "must be NULL or a band from simultaneous_band()")
  }
  .simultaneous_check_band(band)
  if (adopt) return(band$level)
  level <- .validate_scalar_prob(level, "level")
  if (!isTRUE(level == band$level)) {
    .abort_bad_arg("level", "must equal the band's level; omit `level` or recompute the band",
      expected = format(band$level), actual = format(level))
  }
  level
}

.plot_reject_band <- function(band, reason) {
  if (!is.null(band)) .abort_bad_arg("band", reason)
  invisible(NULL)
}

.plot_reject_band_candidates <- function(band) {
  .plot_reject_band(band, paste0("cannot be combined with candidate comparisons; ",
    "plot candidate_fit(object, id) with a band computed from that view"))
}

# Bands attach only to the fitted computation that produced them: the same
# class and controls, and identical estimates and standard errors at the
# band's coordinates. A band may cover a subset of the plotted targets.
.plot_check_band <- function(band, object, frame) {
  meta <- band$meta
  fit <- object$meta
  same <- identical(meta$class, class(object)[[1L]]) &&
    all(vapply(c("n", "m", "method", "k", "s", "jackknife", "candidate_id"),
      function(field) identical(meta[[field]], fit[[field]]), logical(1L)))
  if (same) {
    index <- match(paste(band$table$target_id, band$table$coef),
      paste(frame$target_id, frame$coef))
    same <- !anyNA(index) &&
      identical(band$table$estimate, frame$estimate[index]) &&
      identical(band$table$std.error, frame$se[index])
  }
  if (!same) {
    .abort_bad_arg("band", "was not computed from this fit; recompute it with simultaneous_band(object)")
  }
  invisible(NULL)
}

# Simultaneous bounds join the pointwise frame by coordinate. Coordinates
# outside the band's family keep their pointwise columns with missing bounds.
.plot_attach_band <- function(out, object, band) {
  if (is.null(band)) return(out)
  .plot_check_band(band, object, out)
  table <- band$table
  index <- match(paste(out$target_id, out$coef), paste(table$target_id, table$coef))
  out$sim_lower <- table$conf.low[index]
  out$sim_upper <- table$conf.high[index]
  out$sim_reason <- table$reason[index]
  attr(out, "simultaneous") <- list(level = band$level,
    critical_value = band$critical_value, pointwise = band$diagnostics$pointwise,
    included = band$diagnostics$included, coordinates = band$diagnostics$coordinates,
    scope = band$meta$scope)
  out
}

# ── Estimates ─────────────────────────────────────────────────────────────────

#' Extract a tidy estimates frame from a fitted RdistNN object
#'
#' Returns one row per target point and coefficient with the point estimate,
#' stored standard error, and symmetric pointwise normal confidence bounds.
#' The uncertainty calculation follows the estimator: jackknife for NP/CATE,
#' paired-score linearization for ratios, and sandwich inference for GMM or
#' density-backed PLQR coefficients.
#' This is the data layer of the plotting interface: plot builders consume
#' these frames, and users can consume them directly for custom figures.
#'
#' @section Experimental methods:
#' Methods for `rdistnn_plqr_result` objects are experimental, as is all PLQR
#' functionality in this release; see [plqr_dnn()].
#'
#' @param object A fitted result object (`rdistnn_np_result`, `rdistnn_cate_result`,
#'   `rdistnn_affine_ratio_result`, `rdistnn_clate_result`, `rdistnn_plqr_result`,
#'   or `rdistnn_gmm_result`; `rdistnn_tdnn_np_result` dispatches through
#'   `rdistnn_np_result`).
#' @param level Confidence level for the normal bounds (default `0.95`).
#' @param candidates For grid-aware methods, `"default"`, `"all"`, or a
#'   character vector of stored candidate ids.
#' @param band Optional `rdistnn_simultaneous_band` from [simultaneous_band()]
#'   computed from `object`. It adds simultaneous bound columns. An omitted
#'   `level` adopts the band's level. Candidate comparisons, PLQR and local
#'   IV-GMM fits do not accept a band.
#' @param ... Passed to methods; not used.
#'
#' @return A `data.frame` with columns `target_id` (integer, `1..m`),
#'   `coef` (character; `"mu"`/`"tau"`/`"theta"` for scalar fits, moment or
#'   coefficient names for vector fits), `estimate`, `se`, `ci_lower`,
#'   `ci_upper`, and — when the fit stores evaluation points — target
#'   coordinates `x0_1..x0_p`, with the original covariate names recorded in
#'   `attr(., "x0_names")`. Fits without stored standard errors return `NA`
#'   in `se` and the bound columns. The confidence level is recorded in
#'   `attr(., "level")`. Ratio fits also retain unavailable Wald bounds as
#'   `NA` when the ratio is undefined or its score variance is zero.
#'   With a `band`, the frame adds `sim_lower`, `sim_upper` and `sim_reason`;
#'   targets outside the band's family have `NA` in all three, and excluded
#'   targets keep their band `reason`. `attr(., "simultaneous")` records the
#'   band's level, critical value, pointwise value, included and selected
#'   coordinate counts and theory scope.
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' x_mat <- matrix(rnorm(n * 2), n, 2)
#' y_vec <- x_mat[, 1] + rnorm(n, sd = 0.3)
#' fit <- np_dnn(
#'   X = x_mat, X0 = rbind(c(0, 0), c(1, 0)), Y = y_vec,
#'   k = 1L, s = 10L, se = FALSE
#' )
#' plot_data_estimates(fit)
#' @export
plot_data_estimates <- function(object, level = 0.95, ...) {
  UseMethod("plot_data_estimates")
}

#' @rdname plot_data_estimates
#' @export
plot_data_estimates.default <- function(object, level = 0.95, ...) {
  .abort_bad_arg(
    "object",
    sprintf(
      "plot_data_estimates() is not implemented for class '%s'",
      class(object)[1L]
    ),
    quoted = FALSE
  )
}

#' @rdname plot_data_estimates
#' @export
plot_data_estimates.rdistnn_np_result <- function(object, level = 0.95, candidates = "default",
                                                  band = NULL, ...) {
  .dnn_reuse_scope(object)
  level <- .plot_band_level(level, band, missing(level))
  if (!.plot_candidates_is_default(candidates)) {
    .plot_reject_band_candidates(band)
    return(.plot_candidate_estimates_frame(object, candidates, level, "plot_data_estimates")$data)
  }
  mu <- matrix(as.numeric(object$mu), nrow = 1L)
  .plot_attach_band(.plot_data_estimates_frame(
    est = mu, se = object$se, x0 = object$x0,
    coef_names = "mu", level = level
  ), object, band)
}

#' @rdname plot_data_estimates
#' @export
plot_data_estimates.rdistnn_cate_result <- function(object, level = 0.95, candidates = "default",
                                                    band = NULL, ...) {
  .dnn_reuse_scope(object)
  level <- .plot_band_level(level, band, missing(level))
  if (!.plot_candidates_is_default(candidates)) {
    .plot_reject_band_candidates(band)
    return(.plot_candidate_estimates_frame(object, candidates, level, "plot_data_estimates")$data)
  }
  tau <- matrix(as.numeric(object$tau), nrow = 1L)
  .plot_attach_band(.plot_data_estimates_frame(
    est = tau, se = object$se, x0 = object$x0,
    coef_names = "tau", level = level
  ), object, band)
}

#' @rdname plot_data_estimates
#' @param quantity For `rdistnn_plqr_result` fits, which quantity to extract:
#'   `"moment"` (default) uses the localized PLQR moments and their
#'   jackknife `moment_se`; `"theta"` uses the supplied coefficient values
#'   (repeated `theta_eval`) and the direct-sandwich `theta_se`. While no
#'   root solver exists, moments are the target-specific quantity, so they
#'   are the default. Candidate views support both quantities; supplied
#'   coefficients repeat across candidate orders without borrowing moment
#'   standard errors. The choice is recorded in `attr(., "quantity")`.
#' @export
plot_data_estimates.rdistnn_plqr_result <- function(object, level = 0.95,
                                            quantity = c("moment", "theta"),
                                            candidates = "default",
                                            band = NULL,
                                            ...) {
  .dnn_reuse_scope(object)
  .plot_reject_band(band, "is not available for PLQR fits; simultaneous bands are not yet supported for them")
  quantity <- .dnn_match_arg(quantity)
  if (!.plot_candidates_is_default(candidates)) {
    return(.plot_candidate_estimates_frame(object, candidates, level,
      "plot_data_estimates", quantity = quantity)$data)
  }
  if (identical(quantity, "theta")) {
    est <- as.matrix(object$theta)
    se <- object$theta_se
  } else {
    est <- as.matrix(object$moment)
    se <- object$moment_se
  }
  coef_names <- rownames(est)
  if (is.null(coef_names)) {
    coef_names <- paste0(
      if (identical(quantity, "theta")) "theta_" else "comp_",
      seq_len(nrow(est))
    )
  }
  out <- .plot_data_estimates_frame(
    est = est, se = se, x0 = object$x0,
    coef_names = coef_names, level = level
  )
  attr(out, "quantity") <- quantity
  out
}

#' @rdname plot_data_estimates
#' @export
plot_data_estimates.rdistnn_gmm_result <- function(object, level = 0.95, band = NULL, ...) {
  .dnn_reuse_scope(object)
  .plot_reject_band(band, "is not available for local IV-GMM fits, whose covariance has no deletion rows")
  est <- as.matrix(object$theta)
  coef_names <- object$meta$coef_names
  if (is.null(coef_names)) coef_names <- rownames(est)
  if (is.null(coef_names)) coef_names <- paste0("theta_", seq_len(nrow(est)))
  .plot_data_estimates_frame(
    est = est, se = object$se, x0 = object$x0,
    coef_names = coef_names, level = level
  )
}

# ── Weights ───────────────────────────────────────────────────────────────────

#' Extract a tidy weight-profile frame from a fitted RdistNN object
#'
#' Returns one row per (target point, rank) with the DNN weight, cumulative
#' weight share, the originating observation index, and — when distances were
#' stored — the distance to the target. Current fitted objects use their
#' retained localization order, including signed two-scale (TDNN) fits without
#' optional `dx`. Request `return = c("W", "dx")` to include numeric distance
#' values in the frame; `dx` does not determine whether these fits retain
#' distance-based ranks. For exact DNN fits the unaveraged rank-table support
#' edge is rank `n - s + k`, not rank `s`; a distance block can extend
#' nonzero observation weights beyond that edge after averaging. `s` is the
#' subsample/localization order.
#'
#' @param object A fitted result object holding the weight matrix `W`
#'   (stored by default via `return = c("W")`).
#'
#' @return A `data.frame` with columns `target_id` (integer), `rank`
#'   (integer, `1..n`), `obs_id` (integer row index into the training data),
#'   `weight`, `cum_share` (cumulative weight share in rank order), and
#'   `distance` (`NA` when distances were not stored).
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' x_mat <- matrix(rnorm(n * 2), n, 2)
#' y_vec <- x_mat[, 1] + rnorm(n, sd = 0.3)
#' fit <- np_dnn(
#'   X = x_mat, x0 = c(0, 0), Y = y_vec,
#'   k = 1L, s = 10L, se = FALSE, return = c("W", "dx")
#' )
#' head(plot_data_weights(fit))
#' @export
plot_data_weights <- function(object) {
  .dnn_reuse_scope(object)
  W <- .dnn_diag_require_W(object)
  dx <- .dnn_retained_matrix(object, "dx")
  .plot_weight_profiles(object, W, dx, seq_len(ncol(W)))
}

# Both the full data extractor and selected displays consume validated current
# arrays. Invert only selected cached rank columns; never infer old ordering.
.plot_weight_profiles <- function(object, W, dx, targets) {
  n <- nrow(W)
  ord <- .dnn_retained_ranking(object, targets)$ord

  frames <- vector("list", length(targets))
  for (column in seq_along(targets)) {
    j <- targets[[column]]
    order_j <- ord[, column]
    w_j <- W[order_j, j]
    total <- sum(w_j)
    cum_share <- if (is.finite(total) && abs(total) > 0) {
      cumsum(w_j) / total
    } else {
      rep(NA_real_, n)
    }
    frames[[column]] <- data.frame(
      target_id = rep(j, n),
      rank = seq_len(n),
      obs_id = as.integer(order_j),
      weight = as.numeric(w_j),
      cum_share = as.numeric(cum_share),
      distance = if (is.null(dx)) rep(NA_real_, n) else as.numeric(dx[order_j, j]),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, frames)
}

# ── Diagnostics ───────────────────────────────────────────────────────────────

#' Extract the per-target diagnostics frame from a fitted RdistNN object
#'
#' A tidy wrapper around [diagnostics()]: the same per-target frame
#' (`n_eff`, weight concentration, distance radii, tuning provenance, and
#' estimator-specific columns), returned as a plain `data.frame` with an
#' integer `target_id` consistent with the other `plot_data_*()` extractors.
#'
#' @param object A fitted result object with a [diagnostics()] method.
#'
#' @return A `data.frame` with one row per target point; the original
#'   diagnostics label is kept in `target_label`.
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' x_mat <- matrix(rnorm(n * 2), n, 2)
#' y_vec <- x_mat[, 1] + rnorm(n, sd = 0.3)
#' fit <- np_dnn(
#'   X = x_mat, x0 = c(0, 0), Y = y_vec,
#'   k = 1L, s = 10L, se = FALSE
#' )
#' plot_data_diagnostics(fit)
#' @export
plot_data_diagnostics <- function(object) {
  d <- diagnostics(object)
  out <- as.data.frame(d, stringsAsFactors = FALSE)
  class(out) <- "data.frame"
  if ("target_id" %in% names(out)) {
    out$target_label <- as.character(out$target_id)
  }
  out$target_id <- seq_len(nrow(out))
  out
}
