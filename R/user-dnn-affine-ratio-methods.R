#' Reporting and prediction for paired affine-ratio results
#'
#' These methods apply to rdistnn_affine_ratio_result and its rdistnn_clate_result subclass.
#' Intervals are pointwise normal-reference intervals with frozen-score standard
#' errors. A zero or numerically unavailable ratio variance gives NA interval
#' bounds, not a zero-width confidence interval.
#'
#' @param object,x A fitted rdistnn_affine_ratio_result or rdistnn_clate_result.
#' @param target Optional target indices selecting rows and columns of the
#'   joint covariance returned by vcov.
#' @param parm Optional numeric target indices for confint.
#' @param level Confidence level in (0,1).
#' @param newdata Optional reporting-target matrix/data frame. For a data-frame
#'   fit, only the retained reporting columns are extracted.
#' @param X0,x0 Target matrix or single target vector, alternatives to newdata.
#' @param se.fit Whether prediction returns standard errors.
#' @param interval Either "none" or "confidence".
#' @param digits Printing precision.
#' @param ... Not used.
#'
#' @return coef returns a named vector; vcov returns the joint frozen-score
#'   covariance across the selected targets, with axes named by target;
#'   confint returns a two-column matrix.
#'   summary returns a classed list with coefficients, level, has_se and meta,
#'   plus component and per-target status tables. The coefficient table follows
#'   the CATE estimate/std.error/statistic/p.value/conf.low/conf.high schema.
#'   predict returns a vector, a fit/se.fit list or a fit/lwr/upr matrix.
#'   Printing returns its input invisibly.
#' @details Covariance matrices are on the estimator scale. Joint covariance
#'   uses common deleted observations, frozen geometry and the paired
#'   frozen-score rows of each target. Its diagonal equals the stored marginal
#'   `theta_vcov` entries. Targets without an available ratio variance have
#'   missing rows and columns; exact zero score variance is retained as zero.
#'   Joint covariance supplies the arithmetic for prespecified contrasts and
#'   [simultaneous_band()]; neither is weak-instrument-uniform. Prediction changes
#'   reporting targets only, holding the observations, signals and order fixed.
#'   It never trains nuisance models. A supplied-training label does not verify
#'   the statistical or causal assumptions underlying inference.
#' @name rdistnn_affine_ratio_result
#' @examples
#' f <- affine_ratio_dnn(
#'   X = matrix(1:4, ncol = 1), x0 = 0,
#'   numerator = c(2, 1, 4, 3), denominator = c(1, -1, 2, 1), s = 2
#' )
#' coef(f)
#' vcov(f)
#' confint(f)
#' summary(f)
#' predict(f, x0 = 5, se.fit = TRUE)
NULL

#' @rdname rdistnn_affine_ratio_result
#' @export
coef.rdistnn_affine_ratio_result <- function(object, ...) {
  .dnn_check_report_state(object)
  stats::setNames(object$theta, paste0("target_", seq_along(object$theta)))
}

#' @rdname rdistnn_affine_ratio_result
#' @export
vcov.rdistnn_affine_ratio_result <- function(object, target = NULL, ...) {
  .dnn_reuse_scope(object)
  if (is.null(object$theta_vcov)) {
    .dnn_abort("extra_unavailable", "This fit has no covariance; refit with se = TRUE and an active jackknife.")
  }
  m <- length(object$theta)
  idx <- if (is.null(target)) {
    seq_len(m)
  } else {
    .validate_index_vector(target, m, "target", label = "target indices")
  }
  rows <- .affine_ratio_rows(object, .affine_prediction_state(object), idx)
  n <- nrow(rows)
  V <- .covariance_matrix(rows, (n - 1) / n, center = FALSE, allow_failure = TRUE)
  dimnames(V) <- rep(list(paste0("target_", idx)), 2L)
  V
}

.affine_wald_bounds <- function(object, level) {
  level <- .validate_scalar_prob(level, "level")
  m <- length(object$theta)
  ci <- matrix(NA_real_, m, 2L, dimnames = list(
    paste0("target_", seq_len(m)), c("conf.low", "conf.high")
  ))
  if (!is.null(object$se)) {
    ok <- object$status$wald_available
    delta <- .dnn_normal_critical(level) * object$se[ok]
    ci[ok, 1L] <- object$theta[ok] - delta
    ci[ok, 2L] <- object$theta[ok] + delta
  }
  ci
}

#' @rdname rdistnn_affine_ratio_result
#' @export
confint.rdistnn_affine_ratio_result <- function(object, parm = NULL, level = .95, ...) {
  .dnn_check_report_state(object)
  level <- .validate_scalar_prob(level, "level")
  if (is.null(object$se)) {
    .dnn_abort("extra_unavailable", "This fit has no covariance; refit with se = TRUE and an active jackknife.")
  }
  idx <- if (is.null(parm)) {
    seq_along(object$theta)
  } else {
    .validate_index_vector(parm, length(object$theta), "parm", label = "target indices")
  }
  .affine_warn_partial(object$status[idx, , drop = FALSE], requested_covariance = TRUE)
  .affine_wald_bounds(object, level)[idx, , drop = FALSE]
}

.affine_component_se <- function(object, component) {
  if (is.null(object$component_vcov)) {
    return(rep(NA_real_, length(object$theta)))
  }
  vapply(object$component_vcov, function(v) {
    value <- v[component, component]
    if (!is.finite(value) || value < 0) NA_real_ else sqrt(value)
  }, numeric(1L))
}

#' @rdname rdistnn_affine_ratio_result
#' @export
summary.rdistnn_affine_ratio_result <- function(object, level = .95, ...) {
  .dnn_check_report_state(object)
  ci <- .affine_wald_bounds(object, level)
  m <- length(object$theta)
  se <- if (is.null(object$se)) rep(NA_real_, m) else object$se
  statistic <- p_value <- rep(NA_real_, m)
  ok <- object$status$wald_available
  statistic[ok] <- object$theta[ok] / se[ok]
  p_value[ok] <- 2 * stats::pnorm(-abs(statistic[ok]))
  coefficients <- data.frame(
    estimate = object$theta, std.error = se, statistic = statistic,
    p.value = p_value, conf.low = ci[, 1L], conf.high = ci[, 2L],
    row.names = paste0("target_", seq_len(m))
  )
  components <- data.frame(
    target_id = seq_len(m), numerator = object$components[, 1L],
    denominator = object$components[, 2L],
    numerator_se = .affine_component_se(object, 1L),
    denominator_se = .affine_component_se(object, 2L),
    neff = object$neff, row.names = NULL
  )
  out <- list(coefficients = coefficients, level = as.numeric(level),
              has_se = any(is.finite(se)), meta = object$meta,
              components = components, status = object$status)
  class(out) <- "rdistnn_summary_affine_ratio_result"
  .affine_warn_partial(object$status, requested_covariance = !is.null(object$se))
  out
}

#' @rdname rdistnn_affine_ratio_result
#' @export
print.rdistnn_affine_ratio_result <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  .dnn_check_report_state(x)
  kind <- if (inherits(x, "rdistnn_clate_result")) "rdistnn_clate_result" else "rdistnn_affine_ratio_result"
  cat("<", kind, "> paired DNN ratio; ", length(x$theta), " target(s)\n", sep = "")
  cat("  DNN: method=", x$meta$method, ", k=", x$meta$k,
      ", s=", x$meta$s, ", distance=", x$meta$distance, "\n", sep = "")
  print(summary(x), digits = digits)
  invisible(x)
}

#' @rdname rdistnn_affine_ratio_result
#' @export
print.rdistnn_summary_affine_ratio_result <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  .dnn_check_tie_policy(x$meta$tie_rule)
  .dnn_print_localization(x$meta)
  roles <- x$meta$component_roles
  if (!is.null(roles)) {
    cat("Components: numerator = ", roles[[1L]], "; denominator = ", roles[[2L]], "\n", sep = "")
  }
  counts <- table(x$status$ratio_status)
  cat("Ratio statuses: ", paste(paste(names(counts), counts, sep = "="), collapse = ", "), "\n", sep = "")
  print(x$coefficients, digits = digits)
  invisible(x)
}

.affine_prediction_state <- function(object) {
  model <- object$.model
  .dnn_check_tie_model(model)
  if (is.null(model$signal) || is.null(model$s) || is.null(model$row_ids)) {
    .abort_bad_arg("object$.model", "is missing frozen model state; refit with affine_ratio_dnn or clate_dnn")
  }
  model$x_mat <- .validate_matrix(model$x_mat, "object$.model$x_mat", numeric = TRUE, finite = TRUE)
  model$signal <- .validate_matrix(model$signal, "object$.model$signal", numeric = TRUE, finite = TRUE)
  if (nrow(model$signal) != nrow(model$x_mat) || ncol(model$signal) != 2L) {
    .abort_bad_arg("object$.model$signal", "must be an n by 2 matrix aligned with the reporting design")
  }
  .affine_retained_normalize(model)
  jackknife <- object$meta$jackknife
  if (!is.character(jackknife) || length(jackknife) != 1L || is.na(jackknife) ||
      !jackknife %in% c("fast", "loo", "none")) {
    .dnn_abort("state_invalid", paste0(
      "Retained `object$meta$jackknife` must be 'fast', 'loo' or 'none'. ",
      "Refit with affine_ratio_dnn() or clate_dnn()."
    ))
  }
  model
}

#' @rdname rdistnn_affine_ratio_result
#' @export
predict.rdistnn_affine_ratio_result <- function(
  object, newdata = NULL, X0 = NULL, x0 = NULL, se.fit = FALSE,
  interval = c("none", "confidence"), level = .95, ...
) {
  .dnn_reuse_scope(object, groups = NULL)
  interval <- .dnn_match_arg(interval)
  se.fit <- .validate_scalar_logical(se.fit, "se.fit")
  level <- .validate_scalar_prob(level, "level")
  model <- .affine_prediction_state(object)
  x0_mat <- .dnn_resolve_prediction_targets(model, newdata, X0, x0)
  need_se <- se.fit || interval == "confidence"
  engine <- object$meta$jackknife
  if (identical(engine, "none")) engine <- "fast"
  fit <- affine_ratio_dnn(
    X = model$x_mat, X0 = x0_mat,
    numerator = model$signal[, 1L], denominator = model$signal[, 2L],
    distance = model$distance, ctx = model$ctx, s = model$s, k = model$k,
    method = model$method, normalize = model$normalize,
    se = need_se, jackknife = engine, denominator_tol = model$denominator_tol,
    row_ids = model$row_ids, return = character()
  )
  result <- if (interval == "confidence") {
    ci <- .affine_wald_bounds(fit, level)
    matrix(c(fit$theta, ci[, 1L], ci[, 2L]),
      ncol = 3L,
      dimnames = list(NULL, c("fit", "lwr", "upr"))
    )
  } else {
    fit$theta
  }
  if (se.fit) list(fit = result, se.fit = fit$se) else result
}

#' @rdname plot_data_estimates
#' @export
plot_data_estimates.rdistnn_affine_ratio_result <- function(object, level = .95, candidates = "default",
                                                            band = NULL, ...) {
  .dnn_reuse_scope(object)
  level <- .plot_band_level(level, band, missing(level))
  if (!.plot_candidates_is_default(candidates)) {
    .plot_reject_band_candidates(band)
    return(.plot_candidate_estimates_frame(object, candidates, level, "plot_data_estimates")$data)
  }
  out <- .plot_data_estimates_frame(matrix(object$theta, nrow = 1L),
                                  object$se, object$x0, "theta", level)
  ci <- .affine_wald_bounds(object, level)
  out$ci_lower <- ci[, 1L]
  out$ci_upper <- ci[, 2L]
  out <- .plot_attach_band(out, object, band)
  .affine_warn_partial(object$status, requested_covariance = !is.null(object$se))
  out
}
