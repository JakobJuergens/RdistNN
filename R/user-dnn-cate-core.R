# Retained-state validation, provenance and CATE deletion adapter.

.cate_result_meta <- function(meta) {
  required <- c("signal_source", "created_with_version")
  complete <- is.list(meta) && all(vapply(required, function(field) {
    sum(names(meta) == field, na.rm = TRUE) == 1L
  }, logical(1L)))
  signal_source <- if (complete) meta[["signal_source", exact = TRUE]] else NULL
  created_with_version <- if (complete) meta[["created_with_version", exact = TRUE]] else NULL
  if (!complete || !is.character(signal_source) ||
      length(signal_source) != 1L || is.na(signal_source) ||
      !signal_source %in% c("aipw", "supplied") ||
      !is.character(created_with_version) || length(created_with_version) != 1L ||
      is.na(created_with_version) || !nzchar(created_with_version)) {
    .dnn_abort("state_invalid", "This object lacks current CATE provenance metadata. Refit with cate_dnn().")
  }
  meta
}

.cate_validate_prediction_model <- function(model) {
  .dnn_validate_retained({
    .dnn_check_tie_model(model)
    if (!is.list(model) || is.null(model$x_mat) || is.null(model$psi)) {
      .dnn_abort("state_invalid", paste0(
        "This object does not contain fitted model state for prediction. ",
        "Refit with the current cate_dnn() implementation."
      ))
    }

    x_mat <- .validate_matrix(
      model$x_mat,
      arg = "object$.model$x_mat",
      min_rows = 1L,
      min_cols = 1L,
      numeric = TRUE,
      finite = TRUE
    )
    n <- nrow(x_mat)
    psi <- .validate_vector_nrow(
      model$psi,
      n,
      arg = "object$.model$psi",
      ref = "object$.model$x_mat",
      strict = TRUE,
      finite = TRUE
    )
    k <- .validate_scalar_int(model$k, arg = "object$.model$k", min = 1L)
    s <- .validate_scalar_int(model$s, arg = "object$.model$s", min = 1L)
    if (k > s) {
      .abort_bad_arg(
        "object$.model$k",
        sprintf("must satisfy k <= s (got k=%d, s=%d)", k, s),
        quoted = FALSE
      )
    }
    if (s > n) {
      .abort_bad_arg(
        "object$.model$s",
        "must satisfy s <= n",
        expected = sprintf("s <= n=%d", n),
        actual = sprintf("s=%d", s),
        quoted = FALSE
      )
    }
    if (!is.character(model$method) || length(model$method) != 1L ||
        is.na(model$method) || !(model$method %in% c("exact", "asymp"))) {
      .abort_bad_arg("object$.model$method", "must be one of 'exact' or 'asymp'", quoted = FALSE)
    }
    if (!is.logical(model$normalize) || length(model$normalize) != 1L || is.na(model$normalize)) {
      .abort_bad_arg("object$.model$normalize", "must be TRUE or FALSE", quoted = FALSE)
    }

    model$x_mat <- x_mat
    model$psi <- psi
    model$k <- k
    model$s <- s
    model$method <- model$method[[1L]]
    model$normalize <- model$normalize[[1L]]
    model
  })
}

# Internal: paper-consistent delete-1 jackknife for cate_dnn().
# Implements the delete-1 recomputation in Eq. (3.30)-(3.32) of
# Local_Z_Est_JJuergens.pdf for the scalar (p_alpha = 1) CATE target.
.cate_dnn_jackknife_se_loo <- function(
  x_mat, x0_mat, psi, distance, method, k, s, normalize, ctx,
  jackknife = c("fast", "loo"),
  precomputed_ranks = NULL, precomputed_groups = NULL
) {
  jackknife <- .dnn_match_arg(jackknife)
  as.numeric(
    .dnn_jackknife_se_loo_matrix(
      x_mat = x_mat,
      x0_mat = x0_mat,
      signal = psi,
      distance = distance,
      method = method,
      k = k,
      s = s,
      normalize = normalize,
      ctx = ctx,
      signal_arg = "pseudo_outcome",
      jackknife = jackknife,
      precomputed_ranks = precomputed_ranks,
      precomputed_groups = precomputed_groups
    )[1L, ]
  )
}

# Common deleted observations with frozen supplied signals on the fitted
# jackknife route: `fast` freezes fitted ranks, `loo` refits deletion geometry.
# Joint covariance and simultaneous rows share this n x m deletion matrix.
.cate_covariance_deletions <- function(object, target = NULL) {
  jackknife <- object$meta$jackknife
  if (is.null(object$se) || is.null(jackknife) ||
      !(jackknife %in% c("fast", "loo"))) {
    .dnn_abort("extra_unavailable", "Covariance is not available. Refit with `se = TRUE` and an active jackknife.")
  }
  model <- .cate_validate_prediction_model(object$.model)
  required <- if (identical(jackknife, "loo")) {
    c("inference_distance", "inference_ctx")
  } else {
    c("distance", "ctx")
  }
  if (!all(required %in% names(model))) {
    .dnn_abort("state_invalid", "This object lacks fitted geometry for covariance. Refit with the current cate_dnn().")
  }
  x0_mat <- .dnn_resolve_targets(model$x_mat, X0 = object$x0)
  ranking <- if (identical(jackknife, "fast")) .dnn_retained_ranking(object, target) else NULL
  if (!is.null(target)) x0_mat <- x0_mat[target, , drop = FALSE]
  loo <- .dnn_jackknife_loo_array(
    x_mat = model$x_mat, x0_mat = x0_mat, signal = model$psi,
    distance = model[[required[[1L]]]], ctx = model[[required[[2L]]]],
    method = model$method, k = model$k, s = model$s,
    normalize = model$normalize, signal_arg = "pseudo_outcome",
    jackknife = jackknife,
    precomputed_ranks = ranking$ranks,
    precomputed_groups = if (is.null(ranking)) model$groups else ranking$groups
  )
  matrix(loo, nrow = nrow(model$x_mat))
}

#' @exportS3Method .dnn_simultaneous_rows rdistnn_cate_result
#' @noRd
.dnn_simultaneous_rows.rdistnn_cate_result <- function(object, target, parm = NULL, ...) {
  .simultaneous_scalar_parm(parm)
  .simultaneous_require_uncertainty(!is.null(object$se) &&
    isTRUE(object$meta$jackknife %in% c("fast", "loo")))
  rows <- .simultaneous_center(.cate_covariance_deletions(object, target))
  se <- object$se[target]
  .simultaneous_rows(rows, target, "tau", object$tau[target], se,
    ifelse(is.finite(se), "ok", "covariance_unavailable"), route = object$meta$jackknife,
    meta = .simultaneous_meta(object, target, "tau",
      object$meta$target_notices$weight_concentration))
}
