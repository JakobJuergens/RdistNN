# Estimate panels (plan panels NP-1, C-1, C-2) and the autoplot()/plot()
# methods for rdistnn_np_result and rdistnn_cate_result. ggplot2 is guarded as a suggested
# dependency; the data layer is plot_data_estimates().

#' Plot estimates with confidence bounds across target points
#'
#' The estimate panel of the plotting layer: point estimates with normal
#' confidence bounds from the stored estimator-specific standard errors, drawn as a
#' pointwise ribbon when the targets vary along a single stored coordinate, as
#' a forest layout for small non-profile target sets, and as pointranges
#' otherwise. `autoplot()` and `plot()` on `rdistnn_np_result`, `rdistnn_cate_result` and `rdistnn_affine_ratio_result`
#' objects delegate here, as does the estimates panel of [plot_dashboard()].
#'
#' Every panel carries an honesty caption with the median effective sample
#' size across targets (when weight diagnostics are available) and the
#' kernel order `s` with its provenance (`paper_default` or `manual`).
#' CATE and CLATE panels draw a dashed zero reference line.
#'
#' @section Simultaneous bands:
#' A precomputed `band` from the experimental [simultaneous_band()] adds a
#' simultaneous layer around the pointwise intervals: a lighter outer ribbon
#' in profile panels, and thin outer segments around thicker pointwise
#' segments in forest and pointrange panels. Plotting never draws
#' multipliers. The band must come from the plotted fit (or candidate view);
#' it may cover a subset of targets, and the remaining targets keep their
#' pointwise intervals. The caption states the level, the number of included
#' targets, the critical value beside the pointwise value and any excluded
#' targets. Lines joining profile targets do not form a continuum band:
#' coverage is simultaneous at the evaluated targets only.
#'
#' @section Experimental methods:
#' Methods for `rdistnn_plqr_result` objects are experimental, as is all PLQR
#' functionality in this release; see [plqr_dnn()].
#'
#' @param object A fitted result object accepted by
#'   [plot_data_estimates()].
#' @param level Confidence level for the bounds (default `0.95`). With a
#'   `band`, an omitted `level` adopts the band's level; a supplied level
#'   must equal it.
#' @param style One of `"auto"`, `"profile"`, `"pointrange"`, or
#'   `"forest"`. `"auto"` picks a profile ribbon when a profile axis exists
#'   and there are at least four targets, a forest layout for `2..12`
#'   non-profile targets, and pointranges otherwise.
#' @param x_var Optional profile-axis override: a stored coordinate name
#'   (see `attr(plot_data_estimates(object), "x0_names")`), an `x0_*`
#'   column name, or a coordinate index.
#' @param shade_significant Logical (default `FALSE`); for profile-style
#'   CATE/CLATE panels, add a rug along the axis where the confidence interval
#'   excludes zero. Intervals are marked, never point estimates. With a
#'   `band`, the rug marks targets where the simultaneous band excludes zero.
#' @param candidates Candidate rows to compare for grid fits. The default
#'   `"default"` preserves the scalar-fit display. Use `"all"` or a
#'   character vector of candidate ids to compare stored grid candidates
#'   without refitting. Candidate comparisons do not accept a `band`.
#' @param band Optional `rdistnn_simultaneous_band` from
#'   [simultaneous_band()] computed from `object`; see Simultaneous bands.
#' @param ... Passed to methods (for `autoplot()`/`plot()`) or ignored.
#'
#' @return A ggplot object.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 80
#'   x_mat <- matrix(rnorm(n * 2), n, 2,
#'                   dimnames = list(NULL, c("X1", "X2")))
#'   y_vec <- x_mat[, 1] + rnorm(n, sd = 0.3)
#'   X0 <- cbind(seq(-1, 1, length.out = 6), 0)
#'   fit <- np_dnn(X = x_mat, X0 = X0, Y = y_vec, k = 1L, s = 12L)
#'   plot_estimates(fit)
#'   plot_estimates(fit, band = simultaneous_band(fit, draws = 999, seed = 1))
#' }
#' @export
plot_estimates <- function(object, level = 0.95,
                           style = c("auto", "profile", "pointrange", "forest"),
                           x_var = NULL,
                           shade_significant = FALSE,
                           candidates = "default",
                           band = NULL,
                           ...) {
  .dnn_reuse_scope(object)
  .plot_require_ggplot2("plot_estimates")
  style <- .dnn_match_arg(style)
  shade_significant <- .validate_scalar_logical(shade_significant, "shade_significant")
  level <- .plot_band_level(level, band, missing(level))
  if (!.plot_candidates_is_default(candidates)) {
    .plot_reject_band_candidates(band)
    return(.plot_estimates_candidates(
      object = object,
      level = level,
      style = style,
      x_var = x_var,
      shade_significant = shade_significant,
      candidates = candidates,
      ...
    ))
  }

  df <- plot_data_estimates(object, level = level, band = band, ...)
  m <- length(unique(df$target_id))
  n_coef <- length(unique(df$coef))
  axis <- .plot_profile_axis(df, x_var = x_var)
  mode <- .plot_estimates_mode(style, has_profile = !is.null(axis$var), m = m)
  if (mode == "profile" && is.null(axis$var)) {
    .abort_bad_arg(
      "style",
      "= \"profile\" requires a profile axis: targets varying in exactly one stored coordinate, or an explicit `x_var`",
      quoted = FALSE
    )
  }

  has_se <- !all(is.na(df$se))
  # A supplied band adds an outer simultaneous layer; pointwise intervals stay.
  has_band <- !is.null(band)
  has_sim <- has_band && any(is.finite(df$sim_lower) & is.finite(df$sim_upper))
  bounds <- if (has_band) c("sim_lower", "sim_upper") else c("ci_lower", "ci_upper")
  captions <- .plot_estimate_availability_caption(object, df)
  if (has_band) captions <- c(captions, .plot_band_caption(df, mode))

  # Zero reference lines are mandatory where zero is meaningful (plan
  # 3.0): treatment effects and PLQR moment coordinates. Supplied-theta
  # PLQR plots get no automatic zero line; zero is not a meaningful
  # reference for an arbitrary evaluation value.
  zero_line <- inherits(object, "rdistnn_cate_result") || inherits(object, "rdistnn_clate_result") ||
    (inherits(object, "rdistnn_plqr_result") && !identical(attr(df, "quantity"), "theta"))

  if (mode == "forest") {
    labs_map <- .plot_target_labels(df)
    df$target_label <- factor(
      labs_map[as.character(df$target_id)],
      levels = rev(unname(labs_map))
    )
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data$estimate, y = .data$target_label)
    )
    if (zero_line) {
      p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed")
    }
    if (has_sim) {
      p <- p + ggplot2::geom_segment(
        data = .plot_finite_intervals(df, "sim_lower", "sim_upper"),
        ggplot2::aes(x = .data$sim_lower, xend = .data$sim_upper,
          yend = .data$target_label),
        colour = .plot_col_single, na.rm = TRUE
      )
    }
    if (has_se) {
      p <- p + .plot_pointwise_segment(ggplot2::aes(x = .data$ci_lower, xend = .data$ci_upper,
        yend = .data$target_label), .plot_finite_intervals(df), has_band)
    }
    p <- p + ggplot2::geom_point(colour = .plot_col_single, na.rm = TRUE)
    p <- p + ggplot2::labs(x = "Estimate", y = NULL)
  } else {
    xcol <- if (!is.null(axis$var)) axis$var else "target_id"
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[xcol]], y = .data$estimate))
    if (zero_line) {
      p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed")
    }
    if (mode == "profile") {
      if (has_sim) {
        p <- p + ggplot2::geom_ribbon(
          data = .plot_interval_runs(df, xcol, "sim_lower", "sim_upper"),
          ggplot2::aes(ymin = .data$sim_lower, ymax = .data$sim_upper,
            group = .data$interval_group),
          alpha = 0.12, fill = .plot_col_single, na.rm = TRUE
        )
      }
      if (has_se) {
        p <- p + ggplot2::geom_ribbon(
          data = .plot_interval_runs(df, xcol),
          ggplot2::aes(ymin = .data$ci_lower, ymax = .data$ci_upper,
            group = .data$interval_group),
          alpha = 0.25, fill = .plot_col_single, na.rm = TRUE
        )
      }
      p <- p + ggplot2::geom_line(colour = .plot_col_single, na.rm = TRUE) +
        ggplot2::geom_point(colour = .plot_col_single, na.rm = TRUE)
      if (isTRUE(shade_significant) && has_se) {
        lower <- df[[bounds[[1L]]]]
        upper <- df[[bounds[[2L]]]]
        sig <- df[!is.na(lower) & sign(lower) == sign(upper) & lower != 0, , drop = FALSE]
        if (nrow(sig) > 0L && has_band) {
          captions <- c(captions, "rug: targets where the simultaneous band excludes zero")
        }
        if (nrow(sig) > 0L) {
          p <- p + ggplot2::geom_rug(
            data = sig, sides = "b", colour = .plot_col_single,
            length = ggplot2::unit(0.03, "npc")
          )
        }
      }
    } else {
      if (has_sim) {
        p <- p + ggplot2::geom_segment(
          data = .plot_finite_intervals(df, "sim_lower", "sim_upper"),
          ggplot2::aes(y = .data$sim_lower, yend = .data$sim_upper,
            xend = .data[[xcol]]),
          colour = .plot_col_single, na.rm = TRUE
        )
      }
      if (has_se) {
        p <- p + .plot_pointwise_segment(ggplot2::aes(y = .data$ci_lower, yend = .data$ci_upper,
          xend = .data[[xcol]]), .plot_finite_intervals(df), has_band)
      }
      p <- p + ggplot2::geom_point(colour = .plot_col_single, na.rm = TRUE)
    }
    p <- p + ggplot2::labs(x = axis$label, y = "Estimate")
  }

  if (n_coef > 1L) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$coef), scales = "free_y")
  }
  honesty <- .plot_honesty_caption(object)
  if (nzchar(honesty)) captions <- c(captions, honesty)
  if (length(captions) > 0L) {
    p <- p + ggplot2::labs(caption = paste(captions, collapse = "\n"))
  }
  p + .rdistnn_theme()
}

# Pointwise intervals thicken only inside a surrounding simultaneous interval,
# so panels without a band keep their ordinary segment layer.
.plot_pointwise_segment <- function(mapping, data, has_band) {
  args <- list(mapping = mapping, data = data, colour = .plot_col_single, na.rm = TRUE)
  if (has_band) args$linewidth <- 1.2
  do.call(ggplot2::geom_segment, args)
}

.plot_finite_intervals <- function(df, lower = "ci_lower", upper = "ci_upper") {
  df[is.finite(df$estimate) & is.finite(df[[lower]]) & is.finite(df[[upper]]), , drop = FALSE]
}

# Captions identify each drawn interval and the scope of a simultaneous claim:
# the level, included targets, critical value and exclusions. Profile lines
# join targets, so their captions also deny a band between targets.
.plot_band_caption <- function(df, mode) {
  sim <- attr(df, "simultaneous")
  if (!is.finite(sim$critical_value)) {
    return("simultaneous band unavailable: no selected target is included; see band$table$reason")
  }
  number <- function(value) format(signif(value, 3L), trim = TRUE)
  shapes <- if (mode == "profile") c("outer band", "inner band") else c("thin intervals", "thick intervals")
  excluded <- sim$coordinates - sim$included
  c(sprintf("%s: %s%% simultaneous over %d of %d targets (critical value %s; pointwise %s); %s: pointwise",
      shapes[[1L]], number(100 * sim$level), sim$included, length(unique(df$target_id)),
      number(sim$critical_value), number(sim$pointwise), shapes[[2L]]),
    if (excluded > 0L) sprintf("%d selected target(s) excluded from the simultaneous band; see band$table$reason",
      excluded),
    if (mode == "profile") "simultaneous at the evaluated targets only, not between them")
}

# Split ribbon groups at unavailable intervals before removing their rows.
.plot_interval_runs <- function(df, xcol, lower = "ci_lower", upper = "ci_upper") {
  candidate <- if ("candidate_id" %in% names(df)) df$candidate_id else rep("fit", nrow(df))
  groups <- split(seq_len(nrow(df)), interaction(candidate, df$coef, drop = TRUE))
  df$interval_group <- rep(NA_character_, nrow(df))
  for (g in seq_along(groups)) {
    ids <- groups[[g]]
    ids <- ids[order(df[[xcol]][ids], df$target_id[ids])]
    available <- is.finite(df$estimate[ids]) & is.finite(df[[lower]][ids]) & is.finite(df[[upper]][ids])
    df$interval_group[ids] <- paste(g, cumsum(!available), sep = ":")
  }
  .plot_finite_intervals(df, lower, upper)
}

.plot_estimates_candidates <- function(object, level, style, x_var,
                                       shade_significant, candidates, ...) {
  payload <- .plot_candidate_estimates_frame(
    object = object,
    candidates = candidates,
    level = level,
    fn = "plot_estimates",
    ...
  )
  df <- payload$data
  df$plot_group <- interaction(df$candidate_id, df$coef, drop = TRUE)
  m <- length(unique(df$target_id))
  n_coef <- length(unique(df$coef))
  axis <- .plot_profile_axis(df, x_var = x_var)
  mode <- .plot_estimates_mode(style, has_profile = !is.null(axis$var), m = m)
  if (mode == "profile" && is.null(axis$var)) {
    .abort_bad_arg(
      "style",
      "= \"profile\" requires a profile axis: targets varying in exactly one stored coordinate, or an explicit `x_var`",
      quoted = FALSE
    )
  }

  has_se <- !all(is.na(df$se))
  captions <- .plot_estimate_availability_caption(object, df)
  if (!is.null(payload$drop_caption)) {
    captions <- c(captions, payload$drop_caption)
  }
  zero_line <- inherits(object, "rdistnn_cate_result") || inherits(object, "rdistnn_clate_result") ||
    (inherits(object, "rdistnn_plqr_result") && !identical(attr(df, "quantity"), "theta"))
  # All layers use positions from the complete candidate grid, so missing
  # intervals cannot change a candidate's offset relative to its point.
  candidate_index <- match(df$candidate_id, unique(df$candidate_id))
  offset <- 0.5 * ((candidate_index - 0.5) / max(candidate_index) - 0.5)

  if (mode == "forest") {
    labs_map <- .plot_target_labels(df)
    df$target_label <- factor(
      labs_map[as.character(df$target_id)],
      levels = rev(unname(labs_map))
    )
    df$plot_y <- as.numeric(df$target_label) + offset
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$estimate,
        y = .data$plot_y,
        colour = .data$candidate_label,
        linetype = .data$candidate_label,
        linewidth = .data$default_linewidth
      )
    )
    if (zero_line) {
      p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed")
    }
    if (has_se) {
      p <- p + ggplot2::geom_segment(
        data = .plot_finite_intervals(df),
        ggplot2::aes(x = .data$ci_lower, xend = .data$ci_upper, yend = .data$plot_y),
        na.rm = TRUE
      )
    }
    p <- p + ggplot2::geom_point(na.rm = TRUE) +
      ggplot2::scale_y_continuous(breaks = seq_along(levels(df$target_label)),
        labels = levels(df$target_label), expand = ggplot2::expansion(add = 0.6)) +
      ggplot2::labs(x = "Estimate", y = NULL)
  } else {
    xcol <- if (!is.null(axis$var)) axis$var else "target_id"
    df$plot_x <- df[[xcol]] + if (mode == "profile") 0 else offset
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$plot_x,
        y = .data$estimate,
        colour = .data$candidate_label,
        linetype = .data$candidate_label,
        linewidth = .data$default_linewidth,
        group = .data$plot_group
      )
    )
    if (zero_line) {
      p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed")
    }
    if (mode == "profile") {
      if (has_se) {
        p <- p + ggplot2::geom_ribbon(
          data = .plot_interval_runs(df, xcol),
          ggplot2::aes(
            ymin = .data$ci_lower,
            ymax = .data$ci_upper,
            fill = .data$candidate_label,
            group = .data$interval_group
          ),
          alpha = 0.18,
          colour = NA,
          linewidth = 0, na.rm = TRUE
        )
      }
      p <- p + ggplot2::geom_line(na.rm = TRUE) + ggplot2::geom_point(na.rm = TRUE)
      if (isTRUE(shade_significant) && has_se) {
        sig <- df[!is.na(df$ci_lower) &
                    sign(df$ci_lower) == sign(df$ci_upper) &
                    df$ci_lower != 0, , drop = FALSE]
        if (nrow(sig) > 0L) {
          p <- p + ggplot2::geom_rug(
            data = sig,
            ggplot2::aes(x = .data[[xcol]], colour = .data$candidate_label),
            sides = "b",
            length = ggplot2::unit(0.03, "npc"),
            inherit.aes = FALSE
          )
        }
      }
    } else {
      if (has_se) {
        p <- p + ggplot2::geom_segment(
          data = .plot_finite_intervals(df),
          ggplot2::aes(y = .data$ci_lower, yend = .data$ci_upper, xend = .data$plot_x),
          na.rm = TRUE
        )
      }
      p <- p + ggplot2::geom_point(na.rm = TRUE)
    }
    p <- p + ggplot2::labs(x = axis$label, y = "Estimate")
  }

  if (n_coef > 1L) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$coef), scales = "free_y")
  }
  p <- p +
    ggplot2::scale_linewidth_manual(
      values = c(candidate = 0.5, default = 0.9),
      guide = "none"
    ) +
    ggplot2::labs(
      colour = "candidate",
      linetype = "candidate"
    )
  if (mode == "profile" && has_se) p <- p + ggplot2::labs(fill = "candidate")
  if (length(captions) > 0L) {
    p <- p + ggplot2::labs(caption = paste(captions, collapse = "\n"))
  }
  p + .rdistnn_theme()
}

#' @rdname plot_estimates
#' @exportS3Method ggplot2::autoplot rdistnn_np_result
autoplot.rdistnn_np_result <- function(object, ...) {
  .dnn_reuse_scope(object)
  plot_estimates(object, ...)
}

#' @rdname plot_estimates
#' @exportS3Method ggplot2::autoplot rdistnn_cate_result
autoplot.rdistnn_cate_result <- function(object, ...) {
  .dnn_reuse_scope(object)
  plot_estimates(object, ...)
}

#' @rdname plot_estimates
#' @exportS3Method ggplot2::autoplot rdistnn_affine_ratio_result
autoplot.rdistnn_affine_ratio_result <- function(object, ...) {
  .dnn_reuse_scope(object)
  plot_estimates(object, ...)
}

#' @rdname plot_estimates
#' @exportS3Method ggplot2::autoplot rdistnn_plqr_result
autoplot.rdistnn_plqr_result <- function(object, ...) {
  .dnn_reuse_scope(object)
  p <- plot_estimates(object, ...)
  theta_txt <- paste(format(as.numeric(object$theta_eval), digits = 3),
                     collapse = ", ")
  p + ggplot2::labs(
    subtitle = sprintf("PLQR %s at theta_eval = (%s), tau = %.2f",
                       if (identical(attr(p$data, "quantity"), "theta")) "supplied coefficients" else "moments",
                       theta_txt, object$tau)
  )
}

#' @rdname plot_estimates
#' @exportS3Method ggplot2::autoplot rdistnn_gmm_result
autoplot.rdistnn_gmm_result <- function(object, ...) {
  .dnn_reuse_scope(object)
  p <- plot_estimates(object, ...)
  if (!is.null(object$meta$model)) {
    p <- p + ggplot2::labs(
      subtitle = sprintf("GMM model: %s", object$meta$model)
    )
  }
  p
}

#' @rdname plot_estimates
#' @param x A fitted result object (for the `plot()` methods).
#' @export
plot.rdistnn_np_result <- function(x, ...) {
  .dnn_reuse_scope(x)
  p <- plot_estimates(x, ...)
  print(p)
  invisible(p)
}

#' @rdname plot_estimates
#' @export
plot.rdistnn_cate_result <- function(x, ...) {
  .dnn_reuse_scope(x)
  p <- plot_estimates(x, ...)
  print(p)
  invisible(p)
}

#' @rdname plot_estimates
#' @export
plot.rdistnn_affine_ratio_result <- function(x, ...) {
  .dnn_reuse_scope(x)
  p <- plot_estimates(x, ...)
  print(p)
  invisible(p)
}

#' @rdname plot_estimates
#' @export
plot.rdistnn_plqr_result <- function(x, ...) {
  .dnn_reuse_scope(x)
  p <- autoplot.rdistnn_plqr_result(x, ...)
  print(p)
  invisible(p)
}

#' @rdname plot_estimates
#' @export
plot.rdistnn_gmm_result <- function(x, ...) {
  .dnn_reuse_scope(x)
  p <- autoplot.rdistnn_gmm_result(x, ...)
  print(p)
  invisible(p)
}
