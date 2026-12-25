# Public simultaneous bands: layer-1 row adapters, fitted routes, candidate
# views, reductions, invariances, random-number scope, statuses and conditions.

test_that("rows reproduce reported standard errors and independent joint covariance", {
  d <- .band_data()
  reference <- list(
    np = .band_reference_rows(d$X, d$X0, d$y, 3L),
    cate = .band_reference_rows(d$X, d$X0, d$y, 3L),
    ratio = .band_reference_rows(d$X, d$X0, d$y, 3L, denominator = d$d)
  )
  .with_localization_policy_warnings({
    for (jackknife in c("fast", "loo")) {
      fits <- .band_fits(jackknife)
      for (kind in names(fits)) {
        fit <- fits[[kind]]
        rows <- .dnn_simultaneous_rows(fit, 1:3)
        expect_equal(sqrt(rows$factor * colSums(rows$rows^2)), unname(fit$se), tolerance = 1e-12)
        expect_equal(rows$factor * crossprod(rows$rows), 7 / 8 * crossprod(reference[[kind]]),
          tolerance = 1e-12)
        expect_equal(rows$factor * crossprod(rows$rows), unname(vcov(fit)), tolerance = 1e-12)
        expect_identical(rows$route, if (kind == "ratio") "frozen" else jackknife)
        expect_identical(rows$coordinates$reason, rep("ok", 3L))
        expect_identical(rows$meta$scope, "affine_reference")
        subset <- .dnn_simultaneous_rows(fit, c(3L, 1L))
        expect_equal(subset$rows, rows$rows[, c(3L, 1L)], tolerance = 1e-14)
        expect_identical(subset$coordinates$target_id, c(3L, 1L))
      }
    }
  })
})

test_that("asymptotic weights, general k and refitted geometry keep the fitted route", {
  .with_localization_policy_warnings({
    rows <- list()
    for (jackknife in c("fast", "loo")) {
      fits <- .band_fits(jackknife, method = "asymp", k = 2L, distance = distance_l2_scaled("sd"))
      for (kind in names(fits)) {
        fit <- fits[[kind]]
        r <- .dnn_simultaneous_rows(fit, 1:3)
        expect_equal(sqrt(r$factor * colSums(r$rows^2)), unname(fit$se), tolerance = 1e-12)
        expect_equal(r$factor * crossprod(r$rows), unname(vcov(fit)), tolerance = 1e-12)
        expect_identical(r$meta$scope, "computational")
        rows[[paste(kind, jackknife)]] <- r$rows
      }
    }
    # Deletion-refitted geometry differs from frozen ranks; paired ratios freeze both.
    expect_gt(max(abs(rows[["np fast"]] - rows[["np loo"]])), 1e-6)
    expect_gt(max(abs(rows[["cate fast"]] - rows[["cate loo"]])), 1e-6)
    expect_equal(rows[["ratio fast"]], rows[["ratio loo"]], tolerance = 1e-12)
  })
})

test_that("candidate views rebuild rows for their fixed order", {
  d <- .band_data()
  tuning <- new_tuning("band_candidates", eval = function(...) list(s = 3L),
    eval_grid = function(...) data.frame(s = c(2L, 3L, 4L)))
  .with_localization_policy_warnings({
    fits <- list(
      np = np_dnn(X = d$X, X0 = d$X0, Y = d$y, tuning = tuning, tuning_mode = "grid",
        return = character()),
      cate = cate_dnn(X = d$X, X0 = d$X0, pseudo_outcome = d$y, tuning = tuning,
        tuning_mode = "grid", return = character()),
      ratio = affine_ratio_dnn(X = d$X, X0 = d$X0, numerator = d$y, denominator = d$d,
        tuning = tuning, tuning_mode = "grid", return = character())
    )
    for (kind in names(fits)) {
      for (i in 1:3) {
        view <- candidate_fit(fits[[kind]], i)
        rows <- .dnn_simultaneous_rows(view, 1:3)
        reference <- .band_reference_rows(d$X, d$X0, d$y, i + 1L,
          denominator = if (kind == "ratio") d$d)
        expect_equal(sqrt(rows$factor * colSums(rows$rows^2)), unname(view$se), tolerance = 1e-12)
        expect_equal(rows$factor * crossprod(rows$rows), 7 / 8 * crossprod(reference),
          tolerance = 1e-12)
        expect_identical(rows$meta$candidate_id, view$meta$candidate_id)
        expect_identical(rows$meta$s, i + 1L)
        band <- simultaneous_band(view, target = 2L)
        expect_equal(confint(band), confint(view, parm = 2L))
      }
    }
  })
})

test_that("supplied multipliers reduce a unit-denominator ratio to the CATE band", {
  d <- .band_data()
  multipliers <- .band_multipliers(999L, 8L)
  .with_localization_policy_warnings({
    cate <- cate_dnn(X = d$X, X0 = d$X0, pseudo_outcome = d$y, s = 3)
    ratio <- affine_ratio_dnn(X = d$X, X0 = d$X0, numerator = d$y, denominator = rep(1, 8L), s = 3)
    a <- .simultaneous_band_multipliers(cate, multipliers)
    b <- .simultaneous_band_multipliers(ratio, multipliers)
    rows <- .dnn_simultaneous_rows(cate, 1:3)
  })
  columns <- c("estimate", "std.error", "conf.low", "conf.high", "pointwise.low", "pointwise.high")
  expect_equal(b$critical_value, a$critical_value, tolerance = 1e-12)
  expect_equal(b$table[columns], a$table[columns], tolerance = 1e-12)
  expect_identical(a$diagnostics$route, "supplied")
  expect_true(is.na(a$diagnostics$rank))
  U <- sqrt(rows$factor) * sweep(rows$rows, 2L, cate$se, "/")
  maxima <- apply(abs(multipliers %*% U), 1L, max)
  expect_equal(a$critical_value, sort(maxima)[[950L]], tolerance = 1e-12)
  .expect_band_condition(.with_localization_policy_warnings(
    .simultaneous_band_multipliers(cate, multipliers[, -1L])), "argument_invalid", "multipliers")
  .expect_band_condition(.with_localization_policy_warnings(
    .simultaneous_band_multipliers(cate, multipliers[1:10, ])), "argument_invalid", "multipliers")
})

test_that("bands are invariant to observation order and signal translation", {
  d <- .band_data()
  order <- c(5L, 2L, 8L, 1L, 7L, 3L, 6L, 4L)
  multipliers <- .band_multipliers(499L, 8L)
  makers <- list(
    np = function(X, y) np_dnn(X = X, X0 = d$X0, Y = y, s = 3),
    cate = function(X, y) cate_dnn(X = X, X0 = d$X0, pseudo_outcome = y, s = 3)
  )
  .with_localization_policy_warnings({
    for (make in makers) {
      base <- .simultaneous_band_multipliers(make(d$X, d$y), multipliers)
      moved <- .simultaneous_band_multipliers(make(d$X[order, ], d$y[order]), multipliers[, order])
      expect_equal(moved$critical_value, base$critical_value, tolerance = 1e-12)
      expect_equal(moved$table, base$table, tolerance = 1e-12)
      shifted <- .simultaneous_band_multipliers(make(d$X, d$y + 2^20), multipliers)
      expect_equal(shifted$critical_value, base$critical_value, tolerance = 1e-10)
      expect_equal(shifted$table$std.error, base$table$std.error, tolerance = 1e-10)
      expect_equal(shifted$table$conf.high - shifted$table$conf.low,
        base$table$conf.high - base$table$conf.low, tolerance = 1e-10)
    }
  })
})

test_that("seeded bands repeat and restore the caller's random-number state", {
  .test_rng_scope({
    fit <- .band_fits()$cate
    band <- function(seed) .with_localization_policy_warnings(
      simultaneous_band(fit, draws = 199L, seed = seed))
    first <- band(7L)
    expect_true(first$rng$seeded)
    expect_identical(first$rng$seed, 7L)
    expect_identical(first$rng$kind, RNGkind()[[1L]])
    set.seed(3)
    before <- .Random.seed
    expect_identical(band(7L), first)
    expect_identical(.Random.seed, before)
    rm(".Random.seed", envir = .GlobalEnv)
    expect_identical(band(7L), first)
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    set.seed(7)
    unseeded <- band(NULL)
    expect_identical(unseeded$critical_value, first$critical_value)
    expect_false(unseeded$rng$seeded)
    set.seed(3)
    before <- .Random.seed
    band(NULL)
    expect_false(identical(.Random.seed, before))
    set.seed(3)
    before <- .Random.seed
    single <- .with_localization_policy_warnings(simultaneous_band(fit, target = 2L))
    expect_identical(.Random.seed, before)
    expect_identical(single$critical_value, .dnn_normal_critical(.95))
    expect_true(single$diagnostics$exact)
    expect_equal(confint(single), confint(fit, parm = 2L))
  })
})

test_that("unavailable ratio targets are excluded with reasons and one warning", {
  X <- matrix(1:6, ncol = 1L)
  X0 <- matrix(c(0, 3.4, 7), ncol = 1L)
  fit <- .with_partial_result_warning(affine_ratio_dnn(X = X, X0 = X0,
    numerator = c(1, -1, 2, 0, 3, 1), denominator = c(0, 0, 0, 0, 2, 1), s = 3L))
  expect_identical(fit$status$ratio_status, c("zero_denominator", "ok", "ok"))
  count <- 0L
  multipliers <- .band_multipliers(999L, 6L)
  band <- withCallingHandlers(.simultaneous_band_multipliers(fit, multipliers),
    rdistnn_partial_result_warning = function(w) {
      count <<- count + 1L
      expect_match(conditionMessage(w), "1 of 3 coordinate", fixed = TRUE)
      invokeRestart("muffleWarning")
    })
  expect_identical(count, 1L)
  expect_identical(band$table$reason, c("estimate_unavailable", "ok", "ok"))
  expect_true(all(is.na(band$table[1L, c("conf.low", "conf.high")])))
  kept <- .simultaneous_band_multipliers(fit, multipliers, target = 2:3)
  expect_equal(band$critical_value, kept$critical_value, tolerance = 1e-14)
  expect_equal(band$table[2:3, ], kept$table, tolerance = 1e-14)
  degenerate <- .with_partial_result_warning(.ratio_fixture(numerator = 4 * c(1, -1, 2, 1)))
  expect_identical(degenerate$status$covariance_status, "zero_score_variance")
  expect_warning(none <- simultaneous_band(degenerate, draws = 99L),
    class = "rdistnn_partial_result_warning")
  expect_identical(none$table$reason, "zero_variance")
  expect_true(is.na(none$critical_value))
  expect_identical(none$diagnostics$included, 0L)
  expect_output(print(none), "unavailable; no coordinate is included")
})

test_that("bands from serialized fits equal the original under the same seed", {
  .with_localization_policy_warnings({
    for (fit in .band_fits("loo")) {
      restored <- unserialize(serialize(fit, NULL))
      expect_identical(simultaneous_band(restored, draws = 199L, seed = 5L),
        simultaneous_band(fit, draws = 199L, seed = 5L))
    }
    d <- clate_demo_data(n = 60, seed = 9)$data
    clate <- clate_dnn(data = d, x_cols = c("X1", "X2"), y_col = "Y", d_col = "D",
      a_col = "A", e_col = "e_oracle", m_y0_col = "m_y0_oracle", m_y1_col = "m_y1_oracle",
      m_d0_col = "m_d0_oracle", m_d1_col = "m_d1_oracle",
      X0 = rbind(c(0, 0), c(.5, 0)), s = 8L)
    band <- simultaneous_band(clate, draws = 199L, seed = 5L)
    expect_identical(simultaneous_band(unserialize(serialize(clate, NULL)), draws = 199L,
      seed = 5L), band)
    expect_identical(band$meta$class, "rdistnn_clate_result")
    expect_identical(band$meta$route, "frozen")
    expect_equal(band$meta$effective_size, clate$neff)
  })
})

test_that("arguments are validated before rows are rebuilt", {
  d <- .band_data()
  .with_localization_policy_warnings({
    fits <- .band_fits()
    fit <- fits$cate
    no_se <- list(
      np = np_dnn(X = d$X, X0 = d$X0, Y = d$y, s = 3, se = FALSE),
      cate = cate_dnn(X = d$X, X0 = d$X0, pseudo_outcome = d$y, s = 3, se = FALSE),
      ratio = affine_ratio_dnn(X = d$X, X0 = d$X0, numerator = d$y, denominator = d$d,
        s = 3, jackknife = "none")
    )
    for (level in list(0, 1, NA_real_, "x", c(.9, .95))) {
      .expect_band_condition(simultaneous_band(fit, level = level), "argument_invalid", "level")
      .expect_band_condition(simultaneous_band(no_se$cate, level = level), "argument_invalid", "level")
    }
    for (target in list(0, 4, 1.5, c(1, 1), "a")) {
      .expect_band_condition(simultaneous_band(fit, target = target), "argument_invalid", "target")
    }
    for (parm in list("tau", 1L)) {
      .expect_band_condition(simultaneous_band(fit, parm = parm), "argument_invalid", "parm")
    }
    for (draws in list(0, 1.5, 18L, "a", NA_real_)) {
      .expect_band_condition(simultaneous_band(fit, draws = draws), "argument_invalid", "draws")
    }
    expect_s3_class(simultaneous_band(fit, draws = 19L, seed = 1L), "rdistnn_simultaneous_band")
    for (seed in list("a", 1.5, NA_real_, c(1, 2))) {
      .expect_band_condition(simultaneous_band(fit, seed = seed), "argument_invalid", "seed")
    }
    for (seed in list(0L, -3)) {
      expect_s3_class(simultaneous_band(fit, draws = 99L, seed = seed), "rdistnn_simultaneous_band")
    }
    for (object in no_se) {
      error <- .expect_band_condition(simultaneous_band(object), "extra_unavailable")
      expect_s3_class(error, "rdistnn_extra_unavailable")
      expect_match(conditionMessage(error), "se = TRUE", fixed = TRUE)
    }
    broken <- fit
    broken$.model <- NULL
    .expect_band_condition(simultaneous_band(broken), "state_invalid")
  })
})

test_that("fits outside the implemented layer are rejected before row construction", {
  d <- .band_data()
  tdnn <- .with_localization_policy_warnings(np_tdnn(X = d$X, X0 = d$X0, Y = d$y,
    s1 = 2L, s2 = 4L))
  error <- .expect_band_condition(simultaneous_band(tdnn), "argument_invalid", "object")
  expect_match(conditionMessage(error), "np_tdnn()", fixed = TRUE)
  p <- .make_plqr_data()
  plqr <- .with_localization_policy_warnings(plqr_dnn(X = p$X, D = p$D, g = p$g, mD = p$mD,
    Y = p$Y, theta_eval = p$theta_eval, tau = p$tau, X0 = p$X0, s = 8L))
  error <- .expect_band_condition(simultaneous_band(plqr), "argument_invalid", "object")
  expect_match(conditionMessage(error), "rdistnn_plqr_result", fixed = TRUE)
  dgp <- sim_iv_data("dgp2_iv_homog_overid", n = 100L, kx = 2L, q = 2L, seed = 27L)
  gmm <- gmm_dnn(data = dgp$data, x_cols = c("X1", "X2"), X0 = rbind(dgp$x0),
    model = .test_dr_iv_model(dgp$q), k = 2L, s = 9L)
  error <- .expect_band_condition(simultaneous_band(gmm), "argument_invalid", "object")
  expect_match(conditionMessage(error), "weighted moment", fixed = TRUE)
  error <- .expect_band_condition(simultaneous_band(list()), "argument_invalid", "object")
  expect_match(conditionMessage(error), "np_dnn(), cate_dnn(), clate_dnn() and affine_ratio_dnn()",
    fixed = TRUE)
})

test_that("band print, frame and interval methods report the simultaneous result", {
  fit <- .band_fits()$cate
  band <- .with_localization_policy_warnings(simultaneous_band(fit, level = .9, draws = 199L,
    seed = 2L))
  expect_output(ret <- withVisible(print(band)), "90% simultaneous band over 3 of 3")
  expect_false(ret$visible)
  expect_identical(ret$value, band)
  expect_output(print(band), "reference weighting")
  expect_output(print(band), "Monte Carlo 99% interval")
  expect_identical(as.data.frame(band), band$table)
  expect_named(band$table, c("coordinate_id", "target_id", "coef", "estimate", "std.error",
    "conf.low", "conf.high", "pointwise.low", "pointwise.high", "included", "reason"))
  ci <- confint(band)
  expect_identical(dimnames(ci), list(paste0("target_", 1:3), c("conf.low", "conf.high")))
  expect_equal(unname(ci[, 1L]), band$table$estimate - band$critical_value * band$table$std.error)
  expect_identical(confint(band, parm = 2L), ci[2L, , drop = FALSE])
  expect_identical(confint(band, level = .9), ci)
  .expect_band_condition(confint(band, level = .95), "argument_invalid", "level")
  .expect_band_condition(confint(band, parm = 4L), "argument_invalid", "parm")
  # The fitted interval stays pointwise and matches the band's pointwise columns.
  expect_equal(unname(confint(fit, level = .9)),
    unname(as.matrix(band$table[c("pointwise.low", "pointwise.high")])))
  expect_gt(band$critical_value, band$diagnostics$pointwise)
  expect_identical(band$level, .9)
  expect_identical(band$meta$route, "fast")
  expect_identical(band$meta$estimand, "tau")
  expect_equal(band$meta$effective_size, fit$meta$target_notices$weight_concentration)
  expect_identical(band$meta$created_with_version, as.character(getNamespaceVersion("RdistNN")))
  asymp <- .with_localization_policy_warnings(cate_dnn(X = .band_data()$X, X0 = .band_data()$X0,
    pseudo_outcome = .band_data()$y, s = 3, method = "asymp"))
  expect_output(print(.with_localization_policy_warnings(simultaneous_band(asymp, draws = 99L,
    seed = 1L))), "computational support")
  .expect_band_condition(print(structure(list(), class = "rdistnn_simultaneous_band")),
    "state_invalid")
})
