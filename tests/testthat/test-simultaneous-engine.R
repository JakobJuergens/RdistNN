# Shared simultaneous-band engine: exact rank-one results, deterministic bounds,
# law equivalence, order statistics, draw chunking and coordinate statuses.

test_that("rank-one rows give the pointwise value exactly without random numbers", {
  .test_rng_scope({
    z <- c(-2, 1, 0, 3, -1, -1)
    for (rows in list(matrix(z), cbind(z, -2 * z, z / 8))) {
      set.seed(3)
      before <- .Random.seed
      band <- .simultaneous_engine(.band_rows(rows), .9, 999L)
      expect_identical(.Random.seed, before)
      expect_identical(band$critical_value, .dnn_normal_critical(.9))
      expect_identical(band$diagnostics$rank, 1L)
      expect_true(band$diagnostics$exact)
      expect_identical(unname(band$diagnostics$monte_carlo), rep(.dnn_normal_critical(.9), 2L))
    }
  })
})

test_that("orthogonal standardized rows approach the Sidak value", {
  .test_rng_scope({
    centered <- scale(matrix(stats::rnorm(40L * 5L), 40L, 5L), scale = FALSE)
    rows <- qr.Q(qr(centered))
    expect_equal(crossprod(rows), diag(5L), tolerance = 1e-12)
    band <- .simultaneous_engine(.band_rows(rows), .95, 49999L)
    sidak <- stats::qnorm((1 + .95^(1 / 5)) / 2)
    expect_equal(band$diagnostics$sidak, sidak, tolerance = 1e-14)
    expect_identical(band$diagnostics$rank, 5L)
    expect_false(band$diagnostics$exact)
    # Monte Carlo standard error is about 0.007 at this draw count.
    expect_lt(abs(band$critical_value - sidak), .04)
    supplied <- .simultaneous_engine(.band_rows(rows), .95, NULL,
      multipliers = .band_multipliers(49999L, 40L))
    expect_lt(abs(supplied$critical_value - sidak), .04)
  }, seed = 11)
})

test_that("critical values respect the deterministic bounds without clamping", {
  .test_rng_scope({
    rows <- scale(matrix(stats::rnorm(50L * 6L), 50L, 6L) %*% matrix(stats::runif(36L), 6L),
      scale = FALSE)
    band <- .simultaneous_engine(.band_rows(rows), .95, 4999L)
    d <- band$diagnostics
    expect_lte(d$pointwise, d$monte_carlo[["upper"]])
    expect_gte(d$sidak, d$monte_carlo[["lower"]])
    expect_true(d$monte_carlo[["lower"]] <= band$critical_value &&
      band$critical_value <= d$monte_carlo[["upper"]])
  }, seed = 12)
  # A supplied sample below the pointwise value is reported as computed.
  rows <- matrix(0, 6L, 2L)
  rows[1L, ] <- c(1, -3)
  multipliers <- matrix(0, 19L, 6L)
  multipliers[, 1L] <- seq_len(19L) / 10
  band <- .simultaneous_engine(.band_rows(rows), .95, NULL, multipliers = multipliers)
  expect_equal(band$critical_value, 1.9, tolerance = 1e-14)
  expect_lt(band$critical_value, band$diagnostics$pointwise)
})

test_that("the order statistic follows the finite-draw rank rule", {
  expect_identical(.simultaneous_rank(.95, 9999L), 9500L)
  expect_identical(.simultaneous_rank(.9, 99L), 90L)
  expect_identical(.simultaneous_rank(.99, 999L), 990L)
  expect_identical(.simultaneous_rank(.95, 19L), 19L)
  expect_identical(.simultaneous_rank(.95, 18L), 19L)
  quantile <- .simultaneous_quantile(as.numeric(9999:1), .95)
  expect_identical(quantile$value, 9500)
  expect_identical(unname(quantile$interval),
    c(stats::qbinom(.005, 9999, .95), stats::qbinom(.995, 9999, .95) + 1))
  small <- .simultaneous_quantile(as.numeric(1:19), .95)
  expect_identical(small$value, 19)
  expect_true(is.na(small$interval[["upper"]]))
  rows <- matrix(0, 6L, 2L)
  rows[1L, ] <- c(2, 1)
  multipliers <- matrix(0, 99L, 6L)
  multipliers[, 1L] <- ((seq_len(99L) * 37L) %% 99L + 1L) * (-1)^seq_len(99L)
  band <- .simultaneous_engine(.band_rows(rows), .9, NULL, multipliers = multipliers)
  expect_equal(band$critical_value, 90, tolerance = 1e-14)
  expect_identical(band$diagnostics$order_rank, 90L)
  expect_identical(band$diagnostics$draws, 99L)
  expect_identical(band$diagnostics$route, "supplied")
})

test_that("the factorization reproduces the standardized correlation", {
  .test_rng_scope({
    for (dims in list(c(30L, 4L), c(6L, 10L))) {
      rows <- scale(matrix(stats::rnorm(prod(dims)), dims[1L], dims[2L]), scale = FALSE)
      U <- .simultaneous_standardize(.band_rows(rows))$U
      expect_equal(colSums(U^2), rep(1, dims[2L]), tolerance = 1e-14)
      loading <- .simultaneous_loading(U)
      expect_equal(crossprod(loading), crossprod(U), tolerance = 1e-12)
      expect_identical(nrow(loading), min(dims[1L] - 1L, dims[2L]))
    }
    rows <- scale(matrix(stats::rnorm(60L), 20L, 3L), scale = FALSE)
    rows <- cbind(rows, rows[, 1L] - rows[, 2L], 3 * rows[, 3L])
    U <- .simultaneous_standardize(.band_rows(rows))$U
    expect_identical(nrow(.simultaneous_loading(U)), 3L)
    decomposition <- .simultaneous_engine(.band_rows(rows), .95, 19999L)
    supplied <- .simultaneous_engine(.band_rows(rows), .95, NULL,
      multipliers = .band_multipliers(19999L, 20L))
    expect_identical(decomposition$diagnostics$rank, 3L)
    expect_lt(abs(decomposition$critical_value - supplied$critical_value), .06)
  }, seed = 13)
})

# Optimized BLAS kernels may round a product differently for different block
# sizes, so maxima agree to rounding while the random stream agrees exactly.
test_that("chunk boundaries keep the stream and change maxima only by rounding", {
  .test_rng_scope({
    rows <- scale(matrix(stats::rnorm(80L), 20L, 4L), scale = FALSE)
    loading <- .simultaneous_loading(.simultaneous_standardize(.band_rows(rows))$U)
    draws <- lapply(c(1L, 7L, 999L, 5000L), function(chunk) {
      set.seed(21)
      list(maxima = .simultaneous_draw_maxima(loading, 999L, chunk), state = .Random.seed)
    })
    for (other in draws[-1L]) {
      expect_identical(other$state, draws[[1L]]$state)
      expect_equal(other$maxima, draws[[1L]]$maxima, tolerance = 1e-13)
    }
    set.seed(21)
    a <- .simultaneous_engine(.band_rows(rows), .95, 999L, chunk = 3L)
    set.seed(21)
    b <- .simultaneous_engine(.band_rows(rows), .95, 999L)
    expect_equal(a, b, tolerance = 1e-13)
    multipliers <- .band_multipliers(301L, 20L)
    U <- .simultaneous_standardize(.band_rows(rows))$U
    expect_equal(.simultaneous_supplied_maxima(U, multipliers, 4L),
      .simultaneous_supplied_maxima(U, multipliers, 301L), tolerance = 1e-13)
  })
})

test_that("coordinate statuses exclude unusable coordinates without affecting neighbors", {
  .test_rng_scope({
    rows <- scale(matrix(stats::rnorm(30L * 6L), 30L, 6L), scale = FALSE)
    se <- sqrt(29 / 30 * colSums(rows^2))
    estimate <- c(1, NA, 2, 3, 4, 5)
    bad_se <- se
    bad_se[3L] <- 0
    bad_se[4L] <- NA
    bad_se[5L] <- 2 * se[5L]
    x <- .simultaneous_rows(rows, 1:6, "mu", estimate, bad_se, rep("ok", 6L), "fast", list())
    multipliers <- .band_multipliers(999L, 30L)
    band <- .simultaneous_engine(x, .95, NULL, multipliers = multipliers)
    expect_identical(band$table$reason, c("ok", "estimate_unavailable", "zero_variance",
      "covariance_unavailable", "numerical_failure", "ok"))
    expect_identical(band$table$included, c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
    expect_true(all(is.na(band$table[!band$table$included,
      c("conf.low", "conf.high", "pointwise.low", "pointwise.high")])))
    expect_identical(band$diagnostics$included, 2L)
    expect_identical(band$diagnostics$coordinates, 6L)
    kept <- .simultaneous_engine(.simultaneous_rows(rows[, c(1L, 6L)], c(1L, 6L), "mu",
      estimate[c(1L, 6L)], se[c(1L, 6L)], rep("ok", 2L), "fast", list()), .95, NULL,
      multipliers = multipliers)
    expect_equal(band$critical_value, kept$critical_value, tolerance = 1e-14)
    expect_equal(band$table[band$table$included, c("conf.low", "conf.high")],
      kept$table[, c("conf.low", "conf.high")], tolerance = 1e-14)
    adapter <- .simultaneous_rows(rows[, 1:2], 1:2, "mu", c(1, 2), se[1:2],
      c("ok", "covariance_unavailable"), "frozen", list())
    expect_identical(.simultaneous_engine(adapter, .95, 99L)$table$reason,
      c("ok", "covariance_unavailable"))
    none <- .simultaneous_engine(.simultaneous_rows(rows[, 1:2], 1:2, "mu", c(NA, NA),
      se[1:2], rep("ok", 2L), "fast", list()), .95, 99L)
    expect_true(is.na(none$critical_value))
    expect_true(is.na(none$diagnostics$rank))
    expect_true(is.na(none$diagnostics$sidak))
    expect_identical(none$diagnostics$included, 0L)
  }, seed = 14)
})

test_that("adapter row objects enforce the shared schema", {
  rows <- matrix(c(1, -1, 0, 2, 0, -2), 3L)
  for (call in list(
    function() .simultaneous_rows(rows[, 1L], 1L, "mu", 1, 1, "ok", "fast", list()),
    function() .simultaneous_rows(rows, 1:2, "mu", 1, c(1, 1), c("ok", "ok"), "fast", list()),
    function() .simultaneous_rows(rows, 1:2, "mu", c(1, 1), c(1, 1), c("ok", "bad"), "fast", list()),
    function() .simultaneous_rows(rows, 1:2, "mu", c(1, 1), c(1, 1), c("ok", "ok"), "other", list())
  )) {
    .expect_band_condition(call(), "internal_invariant")
  }
  vector <- .simultaneous_rows(rows, c(4L, 4L), c("a", "b"), c(1, 1), c(1, 1),
    c("ok", "ok"), "fast", list())
  expect_identical(vector$coordinates$coordinate_id, c("target_4:a", "target_4:b"))
  expect_identical(vector$factor, 2 / 3)
})
