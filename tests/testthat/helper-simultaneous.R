# Independent simultaneous-band oracles. Deletion rows come from explicit
# finite-subset weights on each deleted sample; no package deletion helper,
# row adapter or covariance assembly is used. Ratio rows divide each centered
# component by the full first stage before combining them.
.band_reference_rows <- function(X, X0, numerator, s, k = 1L, denominator = NULL) {
  deletions <- function(signal) t(vapply(seq_len(nrow(X)), function(i) {
    as.numeric(crossprod(signal[-i], .tie_reference_weights(X[-i, , drop = FALSE], X0, k, s)))
  }, numeric(nrow(X0))))
  centered <- function(L) sweep(L, 2L, colMeans(L), "-")
  rows <- centered(deletions(numerator))
  if (is.null(denominator)) return(rows)
  W <- .tie_reference_weights(X, X0, k, s)
  first_stage <- as.numeric(crossprod(denominator, W))
  theta <- as.numeric(crossprod(numerator, W)) / first_stage
  sweep(sweep(centered(deletions(denominator)), 2L, theta, "*") - rows, 2L, first_stage, "/")
}

.band_data <- function() list(
  X = cbind(a = c(-2, -1, 0, .5, 1, 2, 4, 3), b = c(3, 1, 0, -1, 3, 2, -1, .5)),
  X0 = rbind(c(-.2, .1), c(1.7, 1), c(0, -.6)),
  y = c(2, -1, 3, 7, -2, 4, 1, 0),
  d = c(1, .5, 1.5, 2, .8, 1.2, 1, 1.6)
)

.band_fits <- function(jackknife = "fast", ...) {
  d <- .band_data()
  .with_localization_policy_warnings(list(
    np = np_dnn(X = d$X, X0 = d$X0, Y = d$y, s = 3, jackknife = jackknife, ...),
    cate = cate_dnn(X = d$X, X0 = d$X0, pseudo_outcome = d$y, s = 3,
      jackknife = jackknife, ...),
    ratio = affine_ratio_dnn(X = d$X, X0 = d$X0, numerator = d$y, denominator = d$d,
      s = 3, jackknife = jackknife, ...)
  ))
}

# Multipliers for the deterministic fixture route, drawn in a test-only scope.
.band_multipliers <- function(draws, n, seed = 41L) {
  .test_rng_scope(matrix(stats::rnorm(draws * n), draws, n), seed = seed)
}

# Synthetic engine input: standard errors follow the rows unless supplied.
.band_rows <- function(rows, se = NULL, estimate = 0, reason = "ok") {
  K <- ncol(rows)
  if (is.null(se)) se <- sqrt((nrow(rows) - 1) / nrow(rows) * colSums(rows^2))
  .simultaneous_rows(rows, seq_len(K), "mu", rep(estimate, length.out = K), se,
    rep(reason, length.out = K), route = "fast", meta = list(scope = "computational"))
}

.expect_band_condition <- function(expr, code, argument = NULL) {
  error <- expect_error(expr, class = "rdistnn_error")
  expect_identical(error$code, code)
  if (!is.null(argument)) expect_identical(error$argument, argument)
  invisible(error)
}
