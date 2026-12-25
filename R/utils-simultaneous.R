# Shared simultaneous-band engine (design note 20). Row adapters own estimator
# meaning and rebuild centered, parameter-scale deletion rows on the fitted
# route. This module owns inclusion, standardization, factorization, multiplier
# draws, order statistics and diagnostics; it never inspects estimator classes.

.simultaneous_reasons <- c("ok", "estimate_unavailable", "zero_variance",
  "covariance_unavailable", "numerical_failure")

.simultaneous_routes <- c("fast", "loo", "frozen", "prediction")

# Internal adapter generic. Each method lives with its estimator's retained-state
# owner, rebuilds rows for the selected fitted targets on the same deletion
# route as the reported standard errors and maps class facts to `reason`.
# Methods are registered so dispatch does not depend on the calling frame.
.dnn_simultaneous_rows <- function(object, target, parm = NULL, ...) {
  UseMethod(".dnn_simultaneous_rows")
}

# Adapter support. Bands need the fitted uncertainty that produced the reported
# standard errors; scalar classes select their family through `target` alone.
.simultaneous_require_uncertainty <- function(available) {
  if (!isTRUE(available)) {
    .dnn_abort("extra_unavailable", paste0("Simultaneous bands need fitted uncertainty. ",
      "Refit with `se = TRUE` and an active jackknife."))
  }
  invisible(NULL)
}

.simultaneous_scalar_parm <- function(parm) {
  if (!is.null(parm)) {
    .abort_bad_arg("parm", "must be NULL for scalar-parameter fits; select the family with `target`")
  }
  invisible(NULL)
}

# The theory-scope code describes the weighting and never filters output:
# exact single-scale DNN with k = 1 is the affine reference development.
.simultaneous_meta <- function(object, target, estimand, effective_size) {
  meta <- object$meta
  reference <- identical(meta$method, "exact") && is.null(meta$s1) &&
    isTRUE(as.integer(meta$k) == 1L)
  list(class = class(object)[[1L]], estimand = estimand,
    scope = if (reference) "affine_reference" else "computational",
    n = meta$n, m = meta$m,
    method = meta$method, k = meta$k, s = meta$s, distance = meta$distance,
    jackknife = meta$jackknife, candidate_id = meta$candidate_id,
    effective_size = unname(as.numeric(effective_size)[target]),
    tie_rule = meta$tie_rule)
}

# Rows share observation identities across coordinates; that common indexing
# carries the cross-target dependence. Coordinates of vector parameters share a
# target and are distinguished by `coef`. Rows of excluded coordinates are not
# read and may be missing.
.simultaneous_rows <- function(rows, target_id, coef, estimate, std.error, reason,
                               route, meta) {
  invariant <- function(message) {
    .dnn_abort("internal_invariant", paste0(
      "Simultaneous row adapter returned ", message, "."))
  }
  K <- length(target_id)
  if (length(coef) == 1L) coef <- rep(coef, K)
  if (!is.matrix(rows) || !is.numeric(rows) || nrow(rows) < 2L || ncol(rows) != K) {
    invariant("rows that are not an n by K numeric matrix with n >= 2")
  }
  if (length(coef) != K || length(estimate) != K || length(std.error) != K ||
      length(reason) != K || !all(reason %in% .simultaneous_reasons)) {
    invariant("coordinate fields that are misaligned or outside the status vocabulary")
  }
  if (!is.character(route) || length(route) != 1L || !route %in% .simultaneous_routes) {
    invariant("an unknown deletion route")
  }
  coordinate_id <- paste0("target_", target_id)
  if (anyDuplicated(target_id)) coordinate_id <- paste0(coordinate_id, ":", coef)
  coordinates <- data.frame(coordinate_id = coordinate_id,
    target_id = as.integer(target_id), coef = as.character(coef),
    estimate = as.numeric(estimate), std.error = as.numeric(std.error),
    included = reason == "ok", reason = as.character(reason),
    stringsAsFactors = FALSE)
  n <- nrow(rows)
  structure(list(rows = unname(rows), coordinates = coordinates, n = n,
    factor = (n - 1) / n, route = route, meta = meta),
    class = "rdistnn_simultaneous_rows")
}

# Deletion engines return support-shifted arrays. Center each coordinate about
# an observed reference before its mean, so that the reference cancels exactly.
.simultaneous_center <- function(deletions) {
  deletions <- as.matrix(deletions)
  for (j in seq_len(ncol(deletions))) {
    z <- deletions[, j]
    if (any(!is.finite(z))) {
      deletions[, j] <- NA_real_
      next
    }
    z <- z - .numeric_signal_level(matrix(z, ncol = 1L))
    deletions[, j] <- z - mean(z)
  }
  deletions
}

# Map shared facts after the adapter's class facts. Dividing a finite row by a
# positive finite standard error is correctly rounded and bounded by one for
# consistent rows, so standardization needs no range normalization. A column
# whose norm departs from one does not match its reported standard error.
.simultaneous_standardize <- function(x) {
  coordinates <- x$coordinates
  reason <- coordinates$reason
  ok <- reason == "ok"
  reason[ok & !is.finite(coordinates$estimate)] <- "estimate_unavailable"
  ok <- reason == "ok"
  reason[ok & !is.finite(coordinates$std.error)] <- "covariance_unavailable"
  ok <- reason == "ok"
  reason[ok & coordinates$std.error == 0] <- "zero_variance"
  reason[reason == "ok" & coordinates$std.error < 0] <- "covariance_unavailable"
  U <- matrix(NA_real_, x$n, nrow(coordinates))
  for (j in which(reason == "ok")) {
    u <- sqrt(x$factor) * (x$rows[, j] / coordinates$std.error[j])
    if (any(!is.finite(u)) || abs(sum(u * u) - 1) > sqrt(.Machine$double.eps)) {
      reason[j] <- "numerical_failure"
    } else {
      U[, j] <- u
    }
  }
  coordinates$reason <- reason
  coordinates$included <- reason == "ok"
  list(U = U[, coordinates$included, drop = FALSE], coordinates = coordinates)
}

# Thin SVD of the standardized rows. With loading = S_r Q_r', the draw
# t(loading) %*% eta has exactly the conditional law of U' xi. The cutoff is the
# relative convention of the fitted Mahalanobis geometry (design 18).
.simultaneous_loading <- function(U) {
  decomposition <- svd(U, nu = 0L)
  d <- decomposition$d
  keep <- which(d > max(dim(U)) * .Machine$double.eps * max(d))
  t(decomposition$v[, keep, drop = FALSE]) * d[keep]
}

.simultaneous_row_maxima <- function(G) {
  A <- abs(G)
  A[cbind(seq_len(nrow(A)), max.col(A, ties.method = "first"))]
}

.simultaneous_chunk <- function(K) {
  max(1L, as.integer(2^20 %/% max(1L, K)))
}

# Each draw consumes `rank` consecutive normals, so chunk boundaries keep
# the stream and change maxima only by BLAS rounding. One chunk of draws is
# held at a time.
.simultaneous_draw_maxima <- function(loading, draws, chunk) {
  rank <- nrow(loading)
  maxima <- numeric(draws)
  start <- 1L
  while (start <= draws) {
    size <- min(chunk, draws - start + 1L)
    eta <- matrix(stats::rnorm(rank * size), rank, size)
    maxima[seq.int(start, length.out = size)] <-
      .simultaneous_row_maxima(crossprod(eta, loading))
    start <- start + size
  }
  maxima
}

# Fixture route: supplied B x n multipliers act on the standardized rows
# directly, independently of rank decisions and singular-vector signs.
.simultaneous_supplied_maxima <- function(U, multipliers, chunk) {
  draws <- nrow(multipliers)
  maxima <- numeric(draws)
  start <- 1L
  while (start <= draws) {
    index <- seq.int(start, min(draws, start + chunk - 1L))
    maxima[index] <- .simultaneous_row_maxima(
      multipliers[index, , drop = FALSE] %*% U)
    start <- max(index) + 1L
  }
  maxima
}

# Smallest rank k with k / (draws + 1) >= level. The relative shrink keeps a
# rounded product just above an integer from moving the rank up by one.
.simultaneous_rank <- function(level, draws) {
  as.integer(ceiling(level * (draws + 1) * (1 - 2 * .Machine$double.eps)))
}

# The rank-k order statistic of exchangeable draws exceeds a new draw from the
# same law with probability k / (draws + 1). The Monte Carlo interval for the
# ideal quantile uses distribution-free binomial order-statistic ranks.
.simultaneous_quantile <- function(maxima, level) {
  draws <- length(maxima)
  rank <- .simultaneous_rank(level, draws)
  lower <- as.integer(stats::qbinom(.005, draws, level))
  upper <- as.integer(stats::qbinom(.995, draws, level)) + 1L
  ranks <- c(lower, rank, upper)
  ranks <- ranks[ranks >= 1L & ranks <= draws]
  sorted <- sort(maxima, partial = unique(ranks))
  value <- function(k) if (k >= 1L && k <= draws) sorted[[k]] else NA_real_
  list(value = value(rank), rank = rank,
    interval = c(lower = value(lower), upper = value(upper)))
}

# Sidak's inequality bounds the maximum of K unit-variance Gaussian coordinates
# under arbitrary correlation; 1 - level^(1/K) is formed without cancellation.
.simultaneous_sidak <- function(level, K) {
  .dnn_normal_critical_alpha(-expm1(log(level) / K))
}

.simultaneous_validate_multipliers <- function(multipliers, n, level) {
  if (!is.matrix(multipliers) || !is.numeric(multipliers) ||
      ncol(multipliers) != n || nrow(multipliers) < 1L ||
      any(!is.finite(multipliers))) {
    .abort_bad_arg("multipliers", sprintf(
      "must be a finite numeric matrix with one column per observation (n=%d)", n))
  }
  if (.simultaneous_rank(level, nrow(multipliers)) > nrow(multipliers)) {
    .abort_bad_arg("multipliers", "must supply enough rows for the requested level")
  }
  multipliers
}

# One public band computation. The caller owns the random-number scope.
.simultaneous_engine <- function(x, level, draws, multipliers = NULL, chunk = NULL) {
  standardized <- .simultaneous_standardize(x)
  U <- standardized$U
  coordinates <- standardized$coordinates
  K <- ncol(U)
  if (is.null(chunk)) chunk <- .simultaneous_chunk(K)
  pointwise <- .dnn_normal_critical(level)
  if (!is.null(multipliers)) {
    multipliers <- .simultaneous_validate_multipliers(multipliers, x$n, level)
    draws <- nrow(multipliers)
  }
  rank <- NA_integer_
  exact <- FALSE
  critical <- NA_real_
  interval <- c(lower = NA_real_, upper = NA_real_)
  if (K > 0L) {
    if (is.null(multipliers)) {
      loading <- .simultaneous_loading(U)
      rank <- nrow(loading)
      exact <- rank == 1L
    }
    if (exact) {
      # One retained direction gives max_k |G_k| = |eta| exactly.
      critical <- pointwise
      interval[] <- pointwise
    } else {
      maxima <- if (is.null(multipliers)) {
        .simultaneous_draw_maxima(loading, draws, chunk)
      } else {
        .simultaneous_supplied_maxima(U, multipliers, chunk)
      }
      quantile <- .simultaneous_quantile(maxima, level)
      critical <- quantile$value
      interval <- quantile$interval
    }
  }
  table <- coordinates[c("coordinate_id", "target_id", "coef", "estimate", "std.error")]
  delta <- critical * coordinates$std.error
  table$conf.low <- ifelse(coordinates$included, coordinates$estimate - delta, NA_real_)
  table$conf.high <- ifelse(coordinates$included, coordinates$estimate + delta, NA_real_)
  delta <- pointwise * coordinates$std.error
  table$pointwise.low <- ifelse(coordinates$included, coordinates$estimate - delta, NA_real_)
  table$pointwise.high <- ifelse(coordinates$included, coordinates$estimate + delta, NA_real_)
  table$included <- coordinates$included
  table$reason <- coordinates$reason
  rownames(table) <- table$coordinate_id
  list(table = table, critical_value = critical, diagnostics = list(
    pointwise = pointwise,
    sidak = if (K > 0L) .simultaneous_sidak(level, K) else NA_real_,
    monte_carlo = interval, rank = rank, exact = exact,
    included = K, coordinates = nrow(coordinates),
    order_rank = .simultaneous_rank(level, draws), draws = as.integer(draws),
    route = if (is.null(multipliers)) "decomposition" else "supplied"))
}

# Excluded coordinates stay in the table; the warning only summarizes them.
.simultaneous_warn_excluded <- function(table) {
  excluded <- !table$included
  if (!any(excluded)) return(invisible(NULL))
  .dnn_warn("partial_result", sprintf(paste0(
    "Simultaneous bounds are unavailable for %d of %d coordinate(s); the band ",
    "covers the included coordinates only. Inspect `table$reason` for details."),
    sum(excluded), length(excluded)),
    affected = sum(excluded), examples = unique(table$target_id[excluded]))
  invisible(NULL)
}
