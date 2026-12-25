# tools/bench/bench_simultaneous.R
# -------------------------------------------------------------------
# Scaling of simultaneous-band rows, factorization and multiplier draws in n
# and the number of targets K. Draws are reduced in bounded chunks, so memory
# should grow with n * K for the rows, not with draws * K.
# Usage:
#   source("tools/bench/run_bench.R"); rdistnn_bench("simultaneous", n = 2000)
#   Rscript tools/bench/run_bench.R simultaneous n=2000 K=50 draws=9999 reps=3

rdistnn_bench_simultaneous <- function(n = 2000, p = 2, K = 50, s = 40,
                                       draws = 9999, reps = 3, seed = 1,
                                       verbose = TRUE) {
  rdistnn_bench_require()
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p)
  X0 <- matrix(rnorm(K * p) / 2, K, p)
  fit <- cate_dnn(X = X, X0 = X0, pseudo_outcome = rnorm(n), s = s,
    return = character())
  rows <- .dnn_simultaneous_rows(fit, seq_len(K))
  invariant <- sqrt(rows$factor * colSums(rows$rows^2))
  rdistnn_bench_parity(invariant, unname(fit$se), 1e-12, "standard-error invariant")
  # Equal seeds give the same draws, up to BLAS rounding, for every chunk size.
  draws_for <- function(chunk) {
    set.seed(seed)
    .simultaneous_engine(rows, .95, draws, chunk = chunk)$critical_value
  }
  stopifnot(identical(draws_for(64L), draws_for(NULL)))
  b <- bench::mark(
    rows = .dnn_simultaneous_rows(fit, seq_len(K)),
    engine = .simultaneous_engine(rows, .95, draws),
    band = simultaneous_band(fit, draws = draws, seed = seed),
    iterations = reps, check = FALSE
  )
  if (verbose) rdistnn_bench_print(b)
  invisible(b)
}
