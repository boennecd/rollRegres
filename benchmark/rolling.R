# Run from the package root with an installed revision, for example
# R_LIBS=/path/to/library Rscript --vanilla benchmark/rolling.R
# Add --weighted for unequal weights, --offset for offsets, or both.
# Add --trend for minute timestamps, including a 20-row window with two
# columns to check for repeated fits on short windows.
# Add --expanding to update without removing rows.
# Add --small to check the crossover for narrow designs.
# Use one BLAS thread. The largest covariance array needs about 401 MiB.
args <- commandArgs(trailingOnly = TRUE)
paired <- "--compare" %in% args
if (paired) {
  library(package = rollRegres, lib.loc = args[2L])
} else {
  library(package = rollRegres)
}

width <- 256L
updates <- 5000L
n <- width + updates
with_offset <- "--offset" %in% args
weighted <- "--weighted" %in% args
downdates <- !("--expanding" %in% args)
outputs <- list(coefficients = character(),
                all = c("sigmas", "r.squareds", "1_step_forecasts",
                        "vcov", "rank", "df.residual"))

set.seed(seed = 471)
x <- matrix(data = rnorm(n = n * 100L), nrow = n)
x[, 1L] <- 1
trend <- "--trend" %in% args
if (trend)
  x[, 2L] <- 1735689600 + 60 * (seq_len(length.out = n) - 1L)
colnames(x) <- paste0("x", seq_len(length.out = ncol(x = x)))
y <- rnorm(n = n)
offset <- if (with_offset) rnorm(n = n) else NULL
weights <- if (weighted) rep(x = c(0.25, 0.5, 1, 2, 4), length.out = n) else NULL

measure <- function(p, mode) {
  if (trend && p == 2L) {
    width <- 20L
    n <- width + updates
    rows <- seq_len(length.out = n)
    x <- x[rows, , drop = FALSE]
    y <- y[rows]
    if (weighted) weights <- weights[rows]
    if (with_offset) offset <- offset[rows]
  }
  design <- x[, seq_len(length.out = p), drop = FALSE]
  run <- function() {
    roll_regres.fit(x = design, y = y, width = width, weights = weights,
                    offset = offset, do_downdates = downdates,
                    do_compute = outputs[[mode]])
  }
  start <- microbenchmark::get_nanotime()
  fit <- run()
  first_ms <- (microbenchmark::get_nanotime() - start) / 1e6
  max_error <- 0
  # Check all five weight alignments and two later windows before timing.
  for (end in width + c(0:4, updates %/% 2L, updates)) {
    rows <- if (downdates) (end - width + 1L):end else seq_len(length.out = end)
    local <- design[rows, , drop = FALSE]
    if (trend) {
      # A fresh fit on raw timestamps can lose accuracy too. Compare in
      # local minutes, then map coefficients and covariance back to seconds.
      origin <- local[1L, 2L]
      local[, 2L] <- (local[, 2L] - origin) / 60
    }
    ref <- if (weighted) {
      stats::lm.wfit(x = local, y = y[rows], w = weights[rows],
                     offset = offset[rows])
    } else {
      stats::lm.fit(x = local, y = y[rows], offset = offset[rows])
    }
    stopifnot(ref$rank == p)
    beta <- ref$coefficients
    if (trend) {
      beta[2L] <- beta[2L] / 60
      beta[1L] <- beta[1L] - origin * beta[2L]
    }
    # Report the largest sampled error, scaled for large entries. Keep
    # the original absolute checks for the ordinary benchmark.
    error <- function(actual, expected) {
      scale <- if (trend) pmax(1, abs(x = expected)) else 1
      max(abs(x = actual - expected) / scale)
    }
    max_error <- max(max_error, error(actual = fit$coefs[end, ], expected = beta))
    if (mode == "all") {
      w <- if (weighted) weights[rows] else rep(x = 1, times = length(x = rows))
      rss <- sum(w * ref$residuals^2)
      variance <- rss / ref$df.residual
      covariance <- chol2inv(x = ref$qr$qr, size = p) * variance
      if (trend) {
        map <- diag(x = p)
        map[1L, 2L] <- -origin / 60
        map[2L, 2L] <- 1 / 60
        covariance <- map %*% covariance %*% t(x = map)
      }
      adjusted <- if (with_offset) y[rows] - offset[rows] else y[rows]
      centered <- adjusted - weighted.mean(x = adjusted, w = w)
      r2 <- 1 - rss / sum(w * centered^2)
      stopifnot(fit$rank[end] == p, fit$df.residual[end] == ref$df.residual)
      max_error <- max(max_error, abs(x = fit$sigmas[end] - sqrt(x = variance)),
                       abs(x = fit$r.squareds[end] - r2),
                       error(actual = fit$vcov[, , end], expected = covariance))
      if (end < n) {
        next_row <- design[end + 1L, ]
        if (trend) next_row[2L] <- (next_row[2L] - origin) / 60
        forecast <- sum(next_row * ref$coefficients)
        if (with_offset) forecast <- forecast + offset[end + 1L]
        max_error <- max(max_error, abs(x = fit$one_step_forecasts[end + 1L] - forecast))
      }
    }
  }
  stopifnot(is.finite(x = max_error))
  if (!trend) stopifnot(max_error < 1e-10)
  rm(fit)
  # Earlier versions refit every offset window. A single expanding
  # fit can take minutes. Keep that measurement and label its sample size.
  batch <- 1L
  times <- first_ms
  if (first_ms <= 5000) {
    if (first_ms < 10) batch <- 10L else if (first_ms < 50) batch <- 3L
    times <- replicate(n = 5L, expr = {
      gc()
      start <- microbenchmark::get_nanotime()
      for (i in seq_len(length.out = batch)) run()
      (microbenchmark::get_nanotime() - start) / (1e6 * batch)
    })
  }
  data.frame(columns = p, width = width, output = mode, downdates = downdates,
             weighted = weighted, offset = with_offset, max_error = max_error, calls = length(x = times) * batch,
             q25_ms = quantile(x = times, probs = 0.25, names = FALSE),
             median_ms = median(x = times),
             q75_ms = quantile(x = times, probs = 0.75, names = FALSE))
}

sizes <- if ("--small" %in% args)
  c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 12L, 16L) else
  c(if (trend) 2L, 4L, 20L, 100L)
results <- list()
for (p in sizes)
  for (mode in names(x = outputs))
    results[[length(x = results) + 1L]] <- measure(p = p, mode = mode)
results <- do.call(what = rbind, args = results)
if (paired) {
  saveRDS(object = results, file = args[3L])
} else {
  print(x = results, row.names = FALSE)
  print(x = sessionInfo())
}
