# Run from the package root with an installed revision, for example
# R_LIBS=/path/to/library Rscript --vanilla benchmark/rolling.R
# Add --weighted for unequal weights, --offset for offsets, or both.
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
colnames(x) <- paste0("x", seq_len(length.out = ncol(x = x)))
y <- rnorm(n = n)
offset <- if (with_offset) rnorm(n = n) else NULL
weights <- if (weighted) rep(x = c(0.25, 0.5, 1, 2, 4), length.out = n) else NULL

measure <- function(p, mode) {
  design <- x[, seq_len(length.out = p), drop = FALSE]
  run <- function() {
    roll_regres.fit(x = design, y = y, width = width, weights = weights,
                    offset = offset, do_downdates = downdates,
                    do_compute = outputs[[mode]])
  }
  start <- microbenchmark::get_nanotime()
  fit <- run()
  first_ms <- (microbenchmark::get_nanotime() - start) / 1e6
  # Check all five weight alignments and two later windows before timing.
  for (end in width + c(0:4, updates %/% 2L, updates)) {
    rows <- if (downdates) (end - width + 1L):end else seq_len(length.out = end)
    ref <- if (weighted) {
      stats::lm.wfit(x = design[rows, , drop = FALSE], y = y[rows], w = weights[rows],
                     offset = offset[rows])
    } else {
      stats::lm.fit(x = design[rows, , drop = FALSE], y = y[rows], offset = offset[rows])
    }
    stopifnot(ref$rank == p,
              max(abs(x = fit$coefs[end, ] - ref$coefficients)) < 1e-10)
    if (mode == "all") {
      w <- if (weighted) weights[rows] else rep(x = 1, times = length(x = rows))
      rss <- sum(w * ref$residuals^2)
      variance <- rss / ref$df.residual
      covariance <- chol2inv(x = ref$qr$qr, size = p) * variance
      adjusted <- if (with_offset) y[rows] - offset[rows] else y[rows]
      centered <- adjusted - weighted.mean(x = adjusted, w = w)
      r2 <- 1 - rss / sum(w * centered^2)
      stopifnot(fit$rank[end] == p, fit$df.residual[end] == ref$df.residual,
                abs(x = fit$sigmas[end] - sqrt(x = variance)) < 1e-10,
                abs(x = fit$r.squareds[end] - r2) < 1e-10,
                max(abs(x = fit$vcov[, , end] - covariance)) < 1e-10)
      if (end < n) {
        forecast <- sum(design[end + 1L, ] * ref$coefficients)
        if (with_offset) forecast <- forecast + offset[end + 1L]
        stopifnot(abs(x = fit$one_step_forecasts[end + 1L] - forecast) < 1e-10)
      }
    }
  }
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
  data.frame(columns = p, output = mode, downdates = downdates,
             weighted = weighted, offset = with_offset, calls = length(x = times) * batch,
             q25_ms = quantile(x = times, probs = 0.25, names = FALSE),
             median_ms = median(x = times),
             q75_ms = quantile(x = times, probs = 0.75, names = FALSE))
}

sizes <- if ("--small" %in% args)
  c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 12L, 16L) else
  c(4L, 20L, 100L)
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
