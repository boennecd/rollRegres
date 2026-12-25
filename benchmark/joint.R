# Rscript --vanilla benchmark/joint.R
# Run with one BLAS thread. The largest result is about 3.72 GiB.
# Select every 16th endpoint in the 100-column rolling fit. All 5,001
# endpoints would require about 93 GiB for the blocks alone.
library(package = rollRegres)
set.seed(seed = 471)
width <- 256L
n <- width + 5000L
x <- matrix(data = rnorm(n = n * 100L), nrow = n)
x[, 1L] <- 1
y <- rnorm(n = n)
measure <- function(p, rolling, weighted) {
  design <- x[, seq_len(length.out = p), drop = FALSE]
  w <- if (weighted) rep(x = c(0.25, 0.5, 1, 2, 4), length.out = n) else NULL
  fit <- roll_regres.fit(x = design, y = y, weights = w, width = width,
                         do_downdates = rolling)
  step <- if (rolling && p == 100L) 16L else 1L
  ids <- seq.int(from = width, to = n, by = step)
  # Compare an interior block and a late block with fresh QR fits. Each
  # influence matrix has zero columns for observations outside its window.
  ref <- function(i) {
    rows <- if (rolling) (i - width + 1L):i else 1:i
    a <- design[rows, , drop = FALSE]
    if (weighted) a <- a * sqrt(x = w[rows])
    qr <- qr(x = a)
    out <- matrix(data = 0, nrow = p, ncol = n)
    out[, rows] <- backsolve(r = qr.R(qr = qr), x = t(x = qr.Q(qr = qr)))
    out
  }
  times <- numeric(length = 3L)
  for (k in seq_along(along.with = times)) {
    gc()
    start <- microbenchmark::get_nanotime()
    v <- joint_vcov(object = fit, sigma = 1, windows = ids)
    times[k] <- (microbenchmark::get_nanotime() - start) / 1e6
    if (k == 1L) {
      size <- as.double(x = object.size(x = v)) / 2^20
      for (j in ids[c(10L, length(x = ids))]) {
        i <- j - 7L * step
        block <- joint_block(object = v, i = i, j = j)
        stopifnot(max(abs(x = block - tcrossprod(x = ref(i = i), y = ref(i = j)))) < 1e-10)
      }
    }
    rm(v)
  }
  cat(p, rolling, weighted, length(x = ids), round(x = size, digits = 2L),
      round(x = median(x = times), digits = 2L), "\n")
}
cat("columns rolling weighted endpoints MiB median_ms\n")
for (p in c(4L, 20L, 100L))
  for (rolling in c(TRUE, FALSE))
    for (weighted in c(FALSE, TRUE))
      measure(p = p, rolling = rolling, weighted = weighted)
print(x = sessionInfo())
