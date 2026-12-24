# Rscript --vanilla benchmark/joint-reference.R
# Time all overlapping blocks against fresh QR and direct R products.
# The shorter width keeps the reference computation practical.
library(package = rollRegres)
set.seed(seed = 2804)
width <- 32L
n <- width + 5000L
x <- cbind(1, matrix(data = rnorm(n = 3L * n), nrow = n))
y <- rnorm(n = n)
fit <- roll_regres.fit(x = x, y = y, width = width)
ids <- width:n

reference <- function(x, width, ids) {
  # Form each map once. Only the overlapping rows contribute to a pair.
  b <- lapply(X = ids, FUN = function(i) {
    qr <- qr(x = x[(i - width + 1L):i, ])
    backsolve(r = qr.R(qr = qr), x = t(x = qr.Q(qr = qr)))
  })
  p <- ncol(x = x)
  lapply(X = seq_along(along.with = ids), FUN = function(j) {
    first <- max(1L, j - width + 1L)
    blocks <- array(data = 0, dim = c(p, p, j - first + 1L))
    for (i in first:j) {
      lag <- j - i
      blocks[, , i - first + 1L] <- tcrossprod(
        x = b[[i]][, (lag + 1L):width, drop = FALSE],
        y = b[[j]][, 1L:(width - lag), drop = FALSE])
    }
    blocks
  })
}
times <- replicate(n = 3L, expr = {
  gc()
  start <- microbenchmark::get_nanotime()
  result <- joint_vcov(object = fit, sigma = 1)
  elapsed <- microbenchmark::get_nanotime() - start
  gc()
  start <- microbenchmark::get_nanotime()
  ref <- reference(x = x, width = width, ids = ids)
  direct <- microbenchmark::get_nanotime() - start
  err <- max(mapply(FUN = function(a, b) max(abs(x = a - b)),
                    a = result$blocks, b = ref))
  stopifnot(err < 1e-10)
  c(joint_ms = elapsed / 1e6, direct_R_ms = direct / 1e6, max_error = err)
})
print(x = times)
