# From the package root, run Rscript --vanilla benchmark/test-precision.R
# This exercises the checkout, including local changes. To check a specific
# installation, load rollRegres and run
# testthat::test_file(path = "benchmark/test-precision.R", stop_on_failure = TRUE)
# Keep the long trend check here until the accumulated drift is fixed.
if (sys.nframe() == 0L) {
  library(package = testthat)
  devtools::load_all()
}

test_that(desc = "nearly exact fits retain their slope and residual scale", code = {
  n <- 5040L
  x <- cbind(1, rep(x = c(-1, 1), length.out = n))
  noise <- 2^-24
  y <- 2 + x[, 2L] / 2 + noise * rep(x = c(-1, -1, 1, 1), length.out = n)
  # In each complete four-row block the noise is orthogonal to both columns.
  ends <- seq.int(from = 40L, to = n, by = 4L)
  for (rolling in c(TRUE, FALSE)) {
    basic <- roll_regres.fit(x = x, y = y, width = 40L, do_downdates = rolling)
    fit <- roll_regres.fit(x = x, y = y, width = 40L, do_downdates = rolling,
                           do_compute = c("rank", "sigmas"))
    rows <- if (rolling) 40L else ends
    sigma <- noise * sqrt(x = rows / (rows - 2L))
    # Allow for loss of relative precision when subtracting fitted values
    # of order one to recover a residual of order 2^-24.
    expect_true(object = all(fit$rank[ends] == 2L))
    expect_lt(object = max(abs(x = basic$coefs[ends, 2L] - 0.5)), expected = 1e-10)
    expect_lt(object = max(abs(x = fit$coefs[ends, 2L] - 0.5)), expected = 1e-10)
    expect_lt(object = max(abs(x = fit$sigmas[ends] / sigma - 1)), expected = 1e-5)
  }
})

test_that(desc = "rolling slopes and forecasts survive a long uncentered time trend", code = {
  n <- 500001L
  i <- seq_len(length.out = n)
  x <- cbind(1, i)
  y <- rep(x = c(2, 1, 2, 0), length.out = n)
  basic <- roll_regres.fit(x = x, y = y, width = 8L)
  fit <- roll_regres.fit(x = x, y = y, width = 8L,
                         do_compute = c("rank", "1_step_forecasts"))

  # Every window has mean response 5/4 and centered time sum of squares 42.
  # The centered cross product cycles through four integers.
  ends <- 8L:(n - 1L)
  slopes <- c(-5, 1, -1, 5)[1L + ends %% 4L] / 42
  forecasts <- 5 / 4 + 4.5 * slopes
  checkpoints <- c(8L, 5008L, 100000L, n - 1L)
  if (!interactive()) {
    print(x = data.frame(end = checkpoints, exact = slopes[checkpoints - 7L],
                         slope = fit$coefs[checkpoints, 2L],
                         forecast = fit$one_step_forecasts[checkpoints + 1L]),
          digits = 10L, row.names = FALSE)
  }
  for (end in c(9:11, checkpoints)) {
    rows <- (end - 7L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows])
    expect_identical(object = ref$rank, expected = 2L)
    expect_lt(object = abs(x = ref$coefficients[2L] - slopes[end - 7L]),
              expected = 1e-10)
  }
  expect_true(object = all(fit$rank[ends] == 2L))
  # Separate the initial QR factorization from subsequent updates. Check
  # absolute errors so a large intercept cannot hide a poor slope. A slope
  # error of 1e-7 contributes 4.5e-7 to the next forecast.
  for (idx in list(1L, 2L:length(x = ends))) {
    rows <- ends[idx]
    expect_lt(object = max(abs(x = basic$coefs[rows, 2L] - slopes[idx])), expected = 1e-7)
    expect_lt(object = max(abs(x = fit$coefs[rows, 2L] - slopes[idx])), expected = 1e-7)
    expect_lt(object = max(abs(x = fit$one_step_forecasts[rows + 1L] - forecasts[idx])),
              expected = 1e-6)
  }
})
