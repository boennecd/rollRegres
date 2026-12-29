test_that(desc = "a fixed origin preserves small slopes across many downdates", code = {
  i <- seq_len(length.out = 5008L)
  y <- rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = cbind(1, 1e6 + i), y = y, width = 8L,
                         do_compute = "1_step_forecasts")
  ends <- 8:5007
  # The centered time sum of squares is 42 and the response mean is 1.25.
  slopes <- c(-5, 1, -1, 5)[1L + ends %% 4L] / 42
  expect_lt(object = max(abs(x = fit$coefs[ends, 2L] - slopes)), expected = 1e-10)
  expect_lt(object = max(abs(x = fit$one_step_forecasts[ends + 1L] -
                               (1.25 + 4.5 * slopes))), expected = 1e-9)
})

test_that(desc = "weighted minute timestamps retain the original intercept and covariance", code = {
  i <- seq_len(length.out = 520L)
  time <- 1735689600 + 60 * (i - 1L)
  w <- rep(x = c(1, 2, 4, 8, 16), length.out = length(x = i))
  y <- rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = cbind(1, time), y = y, weights = w, width = 20L,
                         do_compute = c("vcov", "rank", "1_step_forecasts"))
  # The weights and response repeat every 20 rows. Use integer sums on
  # local minutes to avoid cancellation in the reference calculation.
  ends <- 20:519
  ref <- vapply(X = 20:39, FUN = function(end) {
    rows <- (end - 19L):end
    t <- 0:19
    s <- sum(w[rows])
    tx <- sum(w[rows] * t)
    ty <- sum(w[rows] * y[rows])
    den <- s * sum(w[rows] * t^2) - tx^2
    b <- (s * sum(w[rows] * y[rows] * t) - tx * ty) / den
    rss <- sum(w[rows] * (y[rows] - ty / s - b * (t - tx / s))^2)
    c(ty / s, tx / s, b / 60, rss / 18, s / (den * 3600))
  }, FUN.VALUE = numeric(length = 5L))[, 1L + ends %% 20L]
  xbar <- time[ends - 19L] + 60 * ref[2L, ]
  slope <- ref[3L, ]
  intercept <- ref[1L, ] - slope * xbar
  variance <- ref[4L, ] * ref[5L, ]
  expect_true(object = all(fit$rank[ends] == 2L))
  expect_lt(object = max(abs(x = fit$coefs[ends, 2L] - slope)), expected = 1e-14)
  expect_lt(object = max(abs(x = fit$coefs[ends, 1L] - intercept)), expected = 2e-5)
  expect_lt(object = max(abs(x = fit$one_step_forecasts[ends + 1L] -
                         (ref[1L, ] + slope * (20 - ref[2L, ]) * 60))), expected = 1e-10)
  expect_lt(object = max(abs(x = fit$vcov[1L, 2L, ends] / (-xbar * variance) - 1)),
            expected = 1e-10)
  expect_lt(object = max(abs(x = fit$vcov[1L, 1L, ends] /
                         (ref[4L, ] / sum(w[1:20]) + xbar^2 * variance) - 1)),
            expected = 1e-10)
})

test_that(desc = "grouped fits can mix shifted and unshifted predictors", code = {
  i <- seq_len(length.out = 180L)
  grp <- rep(x = 1:60, each = 3L)
  w <- rep(x = c(1, 0, 3, 0.5, 1), length.out = length(x = i))
  a <- ifelse(test = i <= 90L, yes = 1e4, no = 0) + i
  b <- 2e4 + 30 * sin(x = i)
  off <- i %% 7L
  y <- off + cos(x = i / 2)
  x <- cbind(1, a, b, cos(x = i) - 100)
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres.fit(x = x, y = y, weights = w, offset = off, grp = grp,
                           width = 8L, min_obs = 24L, do_downdates = rolling,
                           do_compute = c("vcov", "rank", "1_step_forecasts", "sigmas"))
    for (end in c(24L, 27L, 90L, 93L, 114L, 177L)) {
      rows <- (if (rolling) end - 23L else 1L):end
      ref <- stats::lm.wfit(x = x[rows, ], y = y[rows], w = w[rows], offset = off[rows])
      expect_identical(object = ref$rank, expected = 4L)
      expect_identical(object = fit$rank[end], expected = ref$rank)
      variance <- sum(w[rows] * ref$residuals^2) / ref$df.residual
      cov <- variance * chol2inv(x = ref$qr$qr, size = 4L)
      # Scale each entry by its standard errors so that large intercept
      # variances cannot hide errors in the slope covariances.
      scale <- sqrt(x = diag(x = cov))
      expect_lt(object = max(abs(x = (fit$vcov[, , end] - cov) / outer(X = scale, Y = scale))),
                expected = 1e-8)
      expect_lt(object = max(abs(x = (fit$coefs[end, ] - ref$coefficients) / scale)),
                expected = 1e-8)
      next_rows <- end + 1:3
      expected <- drop(x = x[next_rows, ] %*% ref$coefficients) + off[next_rows]
      expect_equal(object = unname(obj = fit$one_step_forecasts[next_rows]), expected = expected,
                   tolerance = 1e-8)
    }
  }
})

test_that(desc = "centering preserves rank decisions on original timestamps", code = {
  i <- seq_len(length.out = 64L)
  x <- cbind(1, 1735689600 + 60 * i)
  y <- sin(x = i)
  fit <- roll_regres.fit(x = x, y = y, width = 8L, do_compute = "rank")
  for (end in c(8L, 9L, 64L)) {
    rows <- (end - 7L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows])
    expect_identical(object = ref$rank, expected = 1L)
    expect_identical(object = fit$rank[end], expected = ref$rank)
    expect_true(object = is.na(x = fit$coefs[end, 2L]))
  }
})

test_that(desc = "a centered predictor can lose and recover rank within one fit", code = {
  # Only the middle window falls below lm's original-scale rank cutoff.
  spread <- rep(x = c(8, 0.5, 8), each = 8L)
  x <- cbind(1, 1e7 + spread * rep(x = c(-1, 1), times = 12L))
  y <- cos(x = seq_len(length.out = 24L))
  fit <- roll_regres.fit(x = x, y = y, width = 8L, do_compute = "rank")
  reference <- vapply(X = 8:24, FUN = function(end) {
    rows <- (end - 7L):end
    stats::lm.fit(x = x[rows, ], y = y[rows])$rank
  }, FUN.VALUE = integer(length = 1L))
  expect_identical(object = reference[c(1L, 9L, 17L)], expected = c(2L, 1L, 2L))
  expect_identical(object = fit$rank[8:24], expected = reference)
  expect_identical(object = is.na(x = fit$coefs[8:24, 2L]), expected = reference == 1L)
})

test_that(desc = "offset rounding in R-squared preserves the centered fit", code = {
  i <- seq_len(length.out = 300L)
  x <- cbind(1, 1735689600 + 60 * i)
  off <- rep(x = 1e4, times = 300L)
  y <- off + rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  outputs <- c("vcov", "1_step_forecasts")
  basic <- roll_regres.fit(x = x, y = y, width = 20L, offset = off, do_compute = outputs)
  fit <- roll_regres.fit(x = x, y = y, width = 20L, offset = off,
                         do_compute = c(outputs, "r.squareds"))
  expect_identical(object = basic$coefs, expected = fit$coefs)
  expect_identical(object = basic$vcov, expected = fit$vcov)
  expect_identical(object = basic$one_step_forecasts, expected = fit$one_step_forecasts)
  for (end in c(20L, 21L, 300L)) {
    rows <- (end - 19L):end
    ref <- stats::lm(formula = y[rows] ~ i[rows], offset = off[rows])
    expect_equal(object = fit$r.squareds[end], expected = summary(object = ref)$r.squared,
                 tolerance = 1e-10)
  }
})

test_that(desc = "tiny residuals use the centered design for variance", code = {
  i <- seq_len(length.out = 60L)
  time <- 1735689600 + 60 * i
  # In each complete four-row block the noise is orthogonal to both
  # regressors. All inputs are exactly representable in double precision.
  noise <- 2^-30 * rep(x = c(1, -1, -1, 1), times = 15L)
  fit <- roll_regres.fit(x = cbind(1, time), y = i + noise, width = 20L,
                         do_compute = c("sigmas", "vcov"))
  ends <- seq.int(from = 20L, to = 60L, by = 4L)
  variance <- 20 / 18 * 2^-60
  expect_lt(object = max(abs(x = fit$sigmas[ends] / sqrt(x = variance) - 1)),
            expected = 1e-4)
  expect_lt(object = max(abs(x = fit$vcov[2L, 2L, ends] / (variance / (665 * 3600)) - 1)),
            expected = 2e-4)
})

test_that(desc = "an extreme level shift can use the original forecast coordinates", code = {
  i <- seq_len(length.out = 21L)
  time <- 1e307 + 1e304 * i
  time[21L] <- -1.75e308
  y <- rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = cbind(1, time), y = y, width = 20L,
                         do_compute = "1_step_forecasts")
  # The last timestamp minus the old origin overflows, but its product
  # with the slope on the original scale is finite.
  ref <- stats::lm.fit(x = cbind(1, time[1:20] / 1e307), y = y[1:20])
  expected <- sum(ref$coefficients * c(1, time[21L] / 1e307))
  expect_equal(object = fit$one_step_forecasts[21L], expected = expected, tolerance = 1e-10)
})

test_that(desc = "a short full-rank window retains timestamp precision", code = {
  i <- seq_len(length.out = 96L)
  time <- 1735689600 + 60 * i
  y <- rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = cbind(1, time), y = y, width = 12L,
                         do_compute = c("rank", "1_step_forecasts"))
  ends <- 12:95
  # Centered sum of squares is 143 for twelve consecutive minutes.
  slopes <- 1.5 * c(-5, 1, -1, 5)[1L + ends %% 4L] / 143
  expect_true(object = all(fit$rank[ends] == 2L))
  expect_lt(object = max(abs(x = fit$one_step_forecasts[ends + 1L] -
                         (1.25 + 6.5 * slopes))), expected = 1e-10)
})

test_that(desc = "weighted timestamp fits retain a small original intercept", code = {
  i <- seq_len(length.out = 320L)
  time <- 1735689600 + 60 * i
  w <- rep(x = c(1, 2, 4, 8), times = 80L)
  # The weighted noise has zero sum and zero time cross product in each
  # block. Its values and those of the trend are binary fractions.
  noise <- 2^-20 * rep(x = c(1, -1, -1, 1), times = 80L) / w
  fit <- roll_regres.fit(x = cbind(1, time), y = 0.125 + time / 64 + noise,
                         weights = w, width = 256L, do_compute = "sigmas")
  ends <- seq.int(from = 256L, to = 320L, by = 4L)
  expect_lt(object = max(abs(x = fit$coefs[ends, 1L] - 0.125)), expected = 1e-6)
  sigma <- sqrt(x = sum(w[1:256] * noise[1:256]^2) / 254)
  expect_lt(object = max(abs(x = fit$sigmas[ends] / sigma - 1)), expected = 1e-5)
})

test_that(desc = "updates keep the response level out of timestamp slopes", code = {
  i <- seq_len(length.out = 300L)
  time <- 1735689600 + 60 * i
  level <- 108752
  y <- level + rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = cbind(1, time), y = y, width = 20L,
                         do_compute = c("sigmas", "1_step_forecasts"))
  ends <- 20:299
  slopes <- 2.5 * c(-5, 1, -1, 5)[1L + ends %% 4L] / (665 * 60)
  intercept <- level + 1.25 - (time[ends] - 570) * slopes
  expect_lt(object = max(abs(x = fit$coefs[ends, 1L] - intercept)), expected = 1e-5)
  expect_lt(object = max(abs(x = fit$coefs[ends, 2L] - slopes)), expected = 1e-14)
  expect_lt(object = max(abs(x = fit$one_step_forecasts[ends + 1L] -
                         (level + 1.25 + 630 * slopes))), expected = 1e-9)
})

test_that(desc = "a constant adjusted response has undefined centered R-squared", code = {
  i <- seq_len(length.out = 40L)
  off <- rep(x = 1e5, times = 40L)
  fit <- roll_regres.fit(x = cbind(1, 1735689600 + 60 * i), y = off + 1,
                         offset = off, width = 20L, do_compute = "r.squareds")
  expect_true(object = all(is.na(x = fit$r.squareds[20:40])))
})

test_that(desc = "a later outlier cannot remove variation from an earlier window", code = {
  # A distant origin can erase differences completely or damage the
  # first slope even when the shifted matrix still has full rank.
  for (last in c(1e5, 1e18)) {
    x <- c(0.1, 0.2, 0.3, 0.4, last)
    y <- c(2, 1, 2, 0, 3)
    fit <- roll_regres.fit(x = cbind(1, x), y = y, width = 4L, do_compute = "rank")
    expect_identical(object = fit$rank[4L], expected = 2L)
    expect_equal(object = unname(obj = fit$coefs[4L, ]), expected = c(2.5, -5),
                 tolerance = 1e-12)
  }
})

test_that(desc = "zero-weight rows do not determine the origin", code = {
  i <- seq_len(length.out = 60L)
  x <- cbind(1, 1735689600 + 60 * i)
  y <- rep(x = c(2, 1, 2, 0), times = 15L)
  w <- as.numeric(x = i != 10L)
  fit <- function(x) {
    roll_regres.fit(x = x, y = y, width = 20L, weights = w, do_compute = "vcov")
  }
  ref <- fit(x = x)
  x[10L, 2L] <- -1e20
  actual <- fit(x = x)
  expect_identical(object = actual$coefs, expected = ref$coefs)
  expect_identical(object = actual$vcov, expected = ref$vcov)
})
