test_that(desc = "offsets retain fresh QR accuracy for nearly collinear columns", code = {
  i <- seq_len(length.out = 96L)
  a <- sin(x = i)
  delta <- 1e-5 * cos(x = 2 * i)
  x <- cbind(1, a, a + delta)
  off <- cos(x = i)
  y <- off + 2 * a + delta + 1e-5 * sin(x = 3 * i)
  fit <- roll_regres.fit(x = x, y = y, width = 48L, offset = off)
  adjusted <- roll_regres.fit(x = x, y = y - off, width = 48L)
  expect_identical(object = fit$coefs, expected = adjusted$coefs)
  errors <- vapply(X = 48:96, FUN = function(end) {
    rows <- (end - 47L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
    stopifnot(ref$rank == 3L)
    max(abs(x = fit$coefs[end, ] - ref$coefficients))
  }, FUN.VALUE = numeric(length = 1L))
  expect_lt(object = errors[1L], expected = 1e-12)
  expect_lt(object = max(errors[-1L]), expected = 1e-12)
})

test_that(desc = "offset fits protect small slopes for nearly constant responses", code = {
  i <- seq_len(length.out = 128L)
  x <- cbind(1, sin(x = i))
  off <- i %% 7L
  y <- 1e12 + off + 0.001 * sin(x = i) + 0.001 * cos(x = i)
  fit <- roll_regres.fit(x = x, y = y, width = 16L, offset = off)
  rows <- 57:72
  ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
  expect_equal(object = fit$coefs[72L, 2L], expected = unname(obj = ref$coefficients[2L]),
               tolerance = 1e-11)
})

test_that(desc = "an almost exact offset fit preserves a small intercept", code = {
  i <- seq_len(length.out = 64L)
  x <- cbind(1, rep(x = c(-1, 1), length.out = length(x = i)))
  off <- i %% 7L
  y <- off + 0.1 + 1e6 * x[, 2L] + 0.001 * cos(x = i)
  basic <- roll_regres.fit(x = x, y = y, width = 16L, offset = off)
  # A relative comparison of both coefficients would hide intercept error.
  adjusted <- roll_regres.fit(x = x, y = y - off, width = 16L)
  expect_identical(object = basic$coefs, expected = adjusted$coefs)
  errors <- vapply(X = 17:64, FUN = function(end) {
    rows <- (end - 15L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
    abs(x = basic$coefs[end, 1L] - ref$coefficients[1L])
  }, FUN.VALUE = 0)
  expect_lt(object = max(errors), expected = 1e-11)
})

test_that(desc = "an intercept alone has zero R-squared with a large offset", code = {
  i <- seq_len(length.out = 12L)
  off <- rep(x = 1000, times = 12L)
  fit <- roll_regres.fit(x = matrix(data = 1, nrow = 12L, ncol = 1L),
                         y = off + sin(x = i), width = 8L, offset = off,
                         do_compute = "r.squareds")
  expect_equal(object = fit$r.squareds[8:12], expected = rep(x = 0, times = 5L))
})

test_that(desc = "offset and preadjusted responses use the same QR updates for a time trend", code = {
  i <- seq_len(length.out = 5256L)
  x <- cbind(1, 1e5 + i)
  off <- i %% 7L
  y <- off + rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  fit <- roll_regres.fit(x = x, y = y, width = 256L, offset = off)
  adjusted <- roll_regres.fit(x = x, y = y - off, width = 256L)
  # This comparison includes windows after the first periodic refresh.
  expect_identical(object = fit$coefs, expected = adjusted$coefs)

  # Check the slope separately so the large intercept cannot hide drift.
  for (end in c(256L, 257L, 5256L)) {
    rows <- (end - 255L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
    expect_identical(object = ref$rank, expected = 2L)
    expect_lt(object = abs(x = fit$coefs[end, 2L] - ref$coefficients[2L]), expected = 1e-9)
  }
})

test_that(desc = "short windows limit drift for large time indices", code = {
  for (time in list(16000 + seq_len(length.out = 5008L),
                    33000 - seq_len(length.out = 11000L))) {
    i <- seq_along(along.with = time)
    off <- i %% 7L
    y <- off + rep(x = c(2, 1, 2, 0), length.out = length(x = i))
    fit <- roll_regres.fit(x = cbind(1, time), y = y, width = 8L, offset = off)

    adjusted <- roll_regres.fit(x = cbind(1, time), y = y - off, width = 8L)
    expect_identical(object = fit$coefs, expected = adjusted$coefs)

    # Centered time has sum of squares 42. Reversing the time direction
    # changes the sign of the time-response cross product.
    ends <- 8:length(x = i)
    direction <- time[2L] - time[1L]
    slopes <- direction * c(-5, 1, -1, 5)[1L + ends %% 4L] / 42
    expect_lt(object = max(abs(x = fit$coefs[ends, 2L] - slopes)), expected = 1e-9)
  }
})

test_that(desc = "a modest offset preserves the updated fit with R-squared", code = {
  i <- seq_len(length.out = 384L)
  x <- cbind(1, sin(x = i), cos(x = i), sin(x = i / 3))
  off <- rep(x = 1, times = 384L)
  y <- 100 + off + sin(x = i) + cos(x = 2 * i)
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres.fit(x = x, y = y, width = 64L, offset = off,
                           do_downdates = rolling, do_compute = "r.squareds")
    adjusted <- roll_regres.fit(x = x, y = y - off, width = 64L,
                                do_downdates = rolling, do_compute = "r.squareds")
    expect_identical(object = fit$coefs, expected = adjusted$coefs)
    for (end in c(64L, 65L, 384L)) {
      rows <- (if (rolling) end - 63L else 1L):end
      ref <- stats::lm(formula = y[rows] ~ x[rows, -1L], offset = off[rows])
      expect_equal(object = fit$r.squareds[end], expected = summary(object = ref)$r.squared,
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "rolling fits recover after nearly dependent slopes separate", code = {
  i <- seq_len(length.out = 96L)
  a <- sin(x = i)
  delta <- ifelse(test = i <= 56, yes = 1e-5, no = 1e-2) * cos(x = 2 * i)
  x <- cbind(1, a, a + delta)
  off <- cos(x = i)
  y <- off + 2 * a + delta + 1e-5 * sin(x = 3 * i)
  fit <- roll_regres.fit(x = x, y = y, width = 48L, offset = off)
  adjusted <- roll_regres.fit(x = x, y = y - off, width = 48L)
  expect_identical(object = fit$coefs, expected = adjusted$coefs)
  for (end in c(48L, 56L, 57L, 96L)) {
    rows <- (end - 47L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
    expect_identical(object = ref$rank, expected = 3L)
    expect_lt(object = max(abs(x = fit$coefs[end, ] - ref$coefficients)), expected = 1e-10)
  }
})
