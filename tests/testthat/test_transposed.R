test_that(desc = "each QR specialization matches fresh fits at every endpoint", code = {
  set.seed(seed = 192)
  x <- matrix(data = rnorm(n = 64L * 21L), nrow = 64L)
  x[, 1L] <- 1
  y <- rnorm(n = 64L)
  weights <- rep(x = c(0, 0.25, 1, 2, 4), length.out = 64L)
  outputs <- c("vcov", "rank", "df.residual", "sigmas", "r.squareds", "1_step_forecasts")

  check_design <- function(p, w, downdates) {
    design <- x[, seq_len(length.out = p), drop = FALSE]
    fit <- roll_regres.fit(x = design, y = y, weights = w, width = 48L,
                           do_downdates = downdates, do_compute = outputs)
    basic <- roll_regres.fit(x = design, y = y, weights = w, width = 48L,
                             do_downdates = downdates)
    label <- paste("columns", p, "weighted", !is.null(w), "downdates", downdates)
    expect_equal(object = basic$coefs, expected = fit$coefs, info = label,
                 tolerance = 1e-11)

    check_window <- function(end) {
      rows <- if (downdates) (end - 47L):end else seq_len(length.out = end)
      window <- design[rows, , drop = FALSE]
      ref <- if (is.null(w)) {
        stats::lm.fit(x = window, y = y[rows])
      } else {
        stats::lm.wfit(x = window, y = y[rows], w = w[rows])
      }
      ww <- if (is.null(w)) rep(x = 1, times = length(x = rows)) else w[rows]
      rss <- sum(ww * ref$residuals^2)
      variance <- rss / ref$df.residual
      centered <- y[rows] - weighted.mean(x = y[rows], w = ww)
      r2 <- 1 - rss / sum(ww * centered^2)
      covariance <- chol2inv(x = ref$qr$qr, size = p) * variance
      expected <- list(rank = p, df = ref$df.residual,
                       coefs = unname(obj = ref$coefficients),
                       vcov = drop(x = covariance), sigma = sqrt(x = variance), r2 = r2)
      actual <- list(rank = fit$rank[end], df = fit$df.residual[end],
                     coefs = fit$coefs[end, ], vcov = fit$vcov[, , end],
                     sigma = fit$sigmas[end], r2 = fit$r.squareds[end])
      if (end < nrow(x = design)) {
        expected$forecast <- sum(design[end + 1L, ] * ref$coefficients)
        actual$forecast <- fit$one_step_forecasts[end + 1L]
      }
      info <- paste(label, "endpoint", end)
      expect_identical(object = ref$rank, expected = p, info = info)
      expect_equal(object = actual, expected = expected, tolerance = 1e-11, info = info)
    }
    check_window(end = 48L)
    for (end in 49:64)
      check_window(end = end)
  }

  # Widths 1 through 6 have fixed-size loops. Larger designs use runtime bounds.
  for (p in c(1:7, 21L))
    for (w in list(NULL, weights))
      for (downdates in c(TRUE, FALSE))
        check_design(p = p, w = w, downdates = downdates)
})

test_that(desc = "removing a unit-leverage row loses rank and the next fit recovers", code = {
  x <- matrix(data = c(1, 0, 0, 0, 0, 1), ncol = 1L)
  y <- c(3, 1, 2, 3, 4, 7)
  fit <- roll_regres.fit(x = x, y = y, width = 4L, do_compute = c("rank", "vcov"))
  expect_identical(object = fit$rank[4:6], expected = c(1L, 0L, 1L))
  expect_equal(object = fit$coefs[4:6, 1L], expected = c(3, NA, 7))
  expect_equal(object = fit$vcov[1L, 1L, 4:6], expected = c(14 / 3, NA, 29 / 3))
})

test_that(desc = "a shrinking column loses rank when its last nonzero row leaves", code = {
  i <- seq_len(length.out = 56L)
  x <- cbind(1, ifelse(test = i < 31L, yes = 0.5^i, no = 0))
  off <- i %% 7L
  y <- off + cos(x = i)
  for (offset in list(NULL, off)) {
    fit <- roll_regres.fit(x = x, y = y, width = 16L, offset = offset,
                           do_compute = c("rank", "vcov"))
    for (end in c(16L, 30L, 45L, 46L, 56L)) {
      rows <- (end - 15L):end
      ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = offset[rows])
      expect_identical(object = fit$rank[end], expected = ref$rank)
      expect_equal(object = fit$coefs[end, ], expected = unname(obj = ref$coefficients),
                   tolerance = 1e-10)
      if (ref$rank == 1L)
        expect_true(object = all(is.na(x = fit$vcov[, 2L, end])))
    }
  }
})

test_that(desc = "opposing products cancel as in a fresh fit", code = {
  # The first transformed response is zero. Fusing one subtraction can
  # leave a rounding error that division by the small diagonal magnifies.
  x <- rbind(c(1e-16, 1.1, -1.1), c(0, 1, 0), c(0, 0, 1),
             matrix(data = 0, nrow = 3L, ncol = 3L))
  y <- c(0, 10, 10, 1, 2, 3)
  ref <- stats::lm.fit(x = x, y = y)
  fit <- roll_regres.fit(x = x, y = y, width = 6L)
  expect_identical(object = ref$rank, expected = 3L)
  expect_equal(object = fit$coefs[6L, ], expected = unname(obj = ref$coefficients),
               tolerance = 1e-12)
})

test_that(desc = "rotations handle predictors whose squares underflow or overflow", code = {
  # The first update pairs equal magnitudes. Later updates include a zero.
  # At 1e-160 the square is nonzero but has only a few significant digits.
  values <- c(1, 0, 0, 0, -1, 2, -3, 0, 4)
  y <- c(2, 1, -3, 4, 5, 1, -2, 3, 7)
  for (scale in c(1e-200, 1e-160, 1, 1e200)) {
    x <- matrix(data = scale * values, ncol = 1L)
    fit <- roll_regres.fit(x = x, y = y, width = 4L, do_downdates = FALSE)
    for (end in 4:9) {
      rows <- seq_len(length.out = end)
      ref <- stats::lm.fit(x = x[rows, , drop = FALSE], y = y[rows])
      expect_identical(object = ref$rank, expected = 1L)
      # Compare on the original predictor scale so tiny coefficients count.
      expect_equal(object = scale * fit$coefs[end, 1L],
                   expected = scale * unname(obj = ref$coefficients),
                   tolerance = 1e-13, info = paste("scale", scale, "endpoint", end))
    }
  }
})

test_that(desc = "a large response mean cannot hide a change in the slope", code = {
  i <- seq_len(length.out = 15L)
  dat <- data.frame(x = sin(x = i), y = 1e12 + 0.001 * cos(x = 2 * i))
  for (w in list(NULL, i^2 / 3)) {
    for (rolling in c(TRUE, FALSE)) {
      basic <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 7L,
                           do_downdates = rolling)
      with_sigma <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 7L,
                                do_downdates = rolling, do_compute = "sigmas")
      label <- paste("weighted", !is.null(w), "rolling", rolling)
      expect_identical(object = coef(object = basic), expected = coef(object = with_sigma),
                       info = label)
      for (end in 7:15) {
        rows <- if (rolling) (end - 6L):end else seq_len(length.out = end)
        ref <- stats::lm(formula = y ~ x, data = dat[rows, ], weights = w[rows])
        # A joint relative tolerance would be dominated by the 1e12 intercept.
        expect_equal(object = coef(object = basic)[end, "x"],
                     expected = unname(obj = coef(object = ref)["x"]),
                     tolerance = 1e-11, info = paste(label, "endpoint", end))
      }
    }
  }
})

test_that(desc = "slope recovery works when squared norms underflow or overflow", code = {
  i <- seq_len(length.out = 15L)
  for (scale in c(1e-185, 1e180)) {
    dat <- data.frame(x = (scale * 1e-3) * sin(x = i),
                      y = scale * (1e12 + 0.001 * cos(x = 2 * i)))
    fit <- roll_regres(formula = y ~ x, data = dat, width = 7L)
    for (end in 7:15) {
      ref <- stats::lm(formula = y ~ x, data = dat[(end - 6L):end, ])
      expect_identical(object = ref$rank, expected = 2L)
      expect_equal(object = coef(object = fit)[end, "x"],
                   expected = unname(obj = coef(object = ref)["x"]),
                   tolerance = 1e-11, info = paste("scale", scale, "endpoint", end))
    }
  }
})

test_that(desc = "nearly exact fits retain their slope and residual scale", code = {
  n <- 104L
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

test_that(desc = "an uncentered time index does not accumulate large slope errors", code = {
  # Start far from zero to expose the drift in issue #29 in 1,000 updates.
  i <- seq_len(length.out = 1009L)
  x <- cbind(1, 500000 + i)
  y <- rep(x = c(2, 1, 2, 0), length.out = length(x = i))
  basic <- roll_regres.fit(x = x, y = y, width = 8L)
  fit <- roll_regres.fit(x = x, y = y, width = 8L,
                         do_compute = c("rank", "1_step_forecasts"))

  # Centered time has sum of squares 42. The centered cross product
  # depends only on the phase of y. The next time is 4.5 above the mean.
  ends <- 8:1008
  slopes <- c(-5, 1, -1, 5)[1L + ends %% 4L] / 42
  forecasts <- 5 / 4 + 4.5 * slopes
  ref <- vapply(X = ends, FUN = function(end) {
    rows <- (end - 7L):end
    window <- stats::lm.fit(x = x[rows, ], y = y[rows])
    stopifnot(window$rank == 2L)
    window$coefficients[2L]
  }, FUN.VALUE = 0)
  expect_lt(object = max(abs(x = ref - slopes)), expected = 1e-9)
  expect_true(object = all(fit$rank[ends] == 2L))

  # Keep the large intercept out of the tolerance. Allow for accumulated
  # rounding and fused operations after the initial factorization.
  check <- function(idx, tolerance) {
    rows <- ends[idx]
    expect_lt(object = max(abs(x = basic$coefs[rows, 2L] - slopes[idx])),
              expected = tolerance)
    expect_lt(object = max(abs(x = fit$coefs[rows, 2L] - slopes[idx])),
              expected = tolerance)
    expect_lt(object = max(abs(x = fit$one_step_forecasts[rows + 1L] - forecasts[idx])),
              expected = 5 * tolerance)
  }
  check(idx = 1L, tolerance = 1e-9)
  check(idx = 2L:length(x = ends), tolerance = 1e-6)
})
