test_that(desc = "rolling QR handles narrow and wide weighted designs", code = {
  set.seed(seed = 192)
  x <- matrix(data = rnorm(n = 64L * 21L), nrow = 64L)
  x[, 1L] <- 1
  y <- rnorm(n = 64L)
  w <- rep(x = c(0, 0.25, 1, 2, 4), length.out = 64L)
  for (p in c(4L, 6L, 7L, 21L)) {
    design <- x[, seq_len(length.out = p)]
    fit <- roll_regres.fit(x = design, y = y, weights = w, width = 48L,
                           do_compute = c("vcov", "rank"))
    for (end in 48:64) {
      rows <- (end - 47L):end
      ref <- stats::lm.wfit(x = design[rows, ], y = y[rows], w = w[rows])
      variance <- sum(w[rows] * ref$residuals^2) / ref$df.residual
      expect_identical(object = ref$rank, expected = p)
      expect_identical(object = fit$rank[end], expected = p)
      expect_equal(object = fit$coefs[end, ], expected = unname(obj = ref$coefficients),
                   tolerance = 1e-11)
      expect_equal(object = fit$vcov[, , end],
                   expected = chol2inv(x = ref$qr$qr, size = p) * variance,
                   tolerance = 1e-11)
    }
  }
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
