test_that(desc = "pointwise intervals agree with fresh weighted lm contrasts", code = {
  set.seed(seed = 639)
  d <- data.frame(x = rnorm(n = 25L), z = rnorm(n = 25L), y = rnorm(n = 25L),
                  w = rep(x = 0:4, times = 5L))
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres(formula = y ~ x + z, data = d, width = 10L, weights = w,
                       do_downdates = rolling, do_compute = "sigmas")
    a <- confint(object = fit, parm = "x", level = 0.9, simultaneous = FALSE)
    b <- confint(object = fit, contrast = c(z = -2, x = 1), level = 0.9,
                 simultaneous = FALSE)
    for (i in 10:25) {
      rows <- if (rolling) (i - 9L):i else 1:i
      ref <- stats::lm(formula = y ~ x + z, data = d[rows, ], weights = w)
      expect_equal(object = unname(obj = a[i - 9L, ]),
                   expected = unname(obj = confint(object = ref, parm = "x", level = 0.9)[1, ]))
      v <- c(0, 1, -2)
      target <- sum(v * coef(object = ref))
      se <- sqrt(x = sum(v * (vcov(object = ref) %*% v)))
      expect_equal(object = unname(obj = b[i - 9L, ]),
                   expected = target + se * stats::qt(p = c(0.05, 0.95), df = ref$df.residual))
    }
  }
})

test_that(desc = "joint critical values use the same noise in overlapping weighted fits", code = {
  x <- cbind(one = 1, trend = 1:15)
  w <- rep(x = c(1, 0, 3), times = 5L)
  a <- c(1, -2)
  ids <- c(8L, 10L, 15L)
  set.seed(seed = 298)
  noise <- matrix(data = rnorm(n = 15L * 99L), nrow = 15L)
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres.fit(x = x, y = sin(x = 1:15), width = 8L, weights = w,
                           do_downdates = rolling, do_compute = "sigmas")
    # Refit all simulated responses independently of the QR code in confint.
    num <- student <- matrix(data = 0, nrow = 3L, ncol = 99L)
    for (j in 1:3) {
      idx <- if (rolling) (ids[j] - 7L):ids[j] else 1:ids[j]
      idx <- idx[w[idx] > 0]
      z <- x[idx, ] * sqrt(x = w[idx])
      ref <- stats::lm.fit(x = z, y = noise[idx, ])
      sd <- sqrt(x = sum(a * (solve(a = crossprod(x = z)) %*% a)))
      num[j, ] <- abs(x = drop(x = a %*% ref$coefficients)) / sd
      student[j, ] <- num[j, ] / sqrt(x = colSums(x = ref$residuals^2) / ref$df.residual)
    }
    for (known in c(FALSE, TRUE)) {
      set.seed(seed = 298)
      ci <- confint(object = fit, contrast = a, windows = ids, level = 0.9,
                    sigma = if (known) 2 else NULL, simultaneous = TRUE, nsim = 99L)
      maxima <- apply(X = if (known) num else student, MARGIN = 2L, FUN = max)
      expect_equal(object = attr(x = ci, which = "critical"),
                   expected = rep(x = sort(x = maxima)[90L], times = 3L), tolerance = 1e-11)
      expect_identical(object = rownames(x = ci), expected = as.character(x = ids))
    }
  }
})

test_that(desc = "group IDs select the same contrast and single-window interval", code = {
  g <- rep(x = c(1L, 2L, 3L, 5L, 6L, 7L), each = 4L)
  d <- data.frame(x = 1:24, y = sin(x = 1:24))
  fit <- roll_regres(formula = y ~ x, data = d, width = 2L, grp = g,
                     do_compute = "sigmas")
  one <- confint(object = fit, parm = "x", windows = 6L, simultaneous = TRUE)
  ref <- stats::lm(formula = y ~ x, data = d[g %in% 5:6, ])
  expect_equal(object = as.numeric(x = one),
               expected = as.numeric(x = confint(object = ref, parm = "x")))
  set.seed(seed = 290)
  a <- confint(object = fit, parm = 2L, windows = c(3, 5, 6),
               simultaneous = TRUE, nsim = 99L)
  set.seed(seed = 290)
  b <- confint(object = fit, contrast = c(x = 1), windows = c(3, 5, 6),
               simultaneous = TRUE, nsim = 99L)
  expect_identical(object = a, expected = b)
  expect_error(object = confint(object = fit, parm = "bad"), regexp = "Unknown")
  expect_error(object = confint(object = fit, contrast = c(bad = 1)), regexp = "known")
  expect_error(object = confint(object = fit, parm = "x", contrast = c(x = 1)))
  expect_error(object = confint(object = fit, contrast = c(0, 0)))
  expect_error(object = confint(object = fit, parm = "x", windows = 4))
  expect_error(object = confint(object = fit, parm = "x", level = 1))
  expect_error(object = confint(object = fit, parm = "x", simultaneous = TRUE,
                                nsim = 9L), regexp = "nsim")
})

test_that(desc = "known sigma works without residual degrees of freedom", code = {
  fit <- roll_regres.fit(x = matrix(data = 1, nrow = 6L), y = 1:6,
                         width = 2L, weights = rep(x = 0:1, times = 3L))
  expect_error(object = confint(object = fit, parm = 1L), regexp = "sigmas")
  ci <- confint(object = fit, parm = 1L, sigma = 2)
  expect_equal(object = as.numeric(x = ci[1, ]), expected = 2 + 2 * qnorm(p = c(.025, .975)))
})

test_that(desc = "repeated column names require positional selection", code = {
  x <- cbind(a = 1:18, a = sin(x = 1:18), b = 1)
  fit <- roll_regres.fit(x = x, y = cos(x = 1:18), width = 8L, do_compute = "sigmas")
  expect_error(object = confint(object = fit, parm = "a"), regexp = "Ambiguous")
  expect_error(object = confint(object = fit, contrast = c(a = 1)), regexp = "Ambiguous")
  expect_identical(object = confint(object = fit, parm = 2L),
                   expected = confint(object = fit, contrast = c(0, 1, 0)))
  expect_identical(object = confint(object = fit, parm = "b"),
                   expected = confint(object = fit, contrast = c(b = 1)))
})

test_that(desc = "the default band uses 49999 draws only for multiple endpoints", code = {
  fit <- roll_regres.fit(x = cbind(one = 1, trend = 1:8), y = sin(x = 1:8),
                         width = 6L, do_compute = "sigmas")
  set.seed(seed = 812)
  default <- confint(object = fit, parm = "trend", simultaneous = TRUE)
  set.seed(seed = 812)
  explicit <- confint(object = fit, parm = "trend", simultaneous = TRUE,
                      nsim = 49999L)
  expect_identical(object = default, expected = explicit)

  before <- .Random.seed
  point <- confint(object = fit, parm = "trend")
  single <- confint(object = fit, parm = "trend", windows = 8L, simultaneous = TRUE)
  expect_identical(object = .Random.seed, expected = before)
  expect_equal(object = single[1L, ], expected = point[3L, ])
})
