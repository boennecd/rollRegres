expect_weighted_window <- function(fit, row, reference) {
  info <- suppressWarnings(expr = summary(object = reference))
  se <- coef(object = reference)
  se[!is.na(x = se)] <- info$coefficients[, "Std. Error"]

  expect_equal(object = coef(object = fit)[row, ], expected = coef(object = reference),
               tolerance = 1e-11)
  expect_equal(object = vcov(object = fit)[, , row], expected = vcov(object = info),
               tolerance = 1e-11)
  expect_equal(object = vcov(object = fit, se = TRUE)[row, ], expected = se,
               tolerance = 1e-11)
  expect_equal(object = unname(obj = fit$sigmas[row])^2, expected = info$sigma^2,
               tolerance = 1e-11)
  if (!is.null(fit$r.squareds))
    expect_equal(object = unname(obj = fit$r.squareds[row]), expected = info$r.squared,
                 tolerance = 1e-11)
}

test_that(desc = "weighted rolling and expanding fits match lm", code = {
  i <- seq_len(length.out = 15L)
  dat <- data.frame(x = 2 + sin(x = i), z = i / 10, y = 2 + i + cos(x = i),
                    w = rep(x = c(2, 0, 0.25, 4, 1), length.out = length(x = i)))
  width <- 8L
  outputs <- c("sigmas", "r.squareds", "1_step_forecasts", "vcov")

  for (formula in list(y ~ x + z, y ~ 0 + x + z)) {
    design <- model.matrix(object = formula, data = dat)
    for (rolling in c(TRUE, FALSE)) {
      fit <- roll_regres(formula = formula, data = dat, weights = w, width = width,
                         do_downdates = rolling, do_compute = outputs)
      basic <- roll_regres(formula = formula, data = dat, weights = w, width = width,
                           do_downdates = rolling)
      expect_equal(object = coef(object = basic), expected = coef(object = fit), tolerance = 1e-11)
      matrix_fit <- roll_regres.fit(x = design, y = dat$y, weights = dat$w,
                                   width = width, do_downdates = rolling,
                                   do_compute = outputs)
      expect_equal(object = fit[names(fit)], expected = matrix_fit[names(matrix_fit)])
      for (end in width:nrow(x = dat)) {
        start <- if (rolling) end - width + 1L else 1L
        reference <- lm(formula = formula, data = dat[start:end, ], weights = w)
        expect_weighted_window(fit = fit, row = end, reference = reference)
        if (end < nrow(x = dat)) {
          expected <- predict(object = reference, newdata = dat[end + 1L, , drop = FALSE])
          expect_equal(object = fit$one_step_forecasts[end + 1L], expected = expected,
                       tolerance = 1e-11)
        }
      }
    }
  }
})

test_that(desc = "weighted grouped fits follow windows across gaps", code = {
  grp <- rep(x = c(1L, 2L, 3L, 5L, 6L, 7L), each = 3L)
  i <- seq_along(along.with = grp)
  dat <- data.frame(x = 2 + sin(x = i), y = i + cos(x = i),
                    w = rep(x = c(1, 0, 3), times = 6L))
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 2L,
                     grp = grp, min_obs = 6L,
                     do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))

  for (g in c(1L, 5L))
    expect_true(object = all(is.na(x = coef(object = fit)[grp == g, ])))
  for (g in c(2L, 3L, 6L, 7L)) {
    reference <- lm(formula = y ~ x, data = dat[grp %in% c(g - 1L, g), ], weights = w)
    rows <- which(x = grp == g)
    for (row in rows)
      expect_weighted_window(fit = fit, row = row, reference = reference)
    if (g < max(grp)) {
      next_rows <- grp == min(grp[grp > g])
      expected <- predict(object = reference, newdata = dat[next_rows, ])
      expect_equal(object = fit$one_step_forecasts[next_rows], expected = expected,
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "weighted formula fits include offsets", code = {
  dat <- data.frame(y = c(1, 3, 7, 5, 4, 8), x = c(0, 1, 2, 4, 3, 5),
                    off = c(2, 1, 3, 5, 4, 6), w = seq_len(length.out = 6L))
  formula <- y ~ x + offset(off)
  fit <- roll_regres(formula = formula, data = dat, weights = w, width = 4L,
                     do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))
  for (end in 4:6) {
    reference <- lm(formula = formula, data = dat[(end - 3L):end, ], weights = w)
    expect_weighted_window(fit = fit, row = end, reference = reference)
    if (end < 6L) {
      expected <- predict(object = reference, newdata = dat[end + 1L, , drop = FALSE])
      expect_equal(object = fit$one_step_forecasts[end + 1L], expected = expected,
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "weighted R-squared follows lm when large offsets round fitted values", code = {
  i <- seq_len(length.out = 10L)
  dat <- data.frame(x = i, off = 1e14, w = i,
                    y = 1e14 + c(0.01, 0.025, 0.02, 0.031, 0.05, 0.07, 0.08,
                                 0.105, 0.07, 0.17))
  formula <- y ~ x + offset(off)
  fit <- roll_regres(formula = formula, data = dat, weights = w, width = 5L,
                     do_compute = c("sigmas", "r.squareds", "vcov"))
  for (end in 5:10) {
    reference <- lm(formula = formula, data = dat[(end - 4L):end, ], weights = w)
    expect_weighted_window(fit = fit, row = end, reference = reference)
  }
})

test_that(desc = "weighted formula fits keep the factor contrasts across windows", code = {
  dat <- data.frame(x = factor(x = c("a", "a", "b", "b", "c", "c", "b", "c")),
                    y = c(1, 3, 7, 5, 4, 8, 2, 7), w = seq_len(length.out = 8L))
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 6L,
                     do_compute = c("sigmas", "r.squareds", "vcov"))
  design <- model.matrix(object = ~ x, data = dat)
  reference_data <- data.frame(y = dat$y, w = dat$w, design[, -1L])
  reference <- lm(formula = y ~ xb + xc, data = reference_data[3:8, ], weights = w)
  expect_weighted_window(fit = fit, row = 8L, reference = reference)
})

test_that(desc = "weighted fits handle rank changes and zero residual degrees of freedom", code = {
  dat <- data.frame(x = c(0, 0, 0, 1, 4, 4, 2, 3, 5, 6, 8),
                    y = c(3, 4, 2, 8, 1, 5, 6, 3, 4, 2, 8),
                    w = c(1, 1, 1, 0, 0, 0, 2, 3, 1, 0, 5))
  width <- 4L
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = width,
                     do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))
  for (end in width:nrow(x = dat)) {
    reference <- lm(formula = y ~ x, data = dat[(end - width + 1L):end, ], weights = w)
    expect_weighted_window(fit = fit, row = end, reference = reference)
    if (end < nrow(x = dat)) {
      expected <- suppressWarnings(expr = predict(object = reference,
                                                  newdata = dat[end + 1L, , drop = FALSE]))
      expect_equal(object = unname(obj = fit$one_step_forecasts[end + 1L]),
                   expected = as.vector(x = expected),
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "intercept-only fits accept integer weights in a plain matrix", code = {
  dat <- data.frame(y = c(2, 5, 1, 4), w = c(1L, 0L, 3L, 2L))
  x <- matrix(data = 1, nrow = 4L, ncol = 1L)
  fit <- roll_regres.fit(x = x, y = dat$y, weights = dat$w, width = 3L,
                         do_compute = c("sigmas", "r.squareds", "vcov"))
  reference <- lm(formula = y ~ 1, data = dat[2:4, ], weights = w)
  expect_equal(object = coef(object = fit)[4L, 1L],
               expected = unname(obj = coef(object = reference)), tolerance = 1e-12)
  expect_equal(object = fit$sigmas[4L], expected = sigma(object = reference),
               tolerance = 1e-12)
  expect_equal(object = fit$r.squareds[4L], expected = summary(object = reference)$r.squared)
  expect_equal(object = vcov(object = fit)[1L, 1L, 4L],
               expected = vcov(object = reference)[1L, 1L], tolerance = 1e-12)
})

test_that(desc = "windows with all zero weights have lm's rank-zero results", code = {
  dat <- data.frame(x = seq_len(length.out = 9L), y = c(4, 3, 5, 8, 2, 7, 9, 6, 2),
                    w = c(1, 0, 0, 0, 0, 0, 2, 3, 4))
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 4L,
                     do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))
  reference <- lm(formula = y ~ x, data = dat[2:5, ], weights = w)
  expect_equal(object = unname(obj = coef(object = fit)[5L, ]),
               expected = unname(obj = coef(object = reference)))
  expect_equal(object = unname(obj = fit$sigmas[5L]), expected = sigma(object = reference))
  expect_equal(object = unname(obj = fit$r.squareds[5L]),
               expected = summary(object = reference)$r.squared)
  expect_equal(object = unname(obj = vcov(object = fit)[, , 5L]),
               expected = unname(obj = vcov(object = reference)))
  expect_true(object = all(is.na(x = fit$one_step_forecasts[6:7])))
  reference <- lm(formula = y ~ x, data = dat[6:9, ], weights = w)
  expect_weighted_window(fit = fit, row = 9L, reference = reference)
})

test_that(desc = "an all-zero-weight window supplies no forecast across a gap", code = {
  grp <- rep(x = c(1L, 2L, 3L, 5L, 6L), each = 3L)
  i <- seq_along(along.with = grp)
  dat <- data.frame(x = i, y = cos(x = i), w = as.numeric(x = !grp %in% c(2L, 3L)))
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 2L,
                     grp = grp, min_obs = 6L, do_compute = "1_step_forecasts")
  expect_true(object = all(is.na(x = fit$one_step_forecasts[grp == 5L])))
  expect_true(object = all(is.finite(x = fit$one_step_forecasts[grp == 3L])))
})

test_that(desc = "weights must be finite nonnegative numbers for every row", code = {
  x <- matrix(data = 1, nrow = 4L, ncol = 1L)
  y <- c(1, 3, 2, 4)
  for (w in list(c(1, 1, 1), c(1, 1, 1, -1), c(1, 1, 1, NA),
                 c(1, 1, 1, Inf), rep(x = "1", times = 4L))) {
    expect_error(object = roll_regres.fit(x = x, y = y, width = 3L, weights = w),
                 regexp = "weights")
  }
})

test_that(desc = "weighted rolling fits recover after a high-leverage row leaves", code = {
  i <- seq_len(length.out = 14L)
  dat <- data.frame(x = sin(x = i), z = cos(x = i), y = i + cos(x = 2 * i),
                    w = c(1e12, rep(x = 1, times = 13L)))
  width <- 8L
  fit <- roll_regres(formula = y ~ x + z, data = dat, weights = w, width = width,
                     do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))
  for (end in width:nrow(x = dat)) {
    reference <- lm(formula = y ~ x + z, data = dat[(end - width + 1L):end, ],
                    weights = w)
    if(end == width)
      expect_gt(object = unname(obj = hatvalues(model = reference)[1L]), expected = 0.999)
    if(end < nrow(x = dat))
      expect_equal(object = fit$one_step_forecasts[end + 1L],
                   expected = predict(object = reference, newdata = dat[end + 1L, ]),
                   tolerance = 1e-11)
    expect_weighted_window(fit = fit, row = end, reference = reference)
  }
})

test_that(desc = "weighted R-squared is undefined when both sums of squares are zero", code = {
  i <- seq_len(length.out = 10L)
  dat <- data.frame(x = sin(x = i), y = 0, w = i^2 / 3)
  width <- 4L
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = width,
                       do_downdates = rolling, do_compute = "r.squareds")
    expect_true(object = all(is.nan(x = fit$r.squareds[width:nrow(x = dat)])))
  }
})

test_that(desc = "residual variance for a nearly constant response is independent of R-squared", code = {
  i <- seq_len(length.out = 15L)
  dat <- data.frame(x = sin(x = i), y = 1e12 + 0.001 * cos(x = 2 * i), w = i^2 / 3)
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 7L,
                     do_compute = c("sigmas", "vcov"))
  fit_r_squared <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 7L,
                               do_compute = c("sigmas", "vcov", "r.squareds"))
  expect_identical(object = coef(object = fit), expected = coef(object = fit_r_squared))
  expect_identical(object = fit$sigmas, expected = fit_r_squared$sigmas)
  expect_identical(object = vcov(object = fit), expected = vcov(object = fit_r_squared))
  reference <- lm(formula = y ~ x, data = dat[7:13, ], weights = w)
  expect_weighted_window(fit = fit, row = 13L, reference = reference)

  intercept_fit <- roll_regres(formula = y ~ 1, data = dat, weights = w, width = 7L,
                               do_compute = "sigmas")
  reference <- lm(formula = y ~ 1, data = dat[7:13, ], weights = w)
  expect_equal(object = unname(obj = intercept_fit$sigmas[13L]),
               expected = sigma(object = reference), tolerance = 1e-11)
})

test_that(desc = "residual variance follows lm for nearly exact weighted fits", code = {
  i <- seq_len(length.out = 12L)
  dat <- data.frame(x = c(2, 4, 1, 6, 3, 7, 9, 5, 8, 2, 4, 1),
                    w = c(1, 2, 3, 7, 1, 42, 10, 5, 12, 100, 1, 57))
  for (intercept in c(FALSE, TRUE)) {
    dat$y <- 1e10 * (dat$x + intercept) + sin(x = i) * 1e-3
    formula <- if (intercept) y ~ x else y ~ 0 + x
    fit <- roll_regres(formula = formula, data = dat, weights = w, width = 5L,
                       do_compute = c("sigmas", "vcov", "r.squareds"))
    expect_equal(object = unname(obj = fit$r.squareds[5:12]),
                 expected = rep(x = 1, times = 8L))
    for (end in 5:12) {
      reference <- lm(formula = formula, data = dat[(end - 4L):end, ], weights = w)
      expect_equal(object = unname(obj = fit$sigmas[end]), expected = sigma(object = reference),
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "native QR rebuild omits zero-weight rows from a nearly exact fit", code = {
  i <- seq_len(length.out = 9L)
  dat <- data.frame(x = i, y = 1e12 + 1e12 * i + cos(x = i) * 0.01,
                    w = c(5, 1, 1, 0, 1, 1, 1, 0, 2))
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 6L,
                     do_compute = c("sigmas", "vcov", "r.squareds"))
  reference <- lm(formula = y ~ x, data = dat[4:9, ], weights = w)
  expect_weighted_window(fit = fit, row = 9L, reference = reference)
})

test_that(desc = "unit weights and unweighted fits forecast across the same group gaps", code = {
  grp <- rep(x = c(1L, 2L, 3L, 5L, 6L, 7L), each = 3L)
  i <- seq_along(along.with = grp)
  dat <- data.frame(x = sin(x = i), y = cos(x = i))
  fit <- function(weights)
    roll_regres(formula = y ~ x, data = dat, weights = weights, width = 2L,
                grp = grp, min_obs = 6L, do_compute = "1_step_forecasts")
  unweighted <- fit(weights = NULL)
  weighted <- fit(weights = rep(x = 1, times = length(x = grp)))
  expect_equal(object = unweighted$one_step_forecasts, expected = weighted$one_step_forecasts)
  reference <- lm(formula = y ~ x, data = dat[grp %in% 2:3, ])
  expect_equal(object = unweighted$one_step_forecasts[grp == 5L],
               expected = predict(object = reference, newdata = dat[grp == 5L, ]))
})

test_that(desc = "weighted covariance follows the QR pivot when a middle column is aliased", code = {
  dat <- data.frame(x = 1:9, duplicate = 1:9, z = (1:9)^2, y = sin(x = 1:9), w = 1:9)
  formula <- y ~ x + duplicate + z
  fit <- roll_regres(formula = formula, data = dat, weights = w, width = 8L,
                     do_compute = c("vcov", "sigmas", "r.squareds"))
  for(end in 8:9){
    reference <- lm(formula = formula, data = dat[(end - 7L):end, ], weights = w)
    expect_weighted_window(fit = fit, row = end, reference = reference)
  }
})

test_that(desc = "forecast-only rows use their original design without scaling", code = {
  dat <- data.frame(x = c(1:4, 1e280), y = c(1, 3, 7, 5, 1e280),
                    w = c(1, 1, 1, 1, 1e120))
  grp <- c(1L, 1L, 2L, 2L, 5L)
  fit <- roll_regres(formula = y ~ x, data = dat, weights = w, width = 2L,
                     grp = grp, min_obs = 4L, do_compute = "1_step_forecasts")
  reference <- lm(formula = y ~ x, data = dat[1:4, ], weights = w)
  expect_equal(object = fit$one_step_forecasts[5L],
               expected = predict(object = reference, newdata = dat[5L, ]))
})

test_that(desc = "weighted rolling estimates agree with lm after hundreds of downdates", code = {
  i <- seq_len(length.out = 512L)
  dat <- data.frame(x = sin(x = i / 3), z = cos(x = i / 7),
                    y = cos(x = i / 5) + i / 100, w = 1 + (i %% 11L) / 3)
  width <- 32L
  fit <- roll_regres(formula = y ~ x + z, data = dat, weights = w, width = width,
                     do_compute = c("vcov", "sigmas", "r.squareds", "1_step_forecasts"))
  for(end in c(width, width + 1L, 128L, 256L, 511L, 512L)){
    rows <- (end - width + 1L):end
    reference <- lm(formula = y ~ x + z, data = dat[rows, ], weights = w)
    expect_weighted_window(fit = fit, row = end, reference = reference)
    if(end < nrow(x = dat))
      expect_equal(object = fit$one_step_forecasts[end + 1L],
                   expected = predict(object = reference, newdata = dat[end + 1L, ]),
                   tolerance = 1e-11)
  }
})

test_that(desc = "unit weights reproduce unweighted outputs through rank changes and offsets", code = {
  dat <- data.frame(y = c(1, 4, 2, 8, 3, 5), x = c(0, 0, 0, 0, 2, 3), off = 1:6, w = 1)
  for(formula in list(y ~ x, y ~ 0 + x, y ~ x + offset(off))){
    outputs <- c("vcov", "sigmas", "r.squareds", "1_step_forecasts")
    ordinary <- roll_regres(formula = formula, data = dat, width = 4L, do_compute = outputs)
    weighted <- roll_regres(formula = formula, data = dat, width = 4L, do_compute = outputs,
                            weights = w)
    expect_equal(object = weighted, expected = ordinary, tolerance = 1e-11)
  }
})

test_that(desc = "an offset-only forecast needs no weighted response solve", code = {
  dat <- data.frame(y = rep(x = 1e290, times = 4L), off = 1:4, w = 1e100)
  fit <- roll_regres(formula = y ~ 0 + offset(off), data = dat, weights = w, width = 3L,
                     do_compute = "1_step_forecasts")
  expect_equal(object = unname(obj = fit$one_step_forecasts[4L]), expected = dat$off[4L])
})

test_that(desc = "offsets adjust fitting rows and the next forecast in both window types", code = {
  i <- seq_len(length.out = 16L)
  dat <- data.frame(x = sin(x = i), y = i / 7 + cos(x = i), off = i %% 5L,
                    w = rep(x = c(1, 0, 0.5, 2), times = 4L))
  outputs <- c("sigmas", "r.squareds", "vcov", "rank", "df.residual", "1_step_forecasts")
  for (rolling in c(TRUE, FALSE)) {
    for (weights in list(NULL, dat$w)) {
      fit <- roll_regres.fit(x = model.matrix(object = ~ x, data = dat), y = dat$y,
                             weights = weights, offset = dat$off, width = 8L,
                             do_downdates = rolling, do_compute = outputs)
      for (end in c(8L, 9L, 15L)) {
        rows <- (if (rolling) end - 7L else 1L):end
        ref <- stats::lm(formula = y ~ x + offset(off), data = dat[rows, ],
                         weights = weights[rows])
        expect_weighted_window(fit = fit, row = end, reference = ref)
        expect_equal(object = fit$rank[[end]], expected = ref$rank)
        expect_equal(object = fit$df.residual[[end]], expected = ref$df.residual)
        expect_equal(object = fit$one_step_forecasts[[end + 1L]],
                     expected = unname(obj = predict(object = ref, newdata = dat[end + 1L, ])),
                     tolerance = 1e-11)
      }
    }
  }
})
