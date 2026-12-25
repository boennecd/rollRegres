test_that("group selection reproduces forecasts and indexes the prediction matrix", {
  d <- data.frame(x = seq_len(10L), y = c(1, 4, 2, 5, 3, 8, 4, 7, 6, 9),
                  a = (1:10) %% 3, b = (1:10) %% 4, w = rep(c(0, 2), 5L))
  grp <- rep(c(1L, 2L, 3L, 7L, 8L), each = 2L)
  fit <- roll_regres(formula = y ~ x + offset(a), data = d, offset = b, weights = w,
                     width = 2L, grp = grp, min_obs = 4L,
                     do_compute = c("rank", "df.residual", "1_step_forecasts"))
  pred <- predict(object = fit)
  ids <- c(2L, 3L, 8L)
  expect_identical(dimnames(pred), list(row.names(d), as.character(ids)))
  for (j in seq_along(ids)) {
    rows <- grp <= ids[j] & grp > ids[j] - 2L
    ref <- lm(formula = y ~ x + offset(a), data = d[rows, ], weights = w, offset = b)
    expect_equal(pred[, j], predict(object = ref, newdata = d))
    expect_equal(unname(fit$rank[grp == ids[j]]), rep(ref$rank, 2L))
    expect_equal(unname(fit$df.residual[grp == ids[j]]), rep(df.residual(ref), 2L))
  }
  prev <- rep(c(NA_integer_, 1L, 2L, 3L, 7L), each = 2L)
  expect_equal(predict(object = fit, window = prev), fit$one_step_forecasts)
  expect_equal(predict(object = fit, newdata = d, window = grp),
               setNames(pred[cbind(seq_len(nrow(d)), match(grp, ids))], row.names(d)))
})

test_that("formula prediction reuses the fitted basis and factor levels", {
  d <- data.frame(y = sin(1:14), x = 1:14, f = factor(rep(letters[1:2], 7L)))
  fit <- roll_regres(formula = y ~ poly(x, 2) + f, data = d, width = 8L,
                     do_downdates = FALSE)
  new <- data.frame(x = c(10, 15), f = "b")
  ref <- lm(formula = y ~ poly(x, 2) + f, data = d, subset = 1:8)
  expect_equal(predict(object = fit, newdata = new)[, "8"], predict(object = ref, newdata = new))
  expect_error(predict(object = fit, newdata = transform(new, f = "c")), "new level")
})

test_that("rank zero windows and skipped endpoints have distinct outputs", {
  x <- matrix(1, 6L, 1L)
  fit <- roll_regres.fit(x = x, y = 1:6, width = 3L, weights = c(0, 0, 0, 1, 1, 1),
                         offset = 1:6, do_compute = c("rank", "df.residual"))
  expect_identical(fit$rank, c(NA_integer_, NA_integer_, 0L, 1L, 1L, 1L))
  expect_identical(fit$df.residual, c(NA_integer_, NA_integer_, 0L, 0L, 1L, 2L))
  expect_true(all(is.na(predict(object = fit)[, "3"])))
  expect_equal(predict(object = fit, newdata = x, offset = 2:7, window = 1:6),
               c(NA, NA, NA, 5, 6, 7))
})

test_that("aliased predictors and a zero-column design follow the forecast contract", {
  d <- data.frame(y = c(2, 4, 3, 5, 6), x = 1:5, z = 2 * (1:5), off = 1:5)
  fit <- suppressWarnings(roll_regres(formula = y ~ x + z, data = d, width = 4L,
                                      min_obs = 4L))
  new <- data.frame(x = c(2, NA), z = c(NA, 5))
  ref <- lm(formula = y ~ x + z, data = d[1:4, ])
  expected <- c(unname(coef(ref)[1L] + 2 * coef(ref)[2L]), NA_real_)
  expect_equal(unname(predict(object = fit, newdata = new)[, "4"]), expected)
  expect_equal(unname(predict(object = fit, newdata = new, window = c(4, 4))), expected)
  expect_identical(predict(object = fit, newdata = NULL), predict(object = fit))
  expect_error(predict(object = fit, newdata = transform(new, x = factor(1:2))), "numeric")
  expect_error(predict(object = fit, window = 4L), "one window ID")

  empty <- roll_regres(formula = y ~ 0 + offset(off), data = d, width = 3L)
  pred <- predict(object = empty, newdata = data.frame(off = c(10, 20)))
  expect_identical(dim(pred), c(2L, 3L))
  expect_equal(unname(pred[, 1L]), c(10, 20))
  expect_equal(unname(predict(object = empty, window = 1:5)), c(NA, NA, 3:5))
})

test_that(desc = "rank and residual df follow expanding and rolling windows", code = {
  d <- data.frame(x = c(1, 2, 3, 4, 4, 4, 4, 5, 6), y = c(2, 1, 3, 5, 4, 6, 8, 7, 9),
                  w = c(1, 0, 2, 1, 1, 1, 1, 2, 0))
  width <- 4L
  for (rolling in c(FALSE, TRUE)) {
    fit <- roll_regres(formula = y ~ x, data = d, width = width, weights = w,
                       do_downdates = rolling, do_compute = c("rank", "df.residual"))
    for (end in width:nrow(x = d)) {
      start <- if (rolling) end - width + 1L else 1L
      ref <- lm(formula = y ~ x, data = d[start:end, ], weights = w)
      expect_identical(object = unname(obj = fit$rank[end]), expected = ref$rank)
      expect_identical(object = unname(obj = fit$df.residual[end]),
                       expected = df.residual(object = ref))
    }
  }
})
