test_that(desc = "joint blocks use common observations and a common scale", code = {
  fit <- roll_regres.fit(x = matrix(data = 1, nrow = 7L), y = 1:7, width = 3L)
  v <- joint_vcov(object = fit, sigma = 3)
  expect_equal(object = joint_block(object = v, i = 3, j = 3), expected = matrix(data = 3))
  expect_equal(object = joint_block(object = v, i = 3, j = 4), expected = matrix(data = 2))
  expect_equal(object = joint_block(object = v, i = 7, j = 4), expected = matrix(data = 0))
})

# Regress independent unit perturbations on each window with fresh QR.
joint_reference <- function(x, rows, w) {
  design <- x[rows, , drop = FALSE] * sqrt(x = w[rows])
  b <- qr.coef(qr = qr(x = design), y = diag(x = length(x = rows)))
  out <- matrix(data = 0, nrow = ncol(x = x), ncol = nrow(x = x))
  out[, rows] <- b
  out
}

test_that(desc = "weighted blocks agree with fresh fits in both directions", code = {
  set.seed(seed = 2801)
  x <- cbind(1, matrix(data = rnorm(n = 120), ncol = 3L))
  w <- rep(x = c(1, 0, 0.1, 2), times = 10L)
  for (rolling in c(TRUE, FALSE)) {
    fit <- roll_regres.fit(x = x, y = rnorm(n = 40L), width = 12L, weights = w,
                           do_downdates = rolling, do_compute = c("vcov", "sigmas"))
    v <- joint_vcov(object = fit, sigma = 1)
    ref <- lapply(X = v$windows, FUN = function(i)
      joint_reference(x = x, rows = if (rolling) (i - 11L):i else 1:i, w = w))
    errors <- vapply(X = seq_along(along.with = ref), FUN.VALUE = numeric(length = 1L),
      FUN = function(i) {
        id <- v$windows[i]
        a <- joint_block(object = v, i = id, j = id)
        stopifnot(max(abs(x = a * fit$sigmas[id]^2 - fit$vcov[, , id])) < 1e-10)
        max(vapply(X = seq_along(along.with = ref), FUN.VALUE = numeric(length = 1L),
          FUN = function(j) {
            b <- joint_block(object = v, i = id, j = v$windows[j])
            max(abs(x = b - tcrossprod(x = ref[[i]], y = ref[[j]])))
          }))
      })
    expect_lt(object = max(errors), expected = 1e-10)
  }
})

test_that(desc = "joint covariance uses group IDs and skips rank failures", code = {
  g <- rep(x = c(1L, 2L, 3L, 6L, 7L, 8L), each = 4L)
  dat <- data.frame(x = seq_along(along.with = g), y = sin(x = g))
  dat$x[g <= 2L] <- 0
  fit <- roll_regres(formula = y ~ x, data = dat, width = 2L, grp = g, min_obs = 4L)
  expect_warning(object = v <- joint_vcov(object = fit, sigma = 1), regexp = "rank")
  expect_equal(object = v$windows, expected = c(3, 6, 7, 8))
  expect_error(object = joint_vcov(object = fit, sigma = 1, windows = 2), regexp = "rank")
  expect_error(object = joint_block(object = v, i = 3, j = 4), regexp = "endpoint")
  expect_error(object = joint_vcov(object = fit, sigma = -1))
  expect_error(object = joint_vcov(object = fit, sigma = 1, windows = c(8, 6)))
  expect_identical(object = colnames(x = joint_block(object = v, i = 6, j = 7)),
                   expected = colnames(x = coef(object = fit)))
  expect_true(object = all(joint_block(object = v, i = 3, j = 6) == 0))
  x <- cbind(1, dat$x)
  ref <- function(id) joint_reference(x = x, rows = which(x = g <= id & g > id - 2),
                                      w = rep(x = 1, times = length(x = g)))
  expect_equal(object = unname(obj = joint_block(object = v, i = 7, j = 6)),
               expected = tcrossprod(x = ref(id = 7), y = ref(id = 6)))
  sub <- joint_vcov(object = fit, sigma = 1, windows = c(3, 7, 8))
  expect_equal(object = joint_block(object = sub, i = 7, j = 8),
               expected = joint_block(object = v, i = 7, j = 8))
})

test_that(desc = "gradual growth preserves small cross-window blocks", code = {
  # The condition number is one. Repeated corrections alone can lose
  # three decimal places on the correlation scale at lag 95.
  x <- matrix(data = exp(x = 0.3 * (0:239 - 120)))
  fit <- roll_regres.fit(x = x, y = sin(x = 1:240), width = 96L)
  v <- joint_vcov(object = fit, sigma = 1)
  a <- x[1:96, 1]
  b <- x[96:191, 1]
  scale <- sqrt(x = sum(a^2) * sum(b^2))
  actual <- joint_block(object = v, i = 96, j = 191)[1, 1] * scale
  expect_lt(object = abs(x = actual - a[96]^2 / scale), expected = 1e-12)
})

test_that(desc = "joint blocks recover after a high-leverage row enters and leaves", code = {
  set.seed(seed = 824)
  x <- cbind(1, matrix(data = rnorm(n = 480), ncol = 3L))
  x[79, 2] <- 1e10
  fit <- roll_regres.fit(x = x, y = rnorm(n = 160), width = 48L)
  v <- joint_vcov(object = fit, sigma = 1)
  ref <- function(i) joint_reference(x = x, rows = (i - 47L):i,
                                      w = rep(x = 1, times = 160L))
  for (i in c(81, 82, 120, 126, 127, 128, 160)) {
    a <- ref(i = i - 33L)
    b <- ref(i = i)
    scale <- sqrt(x = outer(X = rowSums(x = a^2), Y = rowSums(x = b^2)))
    delta <- joint_block(object = v, i = i - 33L, j = i) - tcrossprod(x = a, y = b)
    expect_lt(object = max(abs(x = delta / scale)), expected = 1e-10)
  }
})

test_that(desc = "joint covariance respects changes of predictor units", code = {
  set.seed(seed = 823)
  x <- cbind(1, matrix(data = rnorm(n = 120L), ncol = 3L))
  units <- c(1, 1e12, 1e-12, 1)
  scaled <- sweep(x = x, MARGIN = 2L, STATS = units, FUN = "*")
  fit <- roll_regres.fit(x = scaled, y = sin(x = 1:40), width = 24L)
  v <- joint_vcov(object = fit, sigma = 1)
  w <- rep(x = 1, times = 40L)
  a <- joint_reference(x = x, rows = 1:24, w = w)
  b <- joint_reference(x = x, rows = 12:35, w = w)
  recovered <- joint_block(object = v, i = 24, j = 35) * outer(X = units, Y = units)
  expect_equal(object = recovered, expected = tcrossprod(x = a, y = b),
               tolerance = 1e-11)
})

test_that(desc = "gradual loss of scale does not amplify downdate errors", code = {
  x <- matrix(data = exp(x = -0.3 * (0:239 - 120)))
  fit <- roll_regres.fit(x = x, y = sin(x = 1:240), width = 96L)
  v <- joint_vcov(object = fit, sigma = 1)
  scale <- sqrt(x = sum(x[1:96, 1]^2) * sum(x[96:191, 1]^2))
  actual <- joint_block(object = v, i = 96, j = 191)[1, 1] * scale
  expect_lt(object = abs(x = actual - x[96, 1]^2 / scale), expected = 1e-12)
})

test_that(desc = "joint covariance uses fitted rank and ignores zero-weight rows", code = {
  x <- cbind(1, 1:10)
  fit <- roll_regres.fit(x = x, y = rep(x = 1e308, times = 10L), width = 5L)
  expect_equal(object = joint_vcov(object = fit, sigma = 1)$windows, expected = 5:10)
  x[1L, 2L] <- Inf
  fit <- roll_regres.fit(x = x, y = 1:10, width = 5L, weights = stats::ts(data = c(0, rep(x = 1, times = 9))))
  v <- joint_vcov(object = fit, sigma = 1)
  expect_equal(object = joint_block(object = v, i = 5, j = 5),
               expected = solve(a = crossprod(x = x[2:5, ])))
})
