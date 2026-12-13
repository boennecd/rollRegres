context("Testing `roll_regres` and `roll_regres.fit`")

# set.seed(23457799)
# n <- 25
# p <- 2
# X <- cbind(1, matrix(rnorm(p * n), ncol = 2))
# dimnames(X) <- list(paste0("I", 1:n), c("(Intercept)", paste0("X", 1:p)))
# y <- drop(X %*% c(0, runif(p))) + rnorm(n)
# dput(round(X, 3))
# dput(round(y, 3))
X <- structure(c(
  1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 1, 1, 1, -0.55, 1.11, 0.26, 1.591, 0.762, 0.082,
  0.136, 0.176, -0.9, 0.489, -0.938, -0.679, -0.516, 0, -0.513,
  0.463, -2.902, 1.237, 0.896, 0.255, -0.148, 1.378, -1.957, 0.026,
  0.443, 0.503, 0.54, -1.559, -1.086, -0.795, -0.242, -0.44, -2.424,
  -1.485, -1.345, 0.855, 0.084, 1.784, 1.46, 0.207, -0.974, -0.877,
  -0.588, 0.551, 1.332, 0.641, 0.434, -0.349, -1.097, -1.832),
  dim = c(25L, 3L), dimnames = list(c(
    "I1", "I2", "I3", "I4", "I5", "I6", "I7",
    "I8", "I9", "I10", "I11", "I12", "I13", "I14", "I15", "I16",
    "I17", "I18", "I19", "I20", "I21", "I22", "I23", "I24", "I25"),
    c("(Intercept)", "X1", "X2")))
y <- c(I1 = 1.644, I2 = -0.511, I3 = -0.636, I4 = 0.596, I5 = -0.694,
       I6 = 0.568, I7 = -1.929, I8 = 0.433, I9 = -1.124, I10 = -0.094,
       I11 = -2.489, I12 = -0.571, I13 = 1.336, I14 = -1.34, I15 = 1.463,
       I16 = -0.744, I17 = -1.409, I18 = 0.429, I19 = 0.387, I20 = -0.571,
       I21 = 1.838, I22 = 1.602, I23 = -1.261, I24 = -1.073, I25 = -0.735)

test_that("`roll_regres.fit` gives the same as `roll_cpp` but with dimnames", {
  out <- roll_regres.fit(X, y, 20L)
  expect_equal(
    out, roll_cpp(X = X, Y = y, 20, FALSE, FALSE, FALSE, 1:nrow(X), FALSE,
                  TRUE)[names(out)],
    check.attributes = FALSE)

  expect_equal(dimnames(out$coefs), dimnames(X))
})

test_that("`roll_regres.fit` gives the same as `roll_cpp` but with dimnames when `do_compute` arg is used", {
  out <- roll_regres.fit(X, y, 20L, do_compute = "sigmas")
  expect_equal(
    out$sigmas,
    drop(roll_cpp(
      X = X, Y = y, 20, do_compute_sigmas = TRUE,
      do_compute_R_sqs = FALSE, do_1_step_forecasts = FALSE,
      grp = 1:nrow(X), use_grp = FALSE, do_downdates = TRUE)$sigmas),
    check.attributes = FALSE)
  expect_equal(names(out$sigmas), row.names(X))

  out <- roll_regres.fit(X, y, 20L, do_compute = "r.squareds")
  expect_equal(
    out$r.squareds,
    drop(roll_cpp(
      X = X, Y = y, 20, do_compute_sigmas = FALSE,
      do_compute_R_sqs = TRUE, do_1_step_forecasts = FALSE,
      grp = 1:nrow(X), use_grp = FALSE, do_downdates = TRUE, intercept = TRUE)$r.squareds),
    check.attributes = FALSE)
  expect_equal(names(out$r.squareds), row.names(X))

  out <- roll_regres.fit(X, y, 20L, do_compute = "1_step_forecasts")
  expect_equal(
    out$one_step_forecasts,
    drop(roll_cpp(
      X = X, Y = y, 20, do_compute_sigmas = FALSE,
      do_compute_R_sqs = FALSE, do_1_step_forecasts = TRUE,
      grp = 1:nrow(X), use_grp = FALSE,
      do_downdates = TRUE)$one_step_forecasts),
    check.attributes = FALSE)
  expect_equal(names(out$one_step_forecasts), row.names(X))
})

test_that("`roll_regres` gives the same as `roll_regres.fit`", {
  df <- cbind(y = y, data.frame(X[, -1L, drop = FALSE]))
  expect_equal(roll_regres.fit(X, y, 20L), roll_regres(y ~ X1 + X2, df, 20L),
               check.attributes = FALSE)
})

test_that("`roll_regres` gives the same as `roll_regres.fit` with `do_compute` arg", {
  df <- cbind(y = y, data.frame(X[, -1L, drop = FALSE]))
  do_comp <- c("sigmas", "r.squareds", "1_step_forecasts")
  expect_equal(
    roll_regres.fit(X, y, 20L, do_compute = do_comp),
    roll_regres(y ~ X1 + X2, df, 20L, do_compute = do_comp),
    check.attributes = FALSE)

  # see github.com/boennecd/rollRegres/issues/1
  expect_equal(
    roll_regres.fit(X, y, 20L, do_compute = do_comp, do_downdates = FALSE),
    roll_regres(y ~ X1 + X2, df, 20L, do_compute = do_comp,
                do_downdates = FALSE),
    check.attributes = FALSE)
})

test_that("`roll_regres.fit` post warning when low p compared to n", {
  # see github.com/boennecd/rollRegres/issues/2
  x <- matrix(rnorm(4 * 20), ncol = 4)
  y <- rnorm(20)

  expect_warning(
    roll_regres.fit(x, y, width = 7L, min_obs = 7L),
    "low sample size relative to number of parameters")

  # should have no warning
  roll_regres.fit(x, y, width = 8L, min_obs = 7L)
})

roll_regress_R_for_loop <- function(X, y, width, grp, downdate, min_obs){
  grp <- grp + 1L - min(grp)
  u_grp = unique(grp)
  n <- nrow(X)
  p <- ncol(X)
  out <- matrix(NA_real_, n, p)
  sigmas             <- rep(NA_real_, n)
  r.squared          <- rep(NA_real_, n)

  start_val <- min(which(u_grp >= width))
  for(g in u_grp[start_val:length(u_grp)]){
    idx <-
      if(downdate)
        which(grp %in% (g - width + 1L):g) else
          which(grp %in% 1:g)
    i <- which(grp == g)
    if(length(idx) < min_obs)
      next
    fit <- if(all(X[, 1L] == 1))
      lm(y[idx] ~ X[idx, -1L, drop = FALSE]) else
        lm(y[idx] ~ 0 + X[idx, , drop = FALSE])
    out[i, ] <- sapply(fit$coefficients, rep, times = length(i))

    su <- summary(fit)
    sigmas[i] <- su$sigma

    r.squared[i] <- su$r.squared
  }

  list(coef = out, sigmas = sigmas, r.squared = r.squared,
       one_step_forecasts = NULL)
}
test_that("`roll_regres.fit` works as expected with 'min_obs'", {
  #####
  # simulate complete data
  n   <- 2L * 12L * 21L # x years w/ 12 months of 21 trading days
  mth <- (seq_len(n) - 1L) %/% 21L + 1L # group by months
  set.seed(29478439)
  X <- matrix(rnorm(n * 4L), ncol = 4L,
              dimnames = list(1:n, paste0("X", 1:4)))
  y <- rnorm(n)

  for(i in 1:20){
    keep <- seq_along(y) %in% sample.int(nrow(X), as.integer(n * .5))
    x1   <- X  [keep, ]
    y1   <- y  [keep]
    mth1 <- mth[keep]

    o1 <- roll_regress_R_for_loop(X = x1, y = y1, grp = mth1, width = 6L,
                                  downdate = TRUE, min_obs = 63L)

    o2 <- roll_regres.fit(
      x = x1, y = y1, width = 6L, grp = mth1, do_downdates = TRUE,
      min_obs = 63L,
      do_compute = c("sigmas", "r.squareds"))
    expect_equal(o1, o2, check.attributes = FALSE)
  }
})

test_that("Bug found doing development is fixed", {
  dat <- readRDS("test_ex_grp.RDS")
  out <- roll_regres.fit(
    x = cbind(1, dat$x), y = dat$y, width = 12L, do_downdates = TRUE,
    min_obs = 20L * 3L, do_compute = c("sigmas", "r.squareds"), grp = dat$grp)

  out_R <- roll_regress_R_for_loop(
    X = cbind(1, dat$x), y = dat$y, width = 12L,     downdate = TRUE,
    min_obs = 20L * 3L                                        , grp = dat$grp)

  expect_equal(out$coefs, out_R$coef)
  expect_equal(out$sigmas, out_R$sigmas)
  expect_equal(out$r.squareds, out_R$r.squared)

  dat <- readRDS("test_ex_grp1.RDS")
  out <- roll_regres.fit(
    x = cbind(1, dat$x), y = dat$y, width = 12L, do_downdates = TRUE,
    min_obs = 20L * 3L, do_compute = c("sigmas", "r.squareds"), grp = dat$grp)

  out_R <- roll_regress_R_for_loop(
    X = cbind(1, dat$x), y = dat$y, width = 12L,     downdate = TRUE,
    min_obs = 20L * 3L                                        , grp = dat$grp)

  expect_equal(out$coefs, out_R$coef)
  expect_equal(out$sigmas, out_R$sigmas)
  expect_equal(out$r.squareds, out_R$r.squared)
})

test_that(desc = "rolling exact fits retain their coefficients and residual norms", code = {
  x <- matrix(data = 1, nrow = 30L, ncol = 1L)
  for (level in c(0, 1)) {
    y <- rep(x = level, times = 30L)
    fit <- roll_regres.fit(x = x, y = y, width = 5L, do_compute = "sigmas")
    expect_equal(object = as.numeric(x = fit$coefs[5:30]),
                 expected = y[5:30], tolerance = 1e-12)
    expect_equal(object = fit$sigmas[5:30],
                 expected = numeric(length = 26L), tolerance = 1e-12)
  }
})

test_that(desc = "nearly collinear windows agree with fresh QR fits", code = {
  i <- seq_len(length.out = 96L)
  a <- sin(x = i)
  x <- cbind(1, a, a + 1e-5 * cos(x = 2 * i))
  y <- 1 + 2 * a - 1e-5 * cos(x = 2 * i) + 1e-5 * sin(x = 3 * i)
  width <- 32L
  ends <- width:length(x = i)
  actual <- roll_regres.fit(x = x, y = y, width = width, do_compute = "sigmas")
  reference <- vapply(X = ends, FUN = function(end) {
    rows <- (end - width + 1L):end
    fit <- stats::lm.fit(x = x[rows, ], y = y[rows])
    stopifnot(fit$rank == ncol(x = x))
    c(fit$coefficients, sqrt(x = sum(fit$residuals^2) / (width - fit$rank)))
  }, FUN.VALUE = numeric(length = 4L))
  # The predictor perturbation amplifies rounding by about 1e5.
  # Allow for both the condition number and the subsequent window updates.
  for (windows in list(first = 1L, rolling = seq_along(along.with = ends)[-1L])) {
    coefficients <- t(x = reference[1:3, windows, drop = FALSE])
    coef_error <- abs(x = actual$coefs[ends[windows], , drop = FALSE] - coefficients)
    sigma_error <- abs(x = actual$sigmas[ends[windows]] / reference[4L, windows] - 1)
    expect_lt(object = max(coef_error), expected = 1e-8)
    expect_lt(object = max(sigma_error), expected = 1e-8)
  }
})

test_that(desc = "short windows return the estimable coefficients", code = {
  i <- seq_len(length.out = 5L)
  x <- cbind(1, i, i^2)
  y <- 2 + i - i^2
  fit <- function(groups, rolling) {
    roll_regres.fit(x = x, y = y, width = 1L, grp = groups, min_obs = 1L,
                    do_downdates = rolling, do_compute = "sigmas")
  }
  first <- suppressWarnings(expr = fit(groups = c(1L, 1L, 2L, 2L, 2L), rolling = FALSE))
  expect_true(object = is.na(x = first$coefs[2L, 3L]))
  groups <- c(1L, 1L, 1L, 2L, 2L)
  last <- suppressWarnings(expr = fit(groups = groups, rolling = TRUE))
  expect_true(object = is.na(x = last$coefs[5L, 3L]))
  result <- suppressWarnings(expr = fit(groups = groups, rolling = FALSE))
  expect_equal(object = unname(obj = result$coefs[3L, ]), expected = c(2, 1, -1))
  expect_true(object = is.nan(x = result$sigmas[3L]))
})

test_that(desc = "the formula interface accepts full-rank square windows", code = {
  data <- data.frame(x = 1:5, y = c(4, 6, 8, 10, 12))
  result <- expect_warning(object = roll_regres(
    formula = y ~ x, data = data, width = 2L, min_obs = 2L,
    do_compute = "sigmas"), regexp = "low sample size")
  expect_equal(object = unname(obj = result$coefs[2:5, ]),
               expected = matrix(data = 2, nrow = 4L, ncol = 2L))
  expect_true(object = all(is.nan(x = result$sigmas[2:5])))
})

test_that(desc = "rolling and expanding fits handle a dominant first observation", code = {
  y <- c(1e16, 8, 7, 5, 2, 1, 3)
  for(dominant in c(1e12, 1e16)){
    x <- cbind(1, x = c(dominant, 1:6))
    for(rolling in c(TRUE, FALSE)){
      fit <- roll_regres.fit(x = x, y = y, width = 4L, do_downdates = rolling,
                             do_compute = c("sigmas", "vcov", "r.squareds", "1_step_forecasts"))
      for(end in 4:7){
        rows <- if(rolling) (end - 3L):end else seq_len(length.out = end)
        reference <- lm(formula = y ~ x, data = data.frame(y = y[rows], x = x[rows, 2L]))
        info <- suppressWarnings(expr = summary(object = reference))
        expect_equal(object = unname(obj = fit$coefs[end, ]),
                     expected = unname(obj = coef(object = reference)))
        expect_equal(object = fit$r.squareds[end], expected = info$r.squared)
        expect_equal(object = fit$sigmas[end], expected = info$sigma)
        expect_equal(object = unname(obj = vcov(object = fit)[, , end]),
                     expected = unname(obj = vcov(object = info)))
        if(end < 7L)
          expect_equal(object = fit$one_step_forecasts[end + 1L],
                       expected = unname(obj = predict(object = reference,
                                           newdata = data.frame(x = x[end + 1L, 2L]))))
      }
    }
  }
  x <- cbind(1, x = c(1e16, rep(x = 1, times = 6L)))
  fit <- roll_regres.fit(x = x, y = y, width = 4L)
  expect_true(object = all(is.na(x = fit$coefs[5:7, 2L])))
})

test_that(desc = "a singular window regains full rank on the next update", code = {
  dat <- data.frame(x = c(0, 0, 0, 1, 2, 3), y = c(4, 1, 5, 2, 6, 3))
  fit <- suppressWarnings(expr = roll_regres(formula = y ~ x, data = dat, width = 3L, min_obs = 3L,
                     do_compute = c("vcov", "sigmas", "r.squareds", "1_step_forecasts")))
  for(end in 3:6){
    reference <- lm(formula = y ~ x, data = dat[(end - 2L):end, ])
    expect_equal(object = coef(object = fit)[end, ], expected = coef(object = reference))
    expect_equal(object = vcov(object = fit)[, , end], expected = vcov(object = reference))
    expect_equal(object = unname(obj = fit$sigmas[end]), expected = sigma(object = reference))
    expect_equal(object = unname(obj = fit$r.squareds[end]),
                 expected = summary(object = reference)$r.squared)
  }
  expect_equal(object = unname(obj = fit$one_step_forecasts[4L]), expected = mean(x = dat$y[1:3]))
})

test_that(desc = "formula offsets and R-squared match lm with and without an intercept", code = {
  dat <- data.frame(x = c(0, 2, 1, 5, 3, 4), y = c(8, 2, 6, 3, 9, 7), off = 1:6)
  for(formula in list(y ~ x + offset(off), y ~ 0 + x + offset(off))){
    fit <- roll_regres(formula = formula, data = dat, width = 4L,
                       do_compute = c("sigmas", "r.squareds", "vcov", "1_step_forecasts"))
    for(end in 4:6){
      reference <- lm(formula = formula, data = dat[(end - 3L):end, ])
      expect_equal(object = as.numeric(x = coef(object = fit)[end, ]),
                   expected = as.numeric(x = coef(object = reference)))
      expect_equal(object = as.numeric(x = vcov(object = fit)[, , end]),
                   expected = as.numeric(x = vcov(object = reference)))
      expect_equal(object = unname(obj = fit$r.squareds[end]),
                   expected = summary(object = reference)$r.squared)
      if(end < 6L)
        expect_equal(object = unname(obj = fit$one_step_forecasts[end + 1L]),
                     expected = unname(obj = predict(object = reference, newdata = dat[end + 1L, ])))
    }
  }
})

test_that(desc = "a grouped forecast crosses a gap when the next group has no fit", code = {
  grp <- rep(x = c(1L, 2L, 3L, 5L, 6L), each = 3L)
  i <- seq_along(along.with = grp)
  dat <- data.frame(x = sin(x = i), y = cos(x = i))
  fit <- roll_regres(formula = y ~ x, data = dat, grp = grp, width = 2L,
                     min_obs = 6L, do_compute = "1_step_forecasts")
  reference <- lm(formula = y ~ x, data = dat[grp %in% 2:3, ])
  expect_true(object = all(is.na(x = coef(object = fit)[grp == 5L, ])))
  expect_equal(object = fit$one_step_forecasts[grp == 5L],
               expected = predict(object = reference, newdata = dat[grp == 5L, ]))
})

test_that(desc = "factor contrasts allow a NULL result when no window qualifies", code = {
  dat <- data.frame(y = 1:6, x = factor(x = 1:6))
  expect_warning(object = out <- roll_regres(formula = y ~ x, data = dat, width = 2L),
                 regexp = "No windows")
  expect_null(object = out)
})

test_that(desc = "unweighted coefficients agree with lm with and without optional outputs", code = {
  i <- seq_len(length.out = 15L)
  dat <- data.frame(x = sin(x = i), y = i + cos(x = i))
  width <- 6L
  for(rolling in c(TRUE, FALSE)){
    basic <- roll_regres(formula = y ~ x, data = dat, width = width, do_downdates = rolling)
    full <- roll_regres(formula = y ~ x, data = dat, width = width, do_downdates = rolling,
                        do_compute = c("vcov", "sigmas", "r.squareds", "1_step_forecasts"))
    expect_equal(object = coef(object = basic), expected = coef(object = full))
    for(end in width:nrow(x = dat)){
      start <- if(rolling) end - width + 1L else 1L
      reference <- lm(formula = y ~ x, data = dat[start:end, ])
      expect_equal(object = coef(object = basic)[end, ], expected = coef(object = reference))
    }
  }
})

test_that(desc = "wide rolling fits preserve the order of the QR rotations", code = {
  set.seed(seed = 192)
  x <- matrix(data = rnorm(n = 64L * 21L), nrow = 64L)
  x[, 1L] <- 1
  y <- rnorm(n = 64L)
  # Include a partial block and several complete blocks of columns.
  for (p in c(19L, 20L, 21L)) {
    design <- x[, seq_len(length.out = p)]
    fit <- roll_regres.fit(x = design, y = y, width = 48L, do_compute = "vcov")
    for (end in 48:64) {
      rows <- (end - 47L):end
      ref <- stats::lm.fit(x = design[rows, ], y = y[rows])
      variance <- sum(ref$residuals^2) / ref$df.residual
      expect_equal(object = fit$coefs[end, ], expected = unname(obj = ref$coefficients),
                   tolerance = 1e-11)
      expect_equal(object = fit$vcov[, , end],
                   expected = chol2inv(x = ref$qr$qr, size = p) * variance,
                   tolerance = 1e-11)
    }
  }
})

test_that(desc = "offsets retain fresh QR accuracy for nearly collinear columns", code = {
  i <- seq_len(length.out = 96L)
  a <- sin(x = i)
  delta <- 1e-5 * cos(x = 2 * i)
  x <- cbind(1, a, a + delta)
  off <- cos(x = i)
  y <- off + 2 * a + delta + 1e-5 * sin(x = 3 * i)
  fit <- roll_regres.fit(x = x, y = y, width = 48L, offset = off)
  errors <- vapply(X = 48:96, FUN = function(end) {
    rows <- (end - 47L):end
    ref <- stats::lm.fit(x = x[rows, ], y = y[rows], offset = off[rows])
    stopifnot(ref$rank == 3L)
    max(abs(x = fit$coefs[end, ] - ref$coefficients))
  }, FUN.VALUE = numeric(length = 1L))
  expect_lt(object = errors[1L], expected = 1e-12)
  expect_lt(object = max(errors[-1L]), expected = 1e-12)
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
