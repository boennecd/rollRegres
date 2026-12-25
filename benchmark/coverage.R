# From the package root, run Rscript --vanilla benchmark/coverage.R
# Use an installed build. Keep the 20,000 refits out of routine package checks.
library(package = rollRegres)
set.seed(seed = 410)
width <- 40L
n <- width + 120L
x <- rnorm(n = n)
z <- 0.4 * x + rnorm(n = n)
mu <- 1 + 0.5 * x + 0.5 * z
design <- cbind(1, x, z)
fit <- roll_regres.fit(x = design, y = mu + rnorm(n = n), width = width,
                       do_compute = c("vcov", "sigmas"))
ids <- width:n
# The critical values depend on the design, weights and window boundaries.
# Draw calibration errors separately from the validation responses.
nsim <- formals(fun = getS3method(f = "confint", class = "roll_regres"))$nsim
set.seed(seed = 411)
calibrate <- function(simultaneous) {
  slope <- confint(object = fit, parm = "x", simultaneous = simultaneous)
  difference <- confint(object = fit, contrast = c(x = 1, z = -1),
                        simultaneous = simultaneous)
  cbind(slope = attr(x = slope, which = "critical"),
        difference = attr(x = difference, which = "critical"))
}
point <- calibrate(simultaneous = FALSE)
band <- calibrate(simultaneous = TRUE)
stopifnot(nrow(x = band) == 121L)
# Calculate errors from the fitter's covariance output. This independently
# checks the standardization used by the QR simulation in confint().
errors <- function(fit) {
  v <- vcov(object = fit)
  b <- coef(object = fit)[ids, , drop = FALSE]
  se <- sqrt(x = v[2L, 2L, ids])
  se_diff <- sqrt(x = v[2L, 2L, ids] + v[3L, 3L, ids] - 2 * v[2L, 3L, ids])
  abs(x = cbind(slope = (b[, 2L] - 0.5) / se,
                difference = (b[, 2L] - b[, 3L]) / se_diff))
}
set.seed(seed = 412)
trials <- 20000L
covered <- replicate(n = trials, expr = {
  refit <- roll_regres.fit(x = design, y = mu + rnorm(n = n), width = width,
                           do_compute = "vcov")
  e <- errors(fit = refit)
  cbind(last = e[121L, ] <= point[121L, ],
        pointwise_path = colSums(x = e > point) == 0L,
        simultaneous_path = colSums(x = e > band) == 0L)
})
rates <- apply(X = covered, MARGIN = 1:2, FUN = mean)
print(x = band[1L, ])
print(x = rates)
# For a continuous distribution F of maxima, F of the kth order statistic
# has a Beta(k, nsim + 1 - k) distribution. Its variance measures how
# coverage varies across calibration runs with the design held fixed.
k <- ceiling(x = 0.95 * (nsim + 1))
prob <- k / (nsim + 1)
calibration_sd <- sqrt(x = prob * (1 - prob) / (nsim + 2))
print(x = c(nsim = nsim, coverage_sd_percentage_points = 100 * calibration_sd))
# Include calibration uncertainty as well as validation uncertainty.
tolerance <- 4 * sqrt(x = 0.95 * 0.05 / trials + calibration_sd^2)
stopifnot(all(abs(x = rates[, "last"] - 0.95) < tolerance),
          all(abs(x = rates[, "simultaneous_path"] - 0.95) < tolerance),
          all(rates[, "pointwise_path"] < 0.95 - tolerance))
