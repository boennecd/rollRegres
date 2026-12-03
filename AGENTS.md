# Rolling model behavior

Match the results from `stats::lm()` on each window of the fitted design
matrix. For weighted fits, match each requested result, including coefficients,
standard errors, covariance, residual variance, R-squared, and forecasts.
Build the formula design matrix once so coefficient columns have the same
meaning across all windows.

# Numerical tests

Compare new rolling model behavior with a fresh `stats::lm()` fit on each
complete window. Use the same weights in each reference fit when applicable.
Treat R-squared as undefined when its denominator is zero. Weighted
R-squared can differ from `stats::lm()` when roundoff dominates that denominator.
Use `stats::lm.fit()` as a reference for low-level unweighted fits. When
testing nearly collinear predictors, verify full column rank in each reference
fit. Check the first window separately from subsequent windows to distinguish
initialization errors from update or downdate errors.

# Documentation

Use `stats::lm()` as the reference for model behavior. Document how the
package selects windows, aligns outputs, and differs from `stats::lm()`.
Link to `stats::lm()` for shared statistical definitions. Include implementation
details when they affect how callers use or interpret a result.
