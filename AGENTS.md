# Rolling model behavior

Keep rolling and expanding fits fast and accurate. Factor the first window
once. Update the QR factor as rows enter and downdate it as rows leave.
A weight, offset or optional output alone must not force a fresh fit for
every window. Document each numerical fallback and test the case it protects.

Match the results from `stats::lm()` on each window of the fitted design
matrix. Match each requested result, including coefficients,
standard errors, covariance, residual variance, R-squared, and forecasts.
Apply the same checks for rank and numerical drift with and without
offsets. Compare offset fits with fits on the adjusted response. Check
forecasts on the original response scale.
Build the formula design matrix once so coefficient columns have the same
meaning across all windows.

# Numerical tests

Compare new rolling model behavior with a fresh `stats::lm()` fit on each
complete window. Use the same weights and offsets in each reference fit.
For large time indices, also check slopes, forecasts and covariance against
an independent calculation in local coordinates. Compare rank on the
original design. A fresh fit can also lose accuracy on large timestamps.
Treat R-squared as undefined when its denominator is zero.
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

# Benchmarks

Use at least 5,000 updates after the first fit. With few updates, setup can
dominate the timing. Test 4, 20, and 100 design columns, including the
intercept. Time coefficients alone and all optional outputs together.
For each case, run both rolling windows (`do_downdates = TRUE`) and
expanding windows (`do_downdates = FALSE`). Test all four combinations
of weights and offsets. This gives 48 cases. Use `benchmark/compare.R`
to compare revisions on the same inputs.

Check that each ordinary case uses the expected updates and downdates.
For changes to the fitter, count initial factorizations, updates, downdates
and fresh fits with temporary counters. Investigate unexpected refits.
Remove the counters before timing. Compare accuracy with fresh fits and
report any loss of precision alongside the timings.
