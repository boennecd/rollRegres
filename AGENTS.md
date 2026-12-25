# Rolling model behavior

Match the results from `stats::lm()` on each window of the fitted design
matrix. Match each requested result, including coefficients,
standard errors, covariance, residual variance, R-squared, and forecasts.
Build the formula design matrix once so coefficient columns have the same
meaning across all windows.

# Numerical tests

Compare new rolling model behavior with a fresh `stats::lm()` fit on each
complete window. Use the same weights in each reference fit when applicable.
Treat R-squared as undefined when its denominator is zero.
R-squared can differ from `stats::lm()` when roundoff dominates that denominator.
Use `stats::lm.fit()` as a reference for low-level unweighted fits. When
testing nearly collinear predictors, verify full column rank in each reference
fit. Check the first window separately from subsequent windows to distinguish
initialization errors from update or downdate errors.

## Which numerical problems affect each output?

Use this list to select regression tests. Add a row when you isolate a
new failure. Record the input, the affected output, the window type and
an independent check. Keep a small example in the test suite. Put large
reproductions in `benchmark/`.

Rolling fits add and remove rows. Expanding fits only add rows. Test both
with unit and unequal precision weights when weights can change the case.
File names below refer to `tests/testthat/` unless a path starts with
`benchmark/`.

| Difficult input | Windows | Output to check | Reference or reproduction |
| --- | --- | --- | --- |
| Response near 1e12 with changes of order 1e-3 | Both | Check each small slope separately, with and without residual statistics. | Fresh `lm()` at each endpoint in `test_transposed.R`. |
| Nearly exact fit, tiny or huge predictor scale, or opposing terms in back substitution | Both | Coefficients, rank and residual scale. Squared norms can underflow or overflow. | Orthogonal noise and rescaled fits in `test_transposed.R`. |
| Long uncentered time index and short windows | Rolling | Slope and next forecast can drift while rank stays constant. | Check analytical slopes in `test_transposed.R` and `benchmark/test-precision.R` (issue #29). |
| One large residual leaves | Rolling | Check residual variance, `vcov()` and standard errors after the drop. | Fresh residual sums of squares in `test_vcov.R`. |
| Last informative row leaves, or a zero-weight row replaces it | Rolling | Check rank loss, aliased columns, forecasts and recovery. | Compare QR pivots in `test_transposed.R` and `test_weights.R`. |
| Zero residual degrees of freedom or zero response variation | Both | Check undefined variance, covariance and R-squared separately. | See `test_vcov.R` and `test_weights.R`. A supplied common scale can still define a joint block at full rank. |
| One row carries almost all the information in a direction | Both on entry, rolling on exit | Check off-diagonal joint blocks across the transition, even if marginal variances agree. | The spike in `test_joint.R` multiplies one predictor by a large factor. Check leverage on both sides. |
| Predictors in different units (1e12 and 1e-12) | Both | Joint blocks must transform with the inverse column scales. A raw condition number can be misleading. | Compare with the original units in `test_joint.R`. |
| Gradual growth or decay of a single predictor, width 96 | Rolling | Growth causes cancellation in joint blocks. Decay amplifies errors in transformed responses even with condition number one. | Check lag 95 for `exp(0.3 * i)` and its reciprocal in `test_joint.R`. |
| Overlap, gaps, tied group IDs or skipped rank-deficient fits | Rolling | Joint block orientation and zeros outside the overlap. | Compare padded influence matrices in `test_joint.R`. |
| Nested full-rank windows | Expanding | Each cross-block equals the later covariance at the same scale. | Check against independent unit perturbations in `test_joint.R`. |
| Overlap with unequal and zero weights | Both | Check the simultaneous critical value for known and estimated scales. Reuse each row's error across windows. | Refit shared noise with `lm.fit()` in `test_confint.R`. Run `benchmark/coverage.R` for whole-path coverage over 120 rolling updates. |

For joint covariance, fix one common error scale. A fresh QR fit to the
weighted design gives the map from independent unit errors to coefficients.
Pad this map with zeros outside the window. Multiply two maps with
`tcrossprod()` to check a cross-block. Divide each entry error by the
product of the two reference standard deviations. Check both orientations.
For nearly dependent columns, distinguish loss of accuracy in a fresh fit
from additional error due to the recurrence. A joint matrix can be
singular even with full rank in every window.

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
expanding windows (`do_downdates = FALSE`), each with and without weights.
Use `benchmark/compare.R` to compare revisions on the same inputs.

Use `benchmark/joint.R` for the extra cost of joint covariance after a fit.
Report the selected endpoints and result size. At width 256, all rolling
blocks for 5,001 endpoints and 100 columns need about 93 GiB. The script
selects every 16th endpoint for that case. Use `benchmark/compare.R --joint`
to compare the original outputs with PR #28.
