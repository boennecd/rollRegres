# rollRegres 0.2.0

## Fitting models

* Use `weights` in `roll_regres()` or `roll_regres.fit()` to fit weighted
  least squares models. Rows with zero weight keep their window positions
  and count toward `min_obs`. Only rows with positive weights contribute
  to the fit.
* Both functions accept an `offset` argument. The formula interface adds
  this offset to any offsets in the formula.
* For short or singular windows, the fitter now returns the coefficients
  it can estimate and `NA` for aliased coefficients. Rolling windows must
  still meet `min_obs`. By default, this is twice the number of design
  matrix columns. Subsequent windows can recover full rank.
* Models without an intercept now use uncentered R-squared, as in
  `stats::lm()`. For a plain design matrix, put a column of ones first
  if the model has an intercept.

## Results and predictions

* Both functions now return a list of class `roll_regres`. Use
  `coef(object = fit)` or `fit$coefs` to get the coefficient matrix.
  If you saved a fit from an earlier version, refit the model to use
  the new methods.
* Use `predict(object = fit, newdata = data)` to get predictions from
  all fitted windows. Supply `window` to select one window per row.
  Use row numbers for ungrouped fits and group IDs for grouped fits.
* Include `"vcov"` in `do_compute` to compute coefficient covariance
  matrices. Use `vcov(object = fit)` to get the array or
  `vcov(object = fit, se = TRUE)` to get standard errors.
* Include `"rank"` and `"df.residual"` in `do_compute` to get the model
  rank and residual degrees of freedom for each window.
* One-step forecasts now use the preceding observed group's fit even
  when there are gaps in the group IDs.

## Performance and numerical accuracy

* Rolling and expanding fits subtract offsets from the response once and
  reuse the QR factor across windows. The fitter uses a fresh fit when
  nearly dependent slopes or rounding in R-squared can affect accuracy.
* Rolling models use the same checks for numerical drift with and without
  offsets. A large predictor mean alone no longer forces a fresh fit when
  the QR factor still has sufficient rank.
* For models with an intercept, the fitter can subtract a fixed value
  from predictors such as timestamps. This improves accuracy and avoids
  repeated fits on short windows. Coefficients and covariance matrices
  refer to the original predictors.
* The fitter stores the triangular QR factor by row to speed up updates
  for wide models. It scales the inputs to each Givens rotation before
  computing the new diagonal.
* The fitter rebuilds the QR factor when a diagonal entry or the residual
  norm drops sharply, or when removing a high-leverage observation makes
  the update unreliable. It also recomputes a fit after severe cancellation
  in back substitution.
* For nearly constant responses, the fitter checks for loss of precision
  in small slopes even when you request only coefficients.

# rollRegres 0.1.5 (submitted to CRAN)

* The package includes the R BLAS header directly. This fixes compilation on
  versions of R that no longer include it through the LINPACK header.
* Rolling regressions now retain valid coefficients when roundoff prevents a
  residual norm downdate. The fitter recomputes the norm when it is needed.
* The formula interface now passes `min_obs` to the fitter. Ungrouped fits
  accept a window width equal to the number of coefficients.
* The fitter reports an error if a fitted window has fewer rows than coefficients.
* The package uses the default C++ standard from R.

# rollRegres 0.1.4
* added missing char array length arguments to Fortran calls.
* fix an issue with the `group` argument when the first group(s) is ignored 
  there is a "hole" in the subsequent window. This previously caused a crash.

# rollRegres 0.1.3
* added ORCID and used `rng = false` in `Rcpp::export` attributes will have 
  reduced the computation time.

# rollRegres 0.1.2
* the c++ code has been re-written. It now does essentially as described in 
  the LINPACK user guide chapter 8 and 9. This is faster and more precise.

# rollRegres 0.1.1
* handle data sets with gaps
* add the option to require a minimum number of observations in a window
* output with groups have changed such that the first window max `grp` value will have 
at least `width - 1L` distance from `min(grp)` in `roll_regres` and 
`roll_regres.fit`
