# rollRegres 0.1.7

* Use `predict()` for predictions from all fitted windows or select one window per row.
* Supply `offset` in either fit interface. Request `"rank"` and `"df.residual"`
  in `do_compute` for row-aligned window statistics.
* Use `weights` in either fit interface to fit weighted least squares.
  Weighted fits follow `stats::lm()` for coefficients, residual standard
  deviations, R-squared, covariance, and standard errors. Forecasts use the
  original predictor values.
* Zero-weight observations keep their window positions and count toward
  `min_obs`. Only positive-weight observations contribute to a weighted fit.
* Fits honor formula offsets and use uncentered R-squared for models without
  an intercept. Singular windows return aliased coefficients and the next
  window can recover full rank.
* Grouped forecasts use the preceding observed group's fit across gaps in
  group IDs.
* Rolling and expanding fits store the QR factor by rows to speed up updates
  for wide models. Rolling fits rebuild it after a sharp drop in a diagonal
  entry or when removing a high-leverage observation makes a downdate
  unreliable. When back substitution detects severe cancellation, the
  fitter recomputes that window even if only coefficients are requested.
* Requesting residual statistics no longer changes the coefficients for
  nearly constant responses. The fitter also checks for small residuals
  when computing coefficients alone.

# rollRegres 0.1.6

* Use `do_compute = "vcov"` to compute coefficient covariance matrices for
  rolling and expanding windows. Use `vcov(fit)` to get the covariance array
  or `vcov(fit, se = TRUE)` to get the standard errors.
* Use `coef(fit)` to get the coefficient matrix from either fit interface.
* When the residual norm drops sharply, the fitter recomputes the QR
  decomposition to reduce roundoff from a large residual leaving the window.

# rollRegres 0.1.5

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
