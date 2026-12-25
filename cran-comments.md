## New version submission

Version 0.2.0 adds observation weights, offsets, predictions, and coefficient
covariance matrices for rolling and expanding linear models.

CRAN archived rollRegres 0.1.4 on 2023-09-18 for incorrect use of headers.
The package now includes `R_ext/BLAS.h` directly for BLAS declarations.

## Test environments

**Debian GNU/Linux 13, x86_64, R 4.5.0, GCC and GNU Fortran 14.2.0**

`R CMD check --as-cran rollRegres_0.2.0.tar.gz` reported zero errors, zero
warnings, and one note. The incoming check listed the archive record.
The local check skipped the online clock check.
