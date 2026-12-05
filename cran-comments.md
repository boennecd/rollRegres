## New version submission

CRAN archived rollRegres 0.1.4 for incorrect use of R headers.
Version 0.1.5 includes `R_ext/BLAS.h` for `dtrsm` and uses `R_ext/Linpack.h` for the first window's QR factorization.

## Test environments

The local Ubuntu check reported zero errors, zero warnings, and two notes.

- **Archive**. The incoming check listed the archive record for version 0.1.4.
- **Compiler flag**. The Ubuntu build of R supplies `-mno-omit-leaf-frame-pointer`.
- **Spelling**. The maintainer also reported false positives in the spelling check of `DESCRIPTION`.

The sanitizer checks reported no sanitizer diagnostics. Valgrind reported zero errors.

**Test environment**

- Ubuntu 24.04.5 LTS x86_64, R 4.6.2, GCC and GNU Fortran 13.3.0.
  `R CMD check --as-cran` reported **Archive** and **Compiler flag**.
- Ubuntu 26.04.1 x86_64, R 4.5.3, 4.6.2, and R-devel, GCC 15.2.0.
  Each check used `--as-cran --no-manual` with incoming checks disabled.
  Zero errors, warnings, or notes.
- macOS Tahoe 26.7.2 arm64, R 4.6.2, Apple Clang 21.0.0 and GNU Fortran 14.2.0.
  Windows Server x64 (build 26100), R 4.6.2, GCC 14.3.0.
  Both checks used `--as-cran --no-manual` with incoming checks disabled.
  Zero errors, warnings, or notes.
- Fedora 44 x86_64, R-devel, GCC 16.2.1 with `-fsanitize=address,undefined,bounds-strict`.
  The check used `--as-cran --no-manual --no-build-vignettes` and reported `OK`.
- Ubuntu 26.04.1 x86_64, R-devel, Clang 23.1.6.
  The combined ASan and UBSan check and the separate UBSan check used
  `--no-manual --no-stop-on-test-error`. Both reported `OK`.
- Fedora 44 x86_64, R-devel, GCC 16.2.1, Valgrind 3.27.1.
  The check used `--no-manual --use-valgrind --no-stop-on-test-error` and reported `OK`.
- Windows win-builder (R release and oldrelease) and macOS Sequoia on Apple M1.
  The maintainer reported **Archive** and **Spelling** collectively for the additional checks.
