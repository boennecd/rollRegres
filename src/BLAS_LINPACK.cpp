#include "BLAS_LINPACK.h"
#include <cstddef>
#include "R_ext/BLAS.h"
#include "R_ext/Lapack.h"
#include "R_ext/Linpack.h"

// Use the back substitution from DQRSL, which lm.fit uses for coefficients.
void solve_coefficients(const double *factor, int p, double *coef){
  const int stride = 1;
  for(int j = p - 1; j >= 0; --j){
    const double *column = factor + static_cast<std::size_t>(j) * p;
    coef[j] /= column[j];
    if(j > 0){
      const double scale = -coef[j];
      F77_CALL(daxpy)(&j, &scale, column, &stride, coef, &stride);
    }
  }
}

void factor_first_window(double *x, int rows, int cols, double *qty,
                         double *qraux){
  int no_pivot = 0, unused_pivot = 0;
  double unused = 0.;
  F77_CALL(dqrdc)(x, &rows, &rows, &cols, qraux, &unused_pivot, &unused,
                  &no_pivot);

  // Job 1000 only computes Q^T y. LINPACK permits y and qty to coincide.
  int job = 1000, info = 0;
  F77_CALL(dqrsl)(x, &rows, &rows, &cols, qraux, qty, &unused, qty,
                  &unused, &unused, &unused, &job, &info);
}

int invert_crossproduct(double *factor, int size){
  const char upper = 'U';
  int info = 0;
  F77_CALL(dpotri)(&upper, &size, factor, &size, &info FCONE);
  return info;
}
