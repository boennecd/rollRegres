#include "BLAS_LINPACK.h"
#include "qr_updates.h"
#include "R_ext/Lapack.h"
#include "R_ext/Linpack.h"
#include <type_traits>

// For short rows, let the compiler unroll the triangular loops. Dispatch
// once per group. All sizes use the same arithmetic and storage.
template<class F>
static auto with_columns(int p, F run){
  switch(p){
    case 1: return run(std::integral_constant<int, 1>{});
    case 2: return run(std::integral_constant<int, 2>{});
    case 3: return run(std::integral_constant<int, 3>{});
    case 4: return run(std::integral_constant<int, 4>{});
    case 5: return run(std::integral_constant<int, 5>{});
    case 6: return run(std::integral_constant<int, 6>{});
    default: return run(p);
  }
}

void update_rows(double *r, int p, const double *x, const double *y,
                 std::size_t count, double *z, double &rho,
                 double *c, double *s, double *work){
  with_columns(p, [&](auto columns){
    for(std::size_t i = 0; i < count; ++i, x += p)
      rolling_qr::update(r, columns, x, z, y[i], rho, c, s, work);
  });
}

bool downdate_rows(double *r, int p, const double *x, const double *y,
                   std::size_t count, double *z, double &rho,
                   double *c, double *s, double *work){
  return with_columns(p, [&](auto columns){
    for(std::size_t i = 0; i < count; ++i, x += p){
      if(!rolling_qr::downdate(r, columns, x, z, y[i], rho, c, s, work))
        return false;
      // The product is sqrt(1 - leverage). Near unit leverage, rebuild.
      double product = 1.;
      for(int j = 0; j < columns; ++j)
        product *= c[j];
      if(product < 0.1)
        return false;
    }
    return true;
  });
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

double append_joint_row(double *r, double *row, int p, double *c, double *s){
  double rho = 1.;
  for(int j = 0; j < p; ++j, r += p){
    rolling_qr::givens(r[j], row[j], c[j], s[j]);
    if(r[j] < 0.){
      r[j] *= -1.;
      c[j] *= -1.;
      s[j] *= -1.;
    }
    rolling_qr::rotate_row(r + j + 1, row + j + 1, p - j - 1, c[j], s[j]);
    rho *= c[j];
  }
  return rho;
}

void rotate_responses(double *d, double *y, int p, const double *c, const double *s){
  for(int j = 0; j < p; ++j, d += p)
    rolling_qr::rotate_row(d, y, p, c[j], s[j]);
}
