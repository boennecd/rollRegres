// SPDX-License-Identifier: GPL-2.0-only
// This C++ port is distributed under the rollRegres package license, GPL-2.
// Derived from LINPACK DCHUD and DCHDD by G. W. Stewart (1978), public
// domain in the United States, with bounds fixes by Madeleine Thompson.
// https://www.netlib.org/linpack/dchud.f
// https://www.netlib.org/linpack/dchdd.f
#ifndef ROLLREGRES_QR_UPDATES_H
#define ROLLREGRES_QR_UPDATES_H

#include <algorithm>
#include <cmath>
#include <cstddef>

// Single-response versions for the rolling fitter. R is a column-major
// p by p upper triangular factor, p > 0. The buffers x, z, c and s each
// contain p doubles. The caller provides separate storage for each buffer.
// The original Fortran routines remain available to the test wrappers.
namespace rolling_qr {
constexpr int block = 4;

inline void rotate(double &a, double &b, double c, double s) {
  const double tmp = c * a + s * b;
  b = c * b - s * a;
  a = tmp;
}

// Add one row to the upper triangular factor and the transformed response.
inline void update(double *r, int p, const double *x, double *z, double y,
                   double &rho, double *c, double *s) {
  const std::size_t stride = p;
  // Process the short block first so each inner panel loop has fixed size.
  for(int last = (p - 1) % block + 1; last <= p; last += block) {
    const int first = std::max(0, last - block);
    const int size = last - first;
    double work[block];
    std::copy_n(x + first, size, work);
    for(int i = 0; i < first; ++i)
      for(int k = 0; k < block; ++k)
        rotate(r[i + (first+k)*stride], work[k], c[i], s[i]);
    for(int k = 0; k < size; ++k) {
      const int j = first + k;
      double *column = r + j * stride;
      for(int i = first; i < j; ++i)
        rotate(column[i], work[k], c[i], s[i]);
      // Preserve the DROTG sign convention. Scale before squaring.
      const double a = column[j], b = work[k];
      const double dominant = std::abs(a) > std::abs(b) ? a : b;
      if(b == 0.) {
        c[j] = 1.;
        s[j] = 0.;
      } else {
        const double left = a / dominant, right = b / dominant;
        const double radius = dominant * std::sqrt(left*left + right*right);
        c[j] = a / radius;
        s[j] = b / radius;
        column[j] = radius;
      }
    }
  }
  for(int i = 0; i < p; ++i)
    rotate(z[i], y, c[i], s[i]);
  if(y != 0. && rho >= 0.) {
    const double scale = std::abs(y) + rho;
    const double a = y / scale, b = rho / scale;
    rho = scale * std::sqrt(a*a + b*b);
  }
}

// Remove a row. A negative result leaves R unchanged. A positive result
// indicates a valid factor but a residual norm that needs recomputation.
inline int downdate(double *r, int p, const double *x, double *z, double y,
                    double &rho, double *c, double *s) {
  const std::size_t stride = p;
  // Solve transpose(R) * s = x. If any entry has magnitude >= 1,
  // the downdate must fail. Only norms below one enter the rotations.
  double squared = 0.;
  for(int j = 0; j < p; ++j) {
    const double *column = r + j * stride;
    double sum = 0.;
    for(int i = 0; i < j; ++i)
      sum += column[i] * s[i];
    s[j] = (x[j] - sum) / column[j];
    squared += s[j] * s[j];
  }
  const double norm = std::sqrt(squared);
  if(!(norm < 1.))
    return -1;

  double alpha = std::sqrt(1. - norm*norm);
  for(int i = p - 1; i >= 0; --i) {
    // norm < 1 ensures alpha >= sqrt(1 - nextafter(1,0)^2).
    // These rotations operate on a unit vector. They need no rescaling.
    const double length = std::sqrt(alpha*alpha + s[i]*s[i]);
    c[i] = alpha / length;
    s[i] /= length;
    alpha = length;
  }
  // Process the short block first so each inner panel loop has fixed size.
  for(int last = (p - 1) % block + 1; last <= p; last += block) {
    const int first = std::max(0, last - block);
    const int size = last - first;
    double work[block] = {};
    for(int k = 0; k < size; ++k) {
      const int j = first + k;
      double *column = r + j * stride;
      for(int i = j; i >= first; --i)
        rotate(work[k], column[i], c[i], s[i]);
    }
    for(int i = first - 1; i >= 0; --i)
      for(int k = 0; k < block; ++k)
        rotate(work[k], r[i + (first+k)*stride], c[i], s[i]);
  }
  for(int i = 0; i < p; ++i) {
    z[i] = (z[i] - s[i] * y) / c[i];
    y = c[i] * y - s[i] * z[i];
  }
  if(!(std::abs(y) <= rho)) {
    rho = -1.;
    return 1;
  }
  if(y != 0.) {
    const double ratio = y / rho;
    rho *= std::sqrt(1. - ratio*ratio);
  }
  return 0;
}
} // namespace rolling_qr
#endif
