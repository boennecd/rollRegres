// SPDX-License-Identifier: GPL-2.0-only
// This C++ port uses the rollRegres package license (GPL-2).
// Based on LINPACK DCHUD and DCHDD by G. W. Stewart (1978), public
// domain in the United States, with bounds fixes by Madeleine Thompson.
// https://www.netlib.org/linpack/dchud.f
// https://www.netlib.org/linpack/dchdd.f
#ifndef ROLLREGRES_QR_UPDATES_H
#define ROLLREGRES_QR_UPDATES_H

#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <cstddef>

// Single-response QR updates. Store the upper triangle R by rows,
// equivalently the lower triangle R' in BLAS column-major storage.
// The caller supplies independent p-element buffers x, z, c, s and work.
namespace rolling_qr {
inline void rotate(double &a, double &b, double c, double s) {
  const double tmp = c * a + s * b;
  b = c * b - s * a;
  a = tmp;
}

// Each rotation acts on two disjoint contiguous segments.
#if defined(__GNUC__) || defined(__clang__)
#define ROLLREGRES_RESTRICT __restrict__
#else
#define ROLLREGRES_RESTRICT
#endif
inline void rotate_row(double *ROLLREGRES_RESTRICT a, double *ROLLREGRES_RESTRICT b,
                       int n, double c, double s) {
  for(int j = 0; j < n; ++j)
    rotate(a[j], b[j], c, s);
}
#undef ROLLREGRES_RESTRICT

// DROTG for an entering row. Only the diagonal and rotation survive.
// Defer to BLAS if squaring could overflow or lose relative precision.
inline void givens(double &a, double b, double &c, double &s) {
  const double scale = std::max(std::abs(a), std::abs(b));
  if(!(scale >= 1e-150 && scale <= 1e150)) {
    F77_CALL(drotg)(&a, &b, &c, &s);
    return;
  }
  const double sign = std::abs(a) > std::abs(b) ? a : b;
  const double r = std::copysign(std::sqrt(a * a + b * b), sign);
  c = a / r;
  s = b / r;
  a = r;
}

template<class Size>
inline void update(double *r, Size columns, const double *x, double *z, double y,
                   double &rho, double *c, double *s, double *work) {
  const int p = columns;
  std::copy_n(x, p, work);
  for(int i = 0; i < p; ++i) {
    double *row = r + static_cast<std::size_t>(i) * p;
    if(p <= 6)
      givens(row[i], work[i], c[i], s[i]);
    else
      F77_CALL(drotg)(row + i, work + i, c + i, s + i);
    rotate_row(row + i + 1, work + i + 1, p - i - 1, c[i], s[i]);
    rotate(z[i], y, c[i], s[i]);
  }
  if(y != 0. && rho >= 0.) {
    // Match DCHUD's scaling except when the sum itself would overflow.
    const double scale = std::abs(y) + rho;
    if(std::isfinite(scale)) {
      const double a = y / scale, b = rho / scale;
      rho = scale * std::sqrt(a*a + b*b);
    } else
      rho = std::hypot(y, rho);
  }
}

// Return false if removing x would destroy the factor. A negative rho
// requests a fresh residual norm even when the factor remains usable.
template<class Size>
inline bool downdate(double *r, Size columns, const double *x, double *z, double y,
                     double &rho, double *c, double *s, double *work) {
  const int p = columns;
  // Solve R' s = x. Accumulate each dot product in increasing row order.
  std::fill_n(work, p, 0.);
  for(int i = 0; i < p; ++i) {
    const double *row = r + static_cast<std::size_t>(i) * p;
    s[i] = (x[i] - work[i]) / row[i];
    for(int j = i + 1; j < p; ++j)
      work[j] += row[j] * s[i];
  }
  const int one = 1;
  const double norm = F77_CALL(dnrm2)(&p, s, &one);
  if(!(norm < 1.))
    return false;

  double alpha = std::sqrt(1. - norm*norm);
  for(int i = p - 1; i >= 0; --i) {
    // Match the implicit single-precision scale in dchdd.f.
    const double scale = static_cast<float>(alpha + std::abs(s[i]));
    const double a = alpha / scale, b = s[i] / scale;
    const double length = std::sqrt(a*a + b*b);
    c[i] = a / length;
    s[i] = b / length;
    alpha = scale * length;
  }

  // The rotations run upwards through each column of R.
  std::fill_n(work, p, 0.);
  for(int i = p - 1; i >= 0; --i) {
    double *row = r + static_cast<std::size_t>(i) * p;
    rotate_row(work + i, row + i, p - i, c[i], s[i]);
  }
  for(int i = 0; i < p; ++i) {
    z[i] = (z[i] - s[i] * y) / c[i];
    y = c[i] * y - s[i] * z[i];
  }
  if(!(std::abs(y) <= rho))
    rho = -1.;
  else if(y != 0.) {
    const double ratio = y / rho;
    rho *= std::sqrt(1. - ratio*ratio);
  }
  return true;
}
} // namespace rolling_qr
#endif
