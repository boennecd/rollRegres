#include "arma.h"
#include "BLAS_LINPACK.h"
#include <deque>

namespace {
// Rows of R are contiguous in rt. Use a positive diagonal so two ways of
// factoring the same union give the same coordinates for its responses.
void factor(const arma::mat &x, int start, int end, arma::mat &q, arma::mat &rt) {
  arma::mat r;
  if(!arma::qr_econ(q, r, x.rows(start, end - 1)))
    Rcpp::stop("Cannot factor the window design.");
  rt = r.t();
  for(arma::uword j = 0; j < rt.n_cols; ++j) {
    if(rt(j,j) < 0.) {
      rt.col(j) *= -1.;
      q.col(j) *= -1.;
    }
  }
}

struct rotations {
  arma::vec c, s, gain;

  explicit rotations(int p): c(p), s(p), gain(p) {}

  // Append a row. The product of cosines is sqrt(1 - leverage) in
  // the enlarged design. Compute it without subtracting nearly equal values.
  double append(arma::mat &rt, arma::vec row) {
    return append_joint_row(rt.memptr(), row.memptr(), c.n_elem, c.memptr(), s.memptr());
  }

  bool prepare(const arma::mat &rt, const arma::vec &row,
               const arma::mat &scaled_inverse) {
    arma::mat enlarged = rt;
    const double rho = append(enlarged, row);
    if(!(rho >= 0.1)) return false;
    // Conditioning was checked after column normalization. An unscaled
    // reciprocal-condition test would reject a mere change of units.
    arma::vec a;
    if(!arma::solve(a, arma::trimatl(rt), row,
                    arma::solve_opts::fast + arma::solve_opts::no_approx))
      return false;
    gain = scaled_inverse * (rho * a);
    return gain.is_finite();
  }
};

// For an earlier window t, b = sigma R_t^{-1} Q_t', restricted to its
// own rows. For the current window s, d = b Q_s and cov = b B_s' where
// rows outside either window are implicitly zero.
struct anchor {
  int start, end;
  arma::mat b, d, cov;

  void rebuild(int left, const arma::mat &q, const arma::mat &current) {
    const auto overlap = b.cols(left - start, end - start - 1);
    d = overlap * q.head_rows(end - left);
    cov = overlap * current.head_cols(end - left).t();
  }

  void advance(int leaving, const rotations &in, const rotations &out,
               const arma::mat &inverse, bool resolve, arma::vec &y) {
    const int p = d.n_rows;
    // The entering row lies outside t, so its artificial responses are zero.
    y.zeros();
    rotate_responses(d.memptr(), y.memptr(), p, in.c.memptr(), in.s.memptr());
    if(!resolve) cov += y * in.gain.t();

    // Undo the addition of the departing row to the new window. Use
    // the fresh R of that window rather than downdating a second factor.
    y = b.col(leaving - start);
    for(int j = 0; j < p; ++j) {
      double *col = d.colptr(j);
      for(int k = 0; k < p; ++k) {
        col[k] = (col[k] - out.s[j] * y[k]) / out.c[j];
        y[k] = out.c[j] * y[k] - out.s[j] * col[k];
      }
    }
    if(resolve) cov = d * inverse.t();
    else cov -= y * out.gain.t();
  }
};

bool well_conditioned(const arma::mat &rt) {
  // A change of column units alone should not trigger a restart.
  arma::mat scaled = rt;
  for(arma::uword j = 0; j < rt.n_rows; ++j)
    scaled.row(j) /= arma::norm(rt.row(j), 2);
  return arma::rcond(arma::trimatl(scaled)) >= 1e-5;
}
}

// [[Rcpp::export(rng = false)]]
Rcpp::List joint_cpp(const arma::mat &x, Rcpp::IntegerVector starts,
                     Rcpp::IntegerVector ends, bool rolling, double sigma) {
  const int p = x.n_cols, m = ends.size();
  if(p < 1 || starts.size() != m)
    Rcpp::stop("Invalid joint covariance design.");
  Rcpp::List result(m);
  std::deque<anchor> active;
  arma::mat q, rt, previous, prior_inverse;
  rotations in(p), out(p);
  arma::vec y(p), peak(p), low(p);
  int last = 0, left = 0;
  bool safe = false;
  for(int s = 0; s < m; ++s) {
    Rcpp::checkUserInterrupt();
    const int start = starts[s] - 1, end = ends[s];
    if(start < left || end <= last || end > static_cast<int>(x.n_rows) ||
       end - start < p || (!rolling && start != 0))
      Rcpp::stop("Invalid window boundaries.");
    // A row used only for forecasting can overflow when weighted.
    // Check each newly included row once, across the selected windows.
    if(!x.rows(std::max(start, last), end - 1).is_finite())
      Rcpp::stop("Non-finite weighted design in a selected window.");
    const int width = end - start;
    if(rolling || !s) {
      factor(x, start, end, q, rt);
    } else {
      for(int k = last; k < end; ++k)
        in.append(rt, x.row(k).t());
    }
    arma::mat inverse;
    if(!arma::inv(inverse, arma::trimatl(rt)))
      Rcpp::stop("Singular window in joint covariance.");
    inverse = inverse.t();
    inverse *= sigma;
    // For nested windows the cross-block equals the later diagonal.
    while(!active.empty() && active.front().end <= start) active.pop_front();
    const int count = active.size() + 1;
    Rcpp::NumericVector blocks = Rcpp::no_init(static_cast<R_xlen_t>(p) * p * count);
    blocks.attr("dim") = Rcpp::IntegerVector::create(p, p, count);
    double *dest = blocks.begin();
    const arma::mat diagonal = inverse * inverse.t();
    if(!diagonal.is_finite()) Rcpp::stop("Non-finite joint covariance.");
    if(rolling) {
      arma::mat b = inverse * q.t();
      const bool current_safe = well_conditioned(rt);
      // Even if each leverage is moderate, a long run of shrinking
      // columns can amplify errors in d. Track changes since the last
      // reconstruction in both directions, independently of the fresh QR.
      bool stable_scale = s > 0;
      for(int j = 0; stable_scale && j < p; ++j)
        stable_scale = rt(j,j) >= peak[j] / 64. && rt(j,j) / 64. <= low[j];
      // Reconstruct after jumps, difficult transitions and every width
      // steps. Reapply the triangular inverse every p steps to limit drift
      // in small cross-blocks even when both endpoint factors are accurate.
      const bool update = stable_scale && safe && current_safe && start == left + 1 &&
        end == last + 1 && s % width != 0 &&
        in.prepare(previous, x.row(last).t(), prior_inverse) &&
        out.prepare(rt, x.row(left).t(), inverse);
      for(int j = 0; j < p; ++j) {
        peak[j] = update ? std::max(peak[j], rt(j,j)) : rt(j,j);
        low[j] = update ? std::min(low[j], rt(j,j)) : rt(j,j);
      }
      for(auto &a : active) {
        if(update) a.advance(left, in, out, inverse, s % p == 0, y);
        else a.rebuild(start, q, b);
        if(!a.cov.is_finite()) Rcpp::stop("Non-finite cross-window covariance.");
        dest = std::copy(a.cov.begin(), a.cov.end(), dest);
      }
      active.push_back({start, end, std::move(b), inverse, diagonal});
      previous = std::move(rt);
      prior_inverse = std::move(inverse);
      safe = current_safe;
    }
    std::copy(diagonal.begin(), diagonal.end(), dest);
    result[s] = blocks;
    left = start;
    last = end;
  }
  return result;
}
