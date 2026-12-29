#include <R_ext/Applic.h>
#include "R_ext/RS.h" /* for e.g., `F77_CALL` macro */
#include "arma.h"
#include "BLAS_LINPACK.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <array>

inline double dot(const double *x, const double *y, const unsigned int p){
  double out = 0;
  for(unsigned int j = 0; j < p; ++j, ++x, ++y)
    out += *x * *y;
  return out;
}

/* class to keep track of indices when adding or removing observations */
class roll_cpp_indices {
  /* number of observations and window size */
  const std::size_t n, window;
  /* optional vector of group id for each observation */
  const arma::ivec *grp;
  /* is group indices supplied */
  const bool has_grp = grp, use_min_obs;
  /* optional minimum number of observations in first window */
  const std::size_t min_obs;

  /* move end one step. Either in terms of rows or the group id. The first
   * index is handled as a special case */
  void move_end(){
    const bool is_first_call = end_.idx < 1L;

    if(!has_grp){
      if(is_first_call)
        end_.idx = std::min(start_.idx + window, n);
      else
        ++end_.idx;

      return;
    }

#ifdef ROLL_DEBUG
    if(has_grp and (!start_.grp or !end_.grp))
      throw std::runtime_error("grp not set");
#endif

    auto &i = end_.idx;
    auto &e_grp = end_.grp;
    const bool use_min_obs_now =
      /* only done on the first call */
      use_min_obs and is_first_call;

    do {
      ++i;
      ++e_grp;
#ifdef ROLL_DEBUG
      if(i < n and *e_grp - *start_.grp < 0L)
        throw std::runtime_error("groups are not sorted");
#endif
    } while(
      /* not reached the end */
      i < n and
      /* the difference between the groups is too small */
      (is_first_call and *e_grp - *start_.grp  < (int)window) and
      /* we do not use the minimum number of observations as a criteria or
       * the minimum number of observations is not reached */
      (!use_min_obs_now or i - start_.idx < min_obs));

    /* may have to move the end index to the start of next group */
    while(i < n and *e_grp == *(e_grp - 1L)){
      ++i;
      ++e_grp;
    }
  }

public:
  /* struct that contains the current index and optional pointer to group
   * index */
  struct index {
    std::size_t idx;
    const int *grp;

    operator std::size_t() const {
      return idx;
    }

    index(std::size_t idx, int *grp): idx(idx), grp(grp) { }
    index(std::size_t idx): index(idx, nullptr) { }
  };

private:
  /* current start and end index */
  index start_, end_;

public:
  const index& start() const {
    return start_;
  }
  const index& end() const {
    return end_;
  }

  roll_cpp_indices
    (const std::size_t n, const std::size_t window, const arma::ivec *grp,
     const bool use_min_obs, const std::size_t min_obs):
    n(n), window(window), grp(grp), use_min_obs(use_min_obs), min_obs(min_obs),
    start_(0L), end_(0L)
  {
#ifdef ROLL_DEBUG
    if(grp and grp->n_elem < n)
      throw std::invalid_argument("invalid 'grp' size and 'n'");
#endif

    if(grp)
      end_.grp = start_.grp = grp->begin();

    move_end();
  }

  /* move start and end one step */
  void move(const bool do_move_start){
#ifdef ROLL_DEBUG
    if(end_.idx == n)
      throw std::logic_error("already at end");
#endif

    if(do_move_start){
      if(has_grp){
        std::size_t &i   = start_.idx;
        auto &grp = start_.grp;
        const int next_grp_min = *end_.grp - window + 1L;

        while (
            /* have not reached the end*/
            i < n and
            /* group have not changed sufficiently */
            *grp < next_grp_min){
          ++i;
          ++grp;
        }

      } else
        ++start_.idx;

#ifdef ROLL_DEBUG
      if(start_.idx >= n)
        throw std::runtime_error("start is after end index");
#endif
    }

    move_end();
  }
};

/* Does essentially as described in the LINPACK guide */
class roll_cpp_worker {
  using dptr = std::unique_ptr<double[]>;

  const arma::mat &X;
  arma::mat X_T;
  arma::vec origin;
  std::vector<int> shifted;
  const arma::vec &Y, &response;
  const double *offset;
  double level = 0.;
  arma::vec local_y;
  const arma::rowvec &sqrt_weights;
  const int n, p;
  arma::vec norm_bounds, diagonal_scale;

  dptr
    /* upper triangular R stored by rows */
    R     = dptr(new double[X_T.n_rows * X_T.n_rows]()),
    /* contains the first p elements of Q^\top y */
    z     = dptr(new double[p]()),
    /* Reuse the scratch row and Givens rotations across windows. */
    work  = dptr(new double[p]),
    s     = dptr(new double[p]),
    c     = dptr(new double[p]);

  /* square root of sum of squared errors */
  double ss_sqrt = 0.;
  double ss_sqrt_scale = 0.; // largest norm since the last recomputation

  void check_start_end
  (const std::size_t start, const std::size_t end)
  {
#ifdef ROLL_DEBUG
    if(start >= end or (int)end > n)
      throw std::invalid_argument("Invalid 'start' and/or 'stop'");
#endif
  }

public:
  roll_cpp_worker(const arma::mat &X, const arma::vec &Y,
                  const arma::rowvec &sqrt_weights,
                  std::size_t fit_end, const arma::vec &response, const double *offset)
    : X(X), X_T(X.head_rows(fit_end).t()), origin(X.n_cols, arma::fill::zeros),
      Y(Y), response(response), offset(offset), sqrt_weights(sqrt_weights), n(fit_end),
      p(X.n_cols), diagonal_scale(p)
  {
    if(p > 0 && !sqrt_weights.empty()){
      for(std::size_t i = 0; i < fit_end; ++i){
        if(sqrt_weights[i] == 0.)
          X_T.col(i).zeros();
        else
          X_T.col(i) *= sqrt_weights[i];
      }
      if(!Y.is_finite())
        Rcpp::stop("The weighted response must be finite.");
      if(!X_T.is_finite())
        Rcpp::stop("The weighted design must be finite.");
    }
    // Bound every window's column norms once, after weighting.
    norm_bounds = std::sqrt(n) * arma::max(arma::abs(X_T), 1);
  }

  bool centered() const { return !shifted.empty(); }

  // With an intercept, changing the origin of a predictor leaves the
  // fitted values unchanged. Keep one origin over many windows so rows
  // enter and leave in the same coordinates. Subtract before weighting.
  void choose_origins(std::size_t start, std::size_t end) {
    shifted.clear();
    for(int j = 1; j < p; ++j){
      double lo = std::numeric_limits<double>::infinity(), hi = -lo;
      for(std::size_t i = start; i < end; ++i){
        if(!sqrt_weights.empty() && sqrt_weights[i] == 0.)
          continue;
        lo = std::min(lo, X(i, j));
        hi = std::max(hi, X(i, j));
      }
      // A small range relative to the midpoint identifies predictors
      // such as timestamps. Leave constant columns to the rank check.
      const double mid = lo / 2 + hi / 2;
      const double next = lo < hi && hi - lo < 0.04 * std::abs(mid) ? mid : 0.;
      if(next != 0.)
        shifted.push_back(j);
      if(next == 0. && origin[j] == 0.)
        continue;
      origin[j] = next;
      // Rewrite the overlap from the original data, including columns
      // that have just reverted to their original coordinates.
      for(std::size_t i = start; i < end; ++i){
        const double scale = sqrt_weights.empty() ? 1. : sqrt_weights[i];
        X_T(j, i) = scale == 0. ? 0. : (X(i, j) - next) * scale;
      }
    }
  }

  bool center_new_rows(std::size_t start, std::size_t end) {
    for(int j : shifted)
      for(std::size_t i = start; i < end; ++i){
        const double scale = sqrt_weights.empty() ? 1. : sqrt_weights[i];
        if(scale == 0.)
          continue;
        const double delta = X(i, j) - origin[j];
        // Reconsider the origin after a level shift. This also keeps
        // |delta| <= |X(i,j)| so the original norm bounds remain valid.
        if(std::abs(delta) > 0.5 * std::abs(origin[j]))
          return false;
        X_T(j, i) = delta * scale;
      }
    return level == 0. || shift_response(start, end);
  }

  // Keep the response in the same coordinates for the entire life of
  // the factor. Restoring a large level in Q'y before the next rotation
  // would reintroduce cancellation in small slopes and residuals.
  double adjusted(std::size_t i) const {
    return response[i] - (offset ? offset[i] : 0.);
  }

  bool shift_response(std::size_t start, std::size_t end) {
    for(std::size_t i = start; i < end; ++i){
      const double scale = sqrt_weights.empty() ? 1. : sqrt_weights[i];
      if(scale == 0.){
        local_y[i] = 0.;
        continue;
      }
      const double delta = adjusted(i) - level;
      if(std::abs(delta) > 0.5 * std::abs(level))
        return false;
      local_y[i] = scale * delta;
    }
    return true;
  }

  const arma::vec &active_response() const {
    return level == 0. ? Y : local_y;
  }

  void factor_window(const std::size_t start, const std::size_t end, const int rows) {
    check_start_end(start, end);
    const int window_rows = end - start;
    level = 0.;
    if(centered()){
      std::size_t first = start;
      while(!sqrt_weights.empty() && sqrt_weights[first] == 0.)
        ++first;
      level = adjusted(first);
      if(level != 0.){
        local_y.set_size(n);
        if(!shift_response(start, end))
          level = 0.;
      }
    }
    const auto &active = active_response();
    arma::mat qr;
    arma::vec qty;
    if(rows == window_rows){
      qr = X_T.cols(start, end - 1).t();
      qty = active.subvec(start, end - 1);
    } else {
      // Match lm.wfit's row selection before applying the Householder reflections.
      arma::uvec positive_rows(rows);
      std::size_t j = 0;
      for(std::size_t i = start; i < end; ++i)
        if(sqrt_weights[i] > 0.)
          positive_rows[j++] = i;
      qr = X_T.cols(positive_rows).t();
      qty = active.elem(positive_rows);
    }
    if(p > 0){
      factor_first_window(qr.memptr(), rows, p, qty.memptr(), c.get());
      for(int j = 0; j < p; ++j){
        for(int i = 0; i <= j; ++i)
          R[static_cast<std::size_t>(i) * p + j] = qr(i, j);
        diagonal_scale[j] = std::abs(qr(j, j));
      }
      std::copy_n(qty.memptr(), p, z.get());
    }
    ss_sqrt = rows > p ? arma::norm(qty.tail(rows - p), 2) : 0.;
    ss_sqrt_scale = ss_sqrt;
  }

  // A small diagonal relative to the original column can indicate lost
  // rank. Compare slopes separately after projecting out the intercept.
  // A large predictor mean alone must not force a fresh solve every time.
  enum class condition { usable, fresh_solve, uncertain_rank };

  condition check_rank(bool intercept) const {
    constexpr double rank_tolerance = 1e-6, slope_tolerance = 1e-4;
    condition result = condition::usable;
    for(int col = 0; col < p; ++col){
      const double diagonal = std::abs(R[static_cast<std::size_t>(col) * p + col]);
      if(std::isfinite(diagonal) && diagonal > 2. * slope_tolerance * norm_bounds[col])
        continue;
      for(int i = 0; i <= col; ++i)
        work[i] = R[static_cast<std::size_t>(i) * p + col];
      arma::vec column(work.get(), col + 1, false);
      const double norm = arma::norm(column, 2);
      if(!(diagonal > rank_tolerance * norm))
        return condition::uncertain_rank;
      // Centering can make a predictor look estimable even when lm
      // drops it. Allow a 1% margin around its 1e-7 original-scale
      // cutoff. Wider margins force fresh solves for short full-rank trends.
      if(origin[col] != 0.){
        column[0] += origin[col] * R[0];
        if(!(diagonal > 1.01e-7 * arma::norm(column, 2)))
          result = condition::fresh_solve;
      }
      if(col > static_cast<int>(intercept) && diagonal <= slope_tolerance * norm){
        // With an intercept Q's first column spans sqrt(weights).
        if(!intercept || diagonal <= slope_tolerance * arma::norm(column.tail(col), 2))
          result = condition::fresh_solve;
      }
    }
    return result;
  }

  bool needs_refresh(bool intercept) const {
    const double tolerance = intercept ? 1e-2 : 1e-3;
    for(int col = 1; col < p; ++col){
      const double diagonal = std::abs(R[static_cast<std::size_t>(col) * p + col]);
      if(diagonal > 2. * tolerance * norm_bounds[col])
        continue;
      for(int i = 0; i <= col; ++i)
        work[i] = R[static_cast<std::size_t>(i) * p + col];
      const arma::vec column(work.get(), col + 1, false);
      if(diagonal <= tolerance * arma::norm(column, 2))
        return true;
    }
    return false;
  }

  void update
  (const std::size_t start, const std::size_t end)
  {
    check_start_end(start, end);

    update_rows(R.get(), p, X_T.colptr(start), active_response().memptr() + start, end - start,
                z.get(), ss_sqrt, c.get(), s.get(), work.get());
    ss_sqrt_scale = std::max(ss_sqrt_scale, ss_sqrt);
  }

  bool downdate
  (const std::size_t start, const std::size_t end)
  {
    check_start_end(start, end);

    return downdate_rows(R.get(), p, X_T.colptr(start), active_response().memptr() + start,
                         end - start, z.get(), ss_sqrt, c.get(), s.get(), work.get());
  }

  bool set_coef(double *out) const {
    const double cutoff = std::sqrt(std::numeric_limits<double>::epsilon());
    // Use DQRSL's descending subtraction order with contiguous rows.
    for(int i = p - 1; i >= 0; --i){
      const double *row = R.get() + static_cast<std::size_t>(i) * p;
      double value = z[i];
      // Opposing terms can cancel even when z[i] starts at zero.
      double peak = std::abs(value);
      for(int j = p - 1; j > i; --j){
        value -= row[j] * out[j];
        peak = std::max(peak, std::abs(value));
      }
      // A drop of half the significant digits can expose differences
      // between fused operations and lm's BLAS rounding. Refit this window.
      if((i != 0 || !centered()) && std::abs(value) < cutoff * peak)
        return false;
      out[i] = value / row[i];
    }
    return true;
  }

  bool restore_intercept(double *out) const {
    // A small original intercept is not evidence that a raw fit would
    // be better. The centered factor has already passed the rank checks.
    out[0] += level;
    for(int j : shifted)
      out[0] -= origin[j] * out[j];
    return std::isfinite(out[0]);
  }

  double predict(std::size_t i, const double *coef, double local_intercept) const {
    double value = local_intercept;
    for(int j = 1; j < p; ++j)
      value += (X(i, j) - origin[j]) * coef[j];
    return value + level;
  }

  // summary.lm adds the offset to fitted values and then subtracts it.
  // When this rounding matters, evaluate the centered fit on the response
  // scale. A second solve on raw timestamps can lose the gain in accuracy.
  double rounded_r_squared(std::size_t start, std::size_t end, const double *coef,
                           double local_intercept, const Rcpp::NumericVector &offsets,
                           const Rcpp::NumericVector &weights) const {
    arma::vec fitted(end - start), w(end - start);
    for(std::size_t i = start; i < end; ++i){
      w[i - start] = sqrt_weights.empty() ? 1. : weights[i];
      if(w[i - start] == 0.){
        fitted[i - start] = 0.;
        continue;
      }
      const double value = predict(i, coef, local_intercept);
      fitted[i - start] = (value + offsets[i]) - offsets[i];
    }
    // Subtract a fitted value first so a constant response has exactly
    // zero variation, including when some observations have zero weight.
    fitted -= fitted[w.index_max()];
    fitted -= arma::accu(w % fitted / arma::accu(w));
    const double mss = arma::dot(w, arma::square(fitted));
    return mss / (mss + get_ss());
  }

  void set_covariance(double *out, const double sigma_squared) const {
    const std::size_t size = static_cast<std::size_t>(p) * p;
    if(std::isnan(sigma_squared)){
      std::fill_n(out, size, R_NaN);
      return;
    }

    // Copy directly into the output in DPOTRI's original upper layout.
    // The lower path has a different rounding order on some BLAS builds.
    for(std::size_t col = 0; col < static_cast<std::size_t>(p); ++col)
      for(std::size_t row = 0; row <= col; ++row)
        out[row + col * p] = R[row * p + col];
    // Restore the original R before inversion. Adding a multiple of
    // the intercept changes only the first entry in each shifted column.
    for(int j : shifted)
      out[j * static_cast<std::size_t>(p)] += origin[j] * R[0];
    const int info = invert_crossproduct(out, p);
    if(info != 0)
      throw std::runtime_error("'dpotri' failed with code " + std::to_string(info));

    // Scale the upper triangle and copy it to the lower triangle.
    for(std::size_t col = 0; col < static_cast<std::size_t>(p); ++col)
      for(std::size_t row = 0; row <= col; ++row){
        const double value = sigma_squared * out[row + col * p];
        out[row + col * p] = value;
        out[col + row * p] = value;
      }
  }

  bool small_residual() const {
    // A large slope can obscure a small intercept, even if the caller
    // only requests coefficients. Use the same rule for all responses.
    constexpr double tolerance = 1e-6;
    // Keep the squared residual normal. Below the upper bound, overflow
    // of the fitted sum of squares implies that we need a refit.
    const double lower = std::sqrt(std::numeric_limits<double>::min());
    const double upper = tolerance * std::sqrt(std::numeric_limits<double>::max());
    if(ss_sqrt >= lower && ss_sqrt < upper)
      return get_ss() < tolerance * tolerance * fitted_sum_squares(false);

    // Squaring both norms could give 0 < 0 or Inf < Inf. Accumulate
    // the fitted norm with scaling and compare the norms directly.
    double fitted = 0.;
    for(int j = 0; j < p; ++j)
      fitted = std::hypot(fitted, z[j]);
    return fitted > 0. && ss_sqrt / fitted < tolerance;
  }

  void recover_factor(const std::size_t start, const std::size_t end,
                      const int rows, bool check_residual) {
    // A large decrease can amplify roundoff in the sum of squares, even
    // when the downdate succeeds. Roundoff can also dominate a small
    // residual norm across successive fits.
    constexpr double norm_drop_factor = 64.;
    // A shrinking predictor can leave roundoff in both the diagonal
    // and its column norm. Their ratio alone cannot detect lost rank.
    for(int j = 0; j < p; ++j){
      const double diagonal = std::abs(R[static_cast<std::size_t>(j) * p + j]);
      if(diagonal < diagonal_scale[j] / norm_drop_factor){
        factor_window(start, end, rows);
        return;
      }
      diagonal_scale[j] = std::max(diagonal_scale[j], diagonal);
    }
    if(ss_sqrt < ss_sqrt_scale / norm_drop_factor ||
       (check_residual && small_residual()))
      factor_window(start, end, rows);
  }

  double get_ss() const {
    return ss_sqrt * ss_sqrt;
  }

  double fitted_sum_squares(const bool intercept) const {
    const int first = intercept ? 1 : 0;
    // With an intercept, Q's first column spans sqrt(weights). Its
    // coordinate accounts for the weighted mean of the fitted values.
    return dot(z.get() + first, z.get() + first, p - first);
  }

  double fitted_norm() const {
    if(level == 0.)
      return std::sqrt(fitted_sum_squares(false));
    return std::hypot(z[0] + R[0] * level, std::sqrt(fitted_sum_squares(true)));
  }

  double r_squared(const bool intercept) const {
    if(intercept && p == 1)
      return 0.;
    const double mss = fitted_sum_squares(intercept);
    return mss / (mss + get_ss());
  }

};

//' @import Rcpp
//' @useDynLib rollRegres, .registration = TRUE
// [[Rcpp::export(rng = false)]]
Rcpp::List roll_cpp(
    const arma::mat &X, const arma::vec &Y, const int window,
    const bool do_compute_R_sqs,
    const bool do_compute_sigmas, const bool do_1_step_forecasts,
    arma::ivec grp, const bool use_grp, const bool do_downdates,
    const bool use_min_obs = false, const int min_obs = 0L,
    const bool do_compute_vcov = false,
    Rcpp::Nullable<Rcpp::NumericVector> weights = R_NilValue,
    const bool intercept = false,
    Rcpp::Nullable<Rcpp::NumericVector> offset = R_NilValue, const int fit_rows = -1){
  const std::size_t n = X.n_rows, p = X.n_cols, too_low = p * 2L;
  const std::size_t fit_end = fit_rows < 0 ? n : static_cast<std::size_t>(fit_rows);
  if(fit_end == 0 || fit_end > n)
    Rcpp::stop("Invalid number of rows for fitting.");
  const bool weighted = weights.isNotNull();
  const bool has_offset = offset.isNotNull();
  Rcpp::NumericVector w, offsets;
  arma::rowvec sqrt_weights;
  arma::vec adjusted_y;
  std::vector<std::size_t> positive_counts;
  if(has_offset){
    offsets = Rcpp::NumericVector(offset.get());
    if(static_cast<std::size_t>(offsets.size()) != n)
      Rcpp::stop("Supply one offset for each row.");
  }
  if(weighted){
    w = Rcpp::NumericVector(weights.get());
    if(static_cast<std::size_t>(w.size()) != n)
      Rcpp::stop("Supply one weight for each row.");
    positive_counts.resize(fit_end + 1);
    sqrt_weights.set_size(fit_end);
    adjusted_y.set_size(fit_end);
    for(std::size_t i = 0; i < fit_end; ++i){
      positive_counts[i + 1] = positive_counts[i] + (w[i] > 0.);
      sqrt_weights[i] = std::sqrt(w[i]);
      const double response = Y[i] - (has_offset ? offsets[i] : 0.);
      adjusted_y[i] = w[i] > 0. ? sqrt_weights[i] * response : 0.;
    }
  } else if(has_offset){
    adjusted_y.set_size(fit_end);
    for(std::size_t i = 0; i < fit_end; ++i)
      adjusted_y[i] = Y[i] - offsets[i];
  }
  const arma::vec &fit_y = weighted || has_offset ? adjusted_y : Y;

  /* initalize output */
  auto set_num_vec = [&](const bool not_empty){
    if(!not_empty)
      return Rcpp::NumericVector();
    Rcpp::NumericVector out(n);
    std::fill(out.begin(), out.end(), NA_REAL);
    return out;
  };
  Rcpp::IntegerVector ranks(n, NA_INTEGER), residual_df(n, NA_INTEGER);
  Rcpp::NumericMatrix out(p, n); // notice other order
  std::fill(out.begin(), out.end(), NA_REAL);

  Rcpp::NumericVector
    R_sqs              = set_num_vec(do_compute_R_sqs),
    sigmas             = set_num_vec(do_compute_sigmas),
    one_step_forecasts = set_num_vec(do_1_step_forecasts);

  Rcpp::NumericVector covariances;
  const std::size_t covariance_size = do_compute_vcov ? p * p : 0;
  if(do_compute_vcov){
    if(p > 0 && n > 0 && p > static_cast<std::size_t>(R_XLEN_T_MAX) / p / n)
      Rcpp::stop("The covariance array is too large.");
    covariances = Rcpp::NumericVector(covariance_size * n, NA_REAL);
    covariances.attr("dim") = Rcpp::IntegerVector::create(p, p, n);
  }

  /* define intermediates */
  bool is_first = true, do_warn = false;

  roll_cpp_indices idxs(fit_end, window, use_grp ? &grp : nullptr, use_min_obs, min_obs);

  std::size_t this_grp_start = -1L;

  std::unique_ptr<roll_cpp_worker> worker;
  bool use_rolling_fit = false;
  // With only one coefficient, a small residual cannot hide another
  // coefficient. Its accuracy still matters for variance and R-squared.
  const bool check_residual = p > 1 || do_compute_sigmas || do_compute_vcov ||
    (do_compute_R_sqs && !intercept);
  std::size_t last_check = 0;

  // Intercept-only fits return zero for R-squared without centering.
  const bool check_offset = has_offset && do_compute_R_sqs && !(intercept && p == 1);
  // Bound the offset norm using two consecutive blocks. Discard the
  // older maximum once all its rows have left the window.
  std::size_t block_end = 0;
  double previous_max = 0., current_max = 0.;

  /* compute values */
  for(std::size_t i = 0; i < fit_end; i = idxs.end()){
    const std::size_t old_start = idxs.start(), old_end = idxs.end();
    if(!is_first)
      idxs.move(do_downdates);
    const std::size_t start = idxs.start(), end = idxs.end();
    const std::size_t sample_size = end - start;
    const std::size_t positive_count = weighted ?
      positive_counts[end] - positive_counts[start] : sample_size;
    if(is_first){
      if(use_grp){
        /* need to find `this_grp_start` */
        int last_grp = grp[idxs.end() - 1L];
        this_grp_start = idxs.end() - 1L;
        while(this_grp_start > 0 && grp[this_grp_start - 1L] == last_grp)
          --this_grp_start;

      } else
        this_grp_start = idxs.end() - 1L;

      is_first = false;

    } else {
      this_grp_start = old_end;
    }

    if(!do_warn and sample_size < too_low)
      do_warn = true;

    if(check_offset){
      if(start >= block_end){
        previous_max = current_max;
        current_max = 0.;
        block_end = i;
      }
      for(std::size_t k = i; k < end; ++k){
        const double scale = weighted ? sqrt_weights[k] : 1.;
        current_max = std::max(current_max, scale * std::abs(offsets[k]));
      }
    }

    bool use_factor = false;
    if(positive_count > p && p > 0){
      if(!worker){
        if(has_offset && !weighted &&
           (!fit_y.is_finite() || !X.head_rows(fit_end).is_finite()))
          Rcpp::stop("The design and response used for fitting must be finite.");
        worker.reset(new roll_cpp_worker(X, fit_y, sqrt_weights, fit_end, Y,
                                         has_offset ? offsets.begin() : nullptr));
      }
      // Downdates can accumulate drift in a poorly conditioned factor.
      // Check uncentered factors every two window lengths. A shifted
      // factor can use the same local origin for four window lengths.
      const std::size_t interval = worker->centered() ? 4 : 2;
      if(start - last_check >= interval * sample_size){
        last_check = start;
        if(use_rolling_fit && (worker->centered() || worker->needs_refresh(intercept)))
          use_rolling_fit = false;
      }
      if(use_rolling_fit && worker->centered() && !worker->center_new_rows(old_end, end))
        use_rolling_fit = false;
      if(!use_rolling_fit){
        if(intercept){
          worker->choose_origins(start, end);
          last_check = start;
        }
        worker->factor_window(start, end, positive_count);
      } else {
        worker->update(old_end, end);
        if(old_start < start && !worker->downdate(old_start, start)){
          worker->factor_window(start, end, positive_count);
        } else
          worker->recover_factor(start, end, positive_count, check_residual);
      }
      const auto status = worker->check_rank(intercept);
      // Keep the factor for later windows if only the original-scale
      // rank or the separation between slopes needs a fresh solve.
      use_rolling_fit = status != roll_cpp_worker::condition::uncertain_rank;
      use_factor = status == roll_cpp_worker::condition::usable;
    } else
      use_rolling_fit = false;

    bool round_fitted = false;
    if(use_factor && check_offset && std::max(previous_max, current_max) > 0.){
      // summary.lm adds the offset back, then subtracts it before
      // centering. Use its calculation if rounding in either operation
      // can be significant relative to the response variation. Allow
      // moderate means and offsets. 2048 * epsilon is about 4.5e-13,
      // below the 1e-11 accuracy target for R-squared.
      const double total = worker->fitted_sum_squares(intercept) + worker->get_ss();
      const double bound = std::max(previous_max, current_max) * std::sqrt(positive_count);
      const bool safe = std::isfinite(total) &&
        std::max(bound, worker->fitted_norm()) <= 2048. * std::sqrt(total);
      round_fitted = !safe && worker->centered();
      use_factor = safe || round_fitted;
    }

    double *coefficients = out.begin() + this_grp_start * p;
    double *covariance = covariance_size ?
      covariances.begin() + this_grp_start * covariance_size : nullptr;
    double sigma = NA_REAL, r_squared = NA_REAL;
    int rank = p;
    double local_intercept = 0.;
    const bool centered = use_factor && worker->centered();
    if(use_factor){
      use_factor = worker->set_coef(coefficients);
      if(use_factor && centered){
        local_intercept = coefficients[0];
        use_factor = worker->restore_intercept(coefficients);
      }
      if(!use_factor){
        // The solve may have written some entries before detecting cancellation.
        std::fill_n(coefficients, p, NA_REAL);
        use_rolling_fit = false;
      }
    }
    if(use_factor){
      if(do_compute_sigmas || covariance){
        const double sigma_squared = worker->get_ss() / (positive_count - p);
        sigma = std::sqrt(sigma_squared);
        if(covariance)
          worker->set_covariance(covariance, sigma_squared);
      }
      if(do_compute_R_sqs)
        r_squared = round_fitted ?
          worker->rounded_r_squared(start, end, coefficients, local_intercept, offsets, w) :
          worker->r_squared(intercept);
    } else {
      // lm.wfit uses dqrls on just the positive-weight rows.
      int rows = positive_count, cols = p, responses = 1;
      rank = 0;
      arma::mat qr(rows, cols);
      arma::vec response(rows), residuals(rows), fitted(rows), window_weights(rows);
      arma::vec beta(cols), effects(rows), qraux(cols), work(2 * cols);
      std::vector<int> pivot(cols);
      std::iota(pivot.begin(), pivot.end(), 0);
      for(std::size_t i = start, j = 0; i < end; ++i){
        if(weighted && w[i] == 0.)
          continue;
        const double scale = weighted ? sqrt_weights[i] : 1.;
        qr.row(j) = scale * X.row(i);
        response[j] = fit_y[i];
        if(do_compute_R_sqs){
          window_weights[j] = weighted ? w[i] : 1.;
          fitted[j] = weighted ? Y[i] - (has_offset ? offsets[i] : 0.) : fit_y[i];
        }
        ++j;
      }
      residuals = response;
      if(rows && cols){
        if(!qr.is_finite() || !response.is_finite())
          Rcpp::stop("The design and response used for fitting must be finite.");
        double tolerance = 1e-7;
        F77_CALL(dqrls)(qr.memptr(), &rows, &cols, response.memptr(), &responses,
                        &tolerance, beta.memptr(), residuals.memptr(), effects.memptr(),
                        &rank, pivot.data(), qraux.memptr(), work.memptr());
        for(int j = 0; j < rank; ++j)
          coefficients[pivot[j]] = beta[j];
      }
      const double rss = arma::dot(residuals, residuals);
      const double variance = rss / (rows - rank);
      sigma = std::sqrt(variance);
      r_squared = 0.;
      if(do_compute_R_sqs && rank > static_cast<int>(intercept)){
        fitted -= residuals / arma::sqrt(window_weights);
        // summary.lm subtracts the offset from fitted values on the response scale.
        if(has_offset)
          for(std::size_t i = start, j = 0; i < end; ++i)
            if(!weighted || w[i] > 0.){
              fitted[j] = (fitted[j] + offsets[i]) - offsets[i];
              ++j;
            }
        if(intercept)
          fitted -= arma::accu(window_weights % fitted / arma::accu(window_weights));
        const double mss = arma::dot(window_weights, arma::square(fitted));
        r_squared = mss / (mss + rss);
      }
      if(covariance && rank > 0){
        arma::mat inverse = qr.submat(0, 0, rank - 1, rank - 1);
        const int info = invert_crossproduct(inverse.memptr(), rank);
        if(info != 0)
          throw std::runtime_error("'dpotri' failed with code " + std::to_string(info));
        for(int col = 0; col < rank; ++col)
          for(int row = 0; row <= col; ++row){
            const auto i = pivot[row], j = pivot[col];
            covariance[i + j * p] = covariance[j + i * p] = variance * inverse(row, col);
          }
      }
    }

    for(std::size_t k = this_grp_start; k < end; ++k){
      ranks[k] = rank;
      residual_df[k] = positive_count - rank;
      if(k != this_grp_start){
        std::copy_n(coefficients, p, out.begin() + k * p);
        if(covariance)
          std::copy_n(covariance, covariance_size, covariances.begin() + k * covariance_size);
      }
      if(do_compute_sigmas)
        sigmas[k] = sigma;
      if(do_compute_R_sqs)
        R_sqs[k] = r_squared;
    }

    if(do_1_step_forecasts && end < n && (positive_count > 0 || p == 0)){
      unsigned int next_i = idxs.end();
      int next_grp = grp[next_i];
      for(; next_i < n and grp[next_i] == next_grp; ++next_i){
        if(use_factor && centered){
          const double value = worker->predict(next_i, coefficients, local_intercept);
          if(std::isfinite(value)){
            one_step_forecasts[next_i] = value;
            continue;
          }
          // The next row can be far outside the window. Subtraction of
          // the origin can overflow even if the raw dot product is finite.
        }
        double prediction = 0.;
        for(std::size_t col = 0; col < p; ++col)
          if(!R_IsNA(coefficients[col]))
            prediction += coefficients[col] * X(next_i, col);
        one_step_forecasts[next_i] = prediction;
      }
    }
  }

  if(do_warn){
    /* see https://stackoverflow.com/a/24557819/5861244 and
     * github.com/boennecd/rollRegres/issues/2 */
    Rcpp::Function warning("warning");
    warning("low sample size relative to number of parameters");
  }

  Rcpp::List out_list;
  out = Rcpp::transpose(out);
  out_list["coefs"] = std::move(out);
  if(do_compute_sigmas)
    out_list["sigmas"] = std::move(sigmas);
  else
    out_list["sigmas"] = R_NilValue;

  if(do_compute_R_sqs)
    out_list["r.squareds"] = std::move(R_sqs);
  else
    out_list["r.squareds"] = R_NilValue;

  if(do_1_step_forecasts)
    out_list["one_step_forecasts"] = std::move(one_step_forecasts);
  else
    out_list["one_step_forecasts"] = R_NilValue;

  if(do_compute_vcov)
    out_list["vcov"] = std::move(covariances);

  out_list["rank"] = ranks;
  out_list["df.residual"] = residual_df;
  return out_list;
}


// [[Rcpp::export(name = ".find_chunks", rng = false)]]
Rcpp::List chunk(const arma::ivec grp, const unsigned int width,
                 const unsigned int min_obs){
  /* Idea: we make one pass through `grp`. We keep track of the number of
   *       observations, current chunk number, the current starting index, and
   *       whether we are about to set a new chunk */
  bool is_new_chunk = true;
  unsigned int nobs = 1L, chunk_n = 0, istart = 0, grp_start = 0;
  const arma::uword n = grp.n_elem;
  std::vector<int> grp_idx_start, grp_idx_stop, has_value_start;
  grp_idx_start  .reserve(n);
  grp_idx_stop   .reserve(n);
  has_value_start.reserve(n);

  const int *g = grp.begin();
  /* hopefully not a used group... */
  int cur_grp = std::numeric_limits<int>::min(), first_grp = *grp.begin();

  int const width_int{static_cast<int>(width)};
  bool has_window_length = false;
  for(unsigned int i = 0; i < grp.n_elem; ++g, ++i, ++nobs){
    bool is_new_grp = *g != cur_grp;
    has_window_length = has_window_length or *g - first_grp >= width_int - 1L;
    cur_grp = *g;
    if(is_new_grp){
      grp_start = i;

      /* need to update istart */
      const int *g1 = grp.begin() + istart;
      for(unsigned int j = istart; j <= i; ++j, ++g1){
        if(*g - *g1 < width_int){
          istart = j;
          break;
        } else
          --nobs; /* one less observation in the window */
      }
    }

    bool is_last = i == grp.n_elem - 1L,
      is_last_in_group = is_last || *g != *(g + 1L);
    if(!is_last_in_group or !has_window_length)
      continue;

    if(is_new_chunk && nobs >= min_obs){
      /* we have a new chunk */
      is_new_chunk = false;

      /* we need to set the values from istart and where those with values
       * start */
      ++chunk_n;
      has_value_start.push_back(grp_start + 1L);
      grp_idx_start.push_back(istart + 1L);

    } else if(!is_new_chunk && nobs < min_obs){
      /* need to find a new chunk */
      is_new_chunk = true;
      grp_idx_stop.push_back(grp_start);

    }

    if(!is_new_chunk && is_last){
      grp_idx_stop.push_back(i + 1L);

    }
  }

  return Rcpp::List::create(
    Rcpp::Named("grp_idx_start")   = Rcpp::wrap(grp_idx_start),
    Rcpp::Named("grp_idx_stop")    = Rcpp::wrap(grp_idx_stop),
    Rcpp::Named("has_value_start") = Rcpp::wrap(has_value_start));
}
