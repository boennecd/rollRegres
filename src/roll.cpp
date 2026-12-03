#include <R_ext/Applic.h>
#include "R_ext/RS.h" /* for e.g., `F77_CALL` macro */
#include "arma.h"
#include "BLAS_LINPACK.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <sstream>
#include <array>

static constexpr int i_one = 1L;
static constexpr double d_one = 1;
static constexpr char C_L = 'L', C_U = 'U', C_N = 'N';

extern "C" {
  void F77_NAME(dchud)(
      double*, const int*, const int*, const double*, double*, const int*,
      const int*, const double*, double*,
      double*, double*);
  void F77_NAME(dchdd)(
      double*, const int*, const int*, const double*, double*, const int*,
      const int*, const double*, double*, double*, double*, int*);
}

/* see https://stats.stackexchange.com/a/72215/81865 */
inline double
  update_sse(const double x, double &sse, unsigned int &t, double &x_bar){
    t += 1L;
    double e_t = x - x_bar;
    x_bar += e_t / t;
    sse += e_t * (x - x_bar);
    return sse;
}

/* TODO: assume that the reverse is also stable */
inline double
  downdate_sse(const double x, double &sse, unsigned int &t, double &x_bar){
    double e_t = x - x_bar;
    /* TODO: large number minus small number -- likely not good */
    x_bar = (t / (t - 1.)) * x_bar -  x / (t - 1.);
    sse -= e_t * (x - x_bar);
    t -= 1L;
    return sse;
  }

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

  arma::mat X_T;
  const arma::vec &Y;
  const std::vector<std::size_t> &positive_counts;
  const int n, p;

  dptr
    /* upper triangular factor of the design matrix */
    R     = dptr(new double[X_T.n_rows * X_T.n_rows]()),
    /* contains the first p elements of Q^\top y */
    z     = dptr(new double[p]()),
    /* needed in Fortran calls */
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
                  const std::vector<std::size_t> &positive_counts, std::size_t fit_end)
    : X_T(X.head_rows(fit_end).t()), Y(Y), positive_counts(positive_counts), n(fit_end), p(X.n_cols)
  {
    if(p > 0 && !sqrt_weights.empty()){
      for(std::size_t i = 0; i < fit_end; ++i){
        if(sqrt_weights[i] == 0.)
          X_T.col(i).zeros();
        else
          X_T.col(i) *= sqrt_weights[i];
      }
      if(!X_T.is_finite())
        Rcpp::stop("The weighted design must be finite.");
    }
  }

  void factor_window(const std::size_t start, const std::size_t end) {
    check_start_end(start, end);
    const int window_rows = end - start;
    const int rows = positive_counts.empty() ? window_rows :
      positive_counts[end] - positive_counts[start];
    arma::mat qr;
    arma::vec qty;
    if(rows == window_rows){
      qr = X_T.cols(start, end - 1).t();
      qty = Y.subvec(start, end - 1);
    } else {
      // Match lm.wfit's row selection before applying the Householder reflections.
      arma::uvec positive_rows(rows);
      std::size_t j = 0;
      for(std::size_t i = start; i < end; ++i)
        if(positive_counts[i + 1] > positive_counts[i])
          positive_rows[j++] = i;
      qr = X_T.cols(positive_rows).t();
      qty = Y.elem(positive_rows);
    }
    if(p > 0){
      factor_first_window(qr.memptr(), rows, p, qty.memptr(), c.get());
      for(int j = 0; j < p; ++j)
        std::copy_n(qr.colptr(j), j + 1,
                    R.get() + static_cast<std::size_t>(j) * p);
      std::copy_n(qty.memptr(), p, z.get());
    }
    ss_sqrt = rows > p ? arma::norm(qty.tail(rows - p), 2) : 0.;
    ss_sqrt_scale = ss_sqrt;
  }

  bool has_full_rank() const {
    // Test the diagonal against the original column norm, as in lm's QR.
    // Use a wider cutoff to send borderline cases to a fresh pivoted fit.
    constexpr double rank_guard = 1e-6;
    for(int col = 0; col < p; ++col){
      const double *column = R.get() + static_cast<std::size_t>(col) * p;
      double max_entry = 0.;
      for(int row = 0; row <= col; ++row)
        max_entry = std::max(max_entry, std::abs(column[row]));
      if(!(std::abs(column[col]) > rank_guard * std::sqrt(col + 1.) * max_entry))
        return false;
    }
    return true;
  }

  void update
  (const std::size_t start, const std::size_t end)
  {
    check_start_end(start, end);

    const double *X_t_p, *y_p;
    unsigned int k;

    for(k = start, X_t_p = X_T.begin() + start * p, y_p = Y.memptr() + start;
        k < end; ++k, X_t_p += p, ++y_p)
      F77_CALL(dchud)(
          R.get(), &p, &p, X_t_p,
          z.get(), &p, &i_one, y_p, &ss_sqrt, &c[0], &s[0]);
    ss_sqrt_scale = std::max(ss_sqrt_scale, ss_sqrt);
  }

  bool downdate
  (const std::size_t start, const std::size_t end, const bool weighted)
  {
    check_start_end(start, end);

    const double *X_t_p, *y_p;
    unsigned int k;
    int info;

    for(k = start, X_t_p = X_T.begin() + start * p, y_p = Y.memptr() + start;
        k < end; ++k, X_t_p += p, ++y_p){
      F77_CALL(dchdd)(
          R.get(), &p, &p, X_t_p,
          z.get(), &p, &i_one, y_p, &ss_sqrt, &c[0], &s[0], &info);

      // With info = -1, R still describes the window before the row removal.
      // With info = 1, dchdd updated R and z, so we can compute the coefficients.
      // Roundoff can prevent the residual norm downdate near an exact fit.
      // dchdd then sets ss_sqrt to -1, which requests a fresh factorization
      // if the caller needs the residual norm.
      if(info < 0)
        return false;
      // The product of cosines is sqrt(1 - leverage). Near unit leverage,
      // roundoff can hide a loss of rank or leave an inaccurate factor.
      if(weighted && std::accumulate(c.get(), c.get() + p, 1.,
                                     [](double a, double b){ return a * b; }) < 0.1)
        return false;
    }
    return true;
  }

  void set_coef(double *out) {
    /* copy first elements of Q^\top y */
    for(int j = 0; j < p; ++j)
      *(out + j) = z[j];

    dtrsm(
      &C_L, &C_U, &C_N, &C_N, &p, &i_one, &d_one, R.get(), &p,
      out, &p);
  }

  void set_covariance(double *out, const double sigma_squared) const {
    const std::size_t size = static_cast<std::size_t>(p) * p;
    if(std::isnan(sigma_squared)){
      std::fill_n(out, size, R_NaN);
      return;
    }

    // DPOTRI overwrites the factor. Keep R for later window updates.
    std::copy_n(R.get(), size, out);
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

  void recover_residual_norm(const std::size_t start, const std::size_t end,
                             const bool weighted) {
    // A large decrease can amplify roundoff in the sum of squares, even
    // when the downdate succeeds. Roundoff can also dominate a small
    // residual norm across successive weighted fits.
    constexpr double norm_drop_factor = 64.;
    constexpr double relative_cutoff_squared = 1e-12;
    if(ss_sqrt < ss_sqrt_scale / norm_drop_factor ||
       (weighted && get_ss() < relative_cutoff_squared * fitted_sum_squares(false)))
      factor_window(start, end);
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

  double weighted_r_squared(const bool intercept) const {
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
  const bool has_offset = weighted && offset.isNotNull();
  const bool compute_residual_norm =
    weighted || do_compute_R_sqs || do_compute_sigmas || do_compute_vcov;
  Rcpp::NumericVector w, offsets;
  arma::rowvec sqrt_weights;
  arma::vec weighted_y;
  std::vector<std::size_t> positive_counts;
  if(weighted){
    w = Rcpp::NumericVector(weights.get());
    if(static_cast<std::size_t>(w.size()) != n)
      Rcpp::stop("Supply one weight for each row.");
    positive_counts.resize(fit_end + 1);
    for(std::size_t i = 0; i < fit_end; ++i)
      positive_counts[i + 1] = positive_counts[i] + (w[i] > 0.);
    if(has_offset){
      offsets = Rcpp::NumericVector(offset.get());
      if(static_cast<std::size_t>(offsets.size()) != n)
        Rcpp::stop("Supply one offset for each row.");
    } else {
      sqrt_weights.set_size(fit_end);
      weighted_y.set_size(fit_end);
      for(std::size_t i = 0; i < fit_end; ++i){
        sqrt_weights[i] = std::sqrt(w[i]);
        weighted_y[i] = sqrt_weights[i] * Y[i];
      }
      if(!weighted_y.is_finite())
        Rcpp::stop("The weighted response must be finite.");
    }
  }

  /* initalize output */
  auto set_num_vec = [&](const bool not_empty){
    if(!not_empty)
      return Rcpp::NumericVector();
    Rcpp::NumericVector out(n);
    std::fill(out.begin(), out.end(), NA_REAL);
    return out;
  };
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
  double y_bar = 0., ss_tot = 0.;
  unsigned int t = 0L;

  roll_cpp_indices idxs(fit_end, window, use_grp ? &grp : nullptr, use_min_obs, min_obs);

  std::size_t this_grp_start = -1L;

  std::unique_ptr<roll_cpp_worker> worker;
  bool use_rolling_fit = false;

  /* compute values */
  for(std::size_t i = 0; i < fit_end; i = idxs.end()){
    const std::size_t old_start = idxs.start(), old_end = idxs.end();
    if(!is_first)
      idxs.move(do_downdates);
    const std::size_t start = idxs.start(), end = idxs.end();
    const std::size_t sample_size = end - start;
    const std::size_t positive_count = weighted ?
      positive_counts[end] - positive_counts[start] : sample_size;
    if(!weighted && sample_size < p)
      throw std::invalid_argument("window has " + std::to_string(sample_size) +
                                  " rows for " + std::to_string(p) + " coefficients");

    const bool unweighted_r_squared = do_compute_R_sqs && !weighted;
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

      if(unweighted_r_squared)
        while(t < sample_size)
          update_sse(Y[t], ss_tot, t, y_bar);

    } else {
      this_grp_start = old_end;
      if(unweighted_r_squared){
        for(std::size_t k = old_end; k < end; ++k)
          update_sse(Y[k], ss_tot, t, y_bar);
        for(std::size_t k = old_start; k < start; ++k)
          downdate_sse(Y[k], ss_tot, t, y_bar);
      }
    }

    if(!do_warn and sample_size < too_low)
      do_warn = true;

    if(!weighted || (!has_offset && positive_count > p && p > 0)){
      if(!worker)
        worker.reset(new roll_cpp_worker(X, weighted ? weighted_y : Y, sqrt_weights,
                                         positive_counts, fit_end));
      if(!use_rolling_fit)
        worker->factor_window(start, end);
      else {
        worker->update(old_end, end);
        if(old_start < start && !worker->downdate(old_start, start, weighted)){
          if(!weighted)
            throw std::runtime_error("'dchdd' failed with code -1");
          worker->factor_window(start, end);
        } else if(compute_residual_norm)
          worker->recover_residual_norm(start, end, weighted);
      }
      use_rolling_fit = !weighted || worker->has_full_rank();
    } else
      use_rolling_fit = false;

    double *coefficients = out.begin() + this_grp_start * p;
    double *covariance = covariance_size ?
      covariances.begin() + this_grp_start * covariance_size : nullptr;
    double sigma = NA_REAL, r_squared = NA_REAL;
    if(use_rolling_fit){
      worker->set_coef(coefficients);
      if(do_compute_sigmas || covariance){
        const double sigma_squared = positive_count == p ? R_NaN :
          worker->get_ss() / (positive_count - p);
        sigma = std::sqrt(sigma_squared);
        if(covariance)
          worker->set_covariance(covariance, sigma_squared);
      }
      if(do_compute_R_sqs)
        r_squared = weighted ? worker->weighted_r_squared(intercept) :
          (ss_tot - worker->get_ss()) / ss_tot;
    } else {
      // lm.wfit uses dqrls on just the positive-weight rows.
      int rows = positive_count, cols = p, responses = 1, rank = 0;
      arma::mat qr(rows, cols);
      arma::vec response(rows), residuals(rows), fitted(rows), window_weights(rows);
      arma::vec beta(cols), effects(rows), qraux(cols), work(2 * cols);
      std::vector<int> pivot(cols);
      std::iota(pivot.begin(), pivot.end(), 0);
      for(std::size_t i = start, j = 0; i < end; ++i){
        if(w[i] == 0.)
          continue;
        const double scale = std::sqrt(w[i]);
        qr.row(j) = scale * X.row(i);
        window_weights[j] = w[i];
        fitted[j] = Y[i] - (has_offset ? offsets[i] : 0.);
        response[j] = scale * fitted[j];
        ++j;
      }
      residuals = response;
      if(rows && cols){
        if(!qr.is_finite() || !response.is_finite())
          Rcpp::stop("The weighted design and response must be finite.");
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
            if(w[i] > 0.){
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
