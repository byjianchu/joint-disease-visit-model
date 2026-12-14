library(Rcpp)

Rcpp::sourceCpp(code='
#include <Rcpp.h>
using namespace Rcpp;

static inline int idx_rule(double t, const NumericVector& b) {
  int idx = 0;
  for (int i = 0; i < b.size(); ++i) {
    if (t <= b[i]) {
      idx = i - 1;
      break;
    }
  }
  if (idx < 0) idx = 0;
  return idx;
}

static inline double cum_piecewise(double s,
                                   const NumericVector& alpha,
                                   const NumericVector& b) {
  const int K = alpha.size();
  double acc = 0.0;

  for (int k = 0; k < K; ++k) {
    double L = b[k];
    double R = b[k + 1];

    if (s <= L) break;

    double right = std::min(s, R);
    if (right > L) acc += alpha[k] * (right - L);

    if (s <= R) break;
  }

  return acc;
}

// [[Rcpp::export]]
double l_obs_cpp_naive(const List& data_fit,
                       const NumericVector& theta_pwc,
                       const NumericVector& phi,
                       const NumericVector& b1,
                       const NumericVector& b2,
                       const int K1,
                       const int K2,
                       const int p1,
                       const double c_val,
                       const double T_split,
                       const NumericVector& gl_x,
                       const NumericVector& gl_w,
                       const NumericVector& lag_x,
                       const NumericVector& lag_w) {

  const int m = data_fit.size();
  double total_loglik = 0.0;

  NumericVector alpha1 = theta_pwc[Range(0, K1 - 1)];
  NumericVector beta1  = theta_pwc[Range(K1, K1 + p1 - 1)];

  const double phi1 = phi[0];
  const double phi0 = phi[1];

  const int n_leg = gl_x.size();
  const int n_lag = lag_x.size();
  for (int ii = 0; ii < m; ++ii) {
    List obs = data_fit[ii];

    NumericVector z1 = obs["Z1"];
    NumericVector v  = obs["V.keep"];
    NumericVector r  = obs["R.keep"];

    const int n_v = v.size();
    if (n_v <= 0) {
      total_loglik += std::log(1e-300);
      continue;
    }

    double dot1 = 0.0;
    for (int j = 0; j < p1; ++j) {
      dot1 += z1[j] * beta1[j];
    }
    const double exp_dot1 = std::exp(dot1);

    auto L_at_t = [&](double t) -> double {
      int idx1 = idx_rule(t, b1);

      double h0_t = alpha1[idx1];
      if (h0_t <= 0.0) return 0.0;

      double H0_t = cum_piecewise(t, alpha1, b1);
      double f_val = h0_t * exp_dot1 * std::exp(-H0_t * exp_dot1);

      double log_term2 = 0.0;

      for (int j = 0; j < n_v; ++j) {
        int delta = (t <= v[j]) ? 1 : 0;
        double rr = r[j];

        if (rr == 1.0) {
          log_term2 += (delta == 1) ? std::log(phi1) : std::log(1.0 - phi0);
        } else {
          log_term2 += (delta == 1) ? std::log(1.0 - phi1) : std::log(phi0);
        }
      }

      return f_val * std::exp(log_term2);
    };

    const double v_last = v[n_v - 1];

    double previous = 0.0;
    double a = 0.0;

    for (int seg = 0; seg < n_v; ++seg) {
      double b = v[seg];
      double mid = 0.5 * (a + b);
      double half = 0.5 * (b - a);

      double seg_sum = 0.0;
      for (int j = 0; j < n_leg; ++j) {
        double x = mid + half * gl_x[j];
        double wj = half * gl_w[j];
        seg_sum += wj * L_at_t(x);
      }

      previous += seg_sum;
      a = b;
    }

    double cut = v_last + T_split;

    double extra = 0.0;
    {
      double mid = 0.5 * (v_last + cut);
      double half = 0.5 * (cut - v_last);
      for (int j = 0; j < n_leg; ++j) {
        double x = mid + half * gl_x[j];
        double wj = half * gl_w[j];
        extra += wj * L_at_t(x);
      }
    }

    double tail = 0.0;
    for (int j = 0; j < n_lag; ++j) {
      double t = lag_x[j] + cut;
      tail += lag_w[j] * L_at_t(t) * std::exp(lag_x[j]);
    }

    total_loglik += std::log(previous + extra + tail + 1e-300);
  }

  return total_loglik;
}
')

l.obs <- function(theta.pwc, phi, data.fit, b1, b2) {
  l_obs_cpp_naive(
    data_fit = data.fit,
    theta_pwc = theta.pwc,
    phi = phi,
    b1 = b1,
    b2 = b2,
    K1 = K1,
    K2 = K2,
    p1 = p1,
    c_val = c,
    T_split = 2 * c,
    gl_x = gl_base$x,
    gl_w = gl_base$w,
    lag_x = cc.lag$x,
    lag_w = cc.lag$w
  )
}
