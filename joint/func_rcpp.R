library(Rcpp)

Rcpp::sourceCpp(code='
#include <Rcpp.h>
#include <algorithm>
using namespace Rcpp;

// Helper: cumulative piecewise-constant baseline function
static inline double cum_piecewise(double s,
                                   const NumericVector& alpha,
                                   const NumericVector& br) {
  const int K = alpha.size();
  double acc = 0.0;
  for (int k = 0; k < K; ++k) {
    double L = br[k];
    double R = br[k+1];
    double right = std::min(s, R);
    if (right > L) acc += alpha[k] * (right - L);
    if (s <= R) break; // Subsequent intervals do not contribute
  }
  return acc;
}

// Helper: baseline function value at time t
static inline double piece_height(double t,
                                  const NumericVector& alpha,
                                  const NumericVector& br) {
  const int K = alpha.size();
  for (int k = 0; k < K; ++k) {
    if (t <= br[k+1]) return alpha[k];
  }
  return alpha[K-1]; // Fallback for numerical safety
}

static inline int count_ge(const NumericVector& x, const double t) {
  return x.end() - std::lower_bound(x.begin(), x.end(), t);
}

// [[Rcpp::export]]
NumericVector L_com_one_cpp(const NumericVector& t_vec,     // Vector of integration points
                            const NumericVector& Z1,        // Disease onset covariates (length p1)
                            const NumericVector& Z2,        // Visit process covariates (length p2-1)
                            const NumericVector& V_keep,    // tested visits
                            const IntegerVector& R_keep,    // Corresponding test results (0/1)
                            const NumericVector& V_visit,   // full visits through the observation window
                            const NumericVector& theta_pwc, // c(alpha1(K1), beta1(p1), alpha2(K2), beta2(p2))
                            const NumericVector& phi,       // c(Se, Sp)
                            const NumericVector& b1,        // Disease baseline breakpoints (K1+1)
                            const NumericVector& b2,        // Visit baseline breakpoints (K2+1)
                            const int K1,
                            const int p1,
                            const int K2,
                            const int p2,
                            const double c_val) {
  const int n_t = t_vec.size();
  const int n_test = V_keep.size();
  const int n_visit = V_visit.size();

  // Extract model parameters
  // theta_pwc = [ alpha1(K1), beta1(p1), alpha2(K2), beta2(p2) ]
  NumericVector alpha1 = theta_pwc[ Range(0, K1-1) ];
  NumericVector beta1  = theta_pwc[ Range(K1, K1 + p1 - 1) ];
  NumericVector alpha2 = theta_pwc[ Range(K1 + p1, K1 + p1 + K2 - 1) ];
  NumericVector beta2  = theta_pwc[ Range(K1 + p1 + K2, theta_pwc.size() - 1) ];

  // The last element of beta2 is the effect of disease onset on the log visit rate (gamma); the remaining elements are covariate coefficients
  double beta2_time = beta2[p2 - 1];             // Scalar
  NumericVector beta2_cov = (p2 > 1)
    ? beta2[ Range(0, p2 - 2) ]                   // Length p2-1
    : NumericVector(0);

  const double Se = phi[0];
  const double Sp = phi[1];

  const double first_v = (n_visit > 0) ? V_visit[0] : 0.0;
  double w = first_v + c_val;

  // Precompute covariate linear predictors
  double xb1 = 0.0;
  for (int j = 0; j < p1; ++j) xb1 += Z1[j] * beta1[j];

  double xb2 = 0.0;
  for (int j = 0; j < beta2_cov.size(); ++j) xb2 += Z2[j] * beta2_cov[j];
  const double exp_xb1 = std::exp(xb1);
  const double exp_xb2 = std::exp(xb2);
  const double exp_beta2_time = std::exp(beta2_time);
  const double log_Se = std::log(Se);
  const double log_1mSe = std::log(1.0 - Se);
  const double log_Sp = std::log(Sp);
  const double log_1mSp = std::log(1.0 - Sp);
  double sum_log_lam0_visit = 0.0;
  for (int j = 0; j < n_visit; ++j) {
    sum_log_lam0_visit += std::log(piece_height(V_visit[j], alpha2, b2));
  }

  NumericVector out(n_t);

  for (int it = 0; it < n_t; ++it) {
    const double t = t_vec[it];

    // Disease onset component: log f_T(t) = log h0(t) + xb1 - H0(t)*exp(xb1)
    double H0_t = cum_piecewise(t, alpha1, b1);
    double h0_t = piece_height(t, alpha1, b1);
    double log_f = std::log(h0_t) + xb1 - H0_t * exp_xb1;

    // Diagnostic test component: log L_Y(t)
    double log_LY = 0.0;
    for (int j = 0; j < n_test; ++j) {
      const bool post = (t <= V_keep[j]); // 1(T <= V_j)
      if (R_keep[j] == 1) {
        log_LY += post ? log_Se : log_1mSp;
      } else {
        log_LY += post ? log_1mSe : log_Sp;
      }
    }

    // Cumulative visit rate: Lam(w given t), accounting for disease onset at t
    // Lam0(s) = ∫_0^s λ0_V(u) du
    double Lam0_t = cum_piecewise(t, alpha2, b2);
    double Lam0_w = cum_piecewise(w, alpha2, b2);
    double Lam_val;
    if (t >= w) {
      // The entire integration interval precedes disease onset
      Lam_val = Lam0_w * exp_xb2;
    } else {
      Lam_val = (Lam0_t + (Lam0_w - Lam0_t) * exp_beta2_time) * exp_xb2;
    }

    // Product of visit rates on the log scale
    double log_prod_lam = sum_log_lam0_visit + n_visit * xb2 +
      beta2_time * count_ge(V_visit, t);

    // Combine the three likelihood components on the log scale
    double log_L = log_f + log_LY + (-Lam_val + log_prod_lam);
    out[it] = std::exp(log_L);
  }

  return out;
}

// Complete-data likelihood for one individual at a given disease onset time
static inline double complete_likelihood_one(
    const double t,
    const NumericVector& Z1,
    const NumericVector& Z2,
    const NumericVector& V_keep,
    const IntegerVector& R_keep,
    const NumericVector& V_visit,
    const NumericVector& alpha1,
    const NumericVector& beta1,
    const NumericVector& alpha2,
    const NumericVector& beta2_cov,
    const double beta2_time,
    const double xb1,
    const double xb2,
    const double exp_xb1,
    const double exp_xb2,
    const double exp_beta2_time,
    const double Lam0_w,
    const double sum_log_lam0_visit,
    const double log_Se,
    const double log_1mSe,
    const double log_Sp,
    const double log_1mSp,
    const double Se,
    const double Sp,
    const NumericVector& b1,
    const NumericVector& b2,
    const double w) {

  double H0_t = cum_piecewise(t, alpha1, b1);
  double h0_t = piece_height(t, alpha1, b1);
  double log_f = std::log(h0_t) + xb1 - H0_t * exp_xb1;

  double log_LY = 0.0;
  for (int j = 0; j < V_keep.size(); ++j) {
    const bool post = (t <= V_keep[j]);
    if (R_keep[j] == 1) {
      log_LY += post ? log_Se : log_1mSp;
    } else {
      log_LY += post ? log_1mSe : log_Sp;
    }
  }

  double Lam0_t = cum_piecewise(t, alpha2, b2);
  double Lam_val;
  if (w <= t) {
    Lam_val = Lam0_w * exp_xb2;
  } else {
    Lam_val = (Lam0_t + (Lam0_w - Lam0_t) * exp_beta2_time) * exp_xb2;
  }

  double log_prod_lam = sum_log_lam0_visit + V_visit.size() * xb2 +
    beta2_time * count_ge(V_visit, t);

  return std::exp(log_f + log_LY - Lam_val + log_prod_lam);
}

// Individual observed-data log-likelihood using Gauss-Legendre quadrature
// and analytical integration beyond the observation window
// [[Rcpp::export]]
double l_obs_one_cpp(const List& obs,
                     const NumericVector& theta_pwc,
                     const NumericVector& phi,
                     const NumericVector& b1,
                     const NumericVector& b2,
                     const int K1,
                     const int p1,
                     const int K2,
                     const int p2,
                     const double c_val,
                     const NumericVector& leg_x,
                     const NumericVector& leg_w) {

  NumericVector Z1 = obs["Z1"];
  NumericVector Z2 = obs["Z2"];
  NumericVector V_keep = obs["V.keep"];
  IntegerVector R_keep = as<IntegerVector>(obs["R.keep"]);
  NumericVector V_visit = obs.containsElementNamed("V.visit")
    ? as<NumericVector>(obs["V.visit"])
    : V_keep;

  const int n_test = V_keep.size();
  const int n_visit = V_visit.size();
  if (n_test == 0) stop("V.keep is empty");
  if (n_visit == 0) stop("V.visit is empty");

  NumericVector alpha1 = theta_pwc[Range(0, K1 - 1)];
  NumericVector beta1 = theta_pwc[Range(K1, K1 + p1 - 1)];
  NumericVector alpha2 = theta_pwc[Range(K1 + p1, K1 + p1 + K2 - 1)];
  NumericVector beta2 = theta_pwc[Range(K1 + p1 + K2, theta_pwc.size() - 1)];
  NumericVector beta2_cov = (p2 > 1) ? beta2[Range(0, p2 - 2)] : NumericVector(0);
  double beta2_time = beta2[p2 - 1];

  const double Se = phi[0];
  const double Sp = phi[1];
  const double log_Se = std::log(Se);
  const double log_1mSe = std::log(1.0 - Se);
  const double log_Sp = std::log(Sp);
  const double log_1mSp = std::log(1.0 - Sp);
  const double exp_beta2_time = std::exp(beta2_time);

  const double w = V_visit[0] + c_val;

  double xb1 = 0.0;
  for (int j = 0; j < beta1.size(); ++j) xb1 += Z1[j] * beta1[j];
  const double exp_xb1 = std::exp(xb1);

  double xb2 = 0.0;
  for (int j = 0; j < beta2_cov.size(); ++j) xb2 += Z2[j] * beta2_cov[j];
  const double exp_xb2 = std::exp(xb2);

  double sum_log_lam0_visit = 0.0;
  for (int j = 0; j < n_visit; ++j) {
    sum_log_lam0_visit += std::log(piece_height(V_visit[j], alpha2, b2));
  }
  const double Lam0_w = cum_piecewise(w, alpha2, b2);

  double previous = 0.0;
  double left = 0.0;

  for (int interval = 0; interval < n_visit; ++interval) {
    double right = V_visit[interval];
    double mid = (left + right) / 2.0;
    double half = (right - left) / 2.0;

    for (int q = 0; q < leg_x.size(); ++q) {
      double tq = mid + half * leg_x[q];
      double wq = half * leg_w[q];
      previous += wq * complete_likelihood_one(
        tq, Z1, Z2, V_keep, R_keep, V_visit, alpha1, beta1, alpha2, beta2_cov,
        beta2_time, xb1, xb2, exp_xb1, exp_xb2, exp_beta2_time,
        Lam0_w, sum_log_lam0_visit, log_Se, log_1mSe, log_Sp, log_1mSp,
        Se, Sp, b1, b2, w);
    }
    left = right;
  }

  if (w != V_visit[n_visit - 1]) {
    double right = w;
    double mid = (left + right) / 2.0;
    double half = (right - left) / 2.0;

    for (int q = 0; q < leg_x.size(); ++q) {
      double tq = mid + half * leg_x[q];
      double wq = half * leg_w[q];
      previous += wq * complete_likelihood_one(
        tq, Z1, Z2, V_keep, R_keep, V_visit, alpha1, beta1, alpha2, beta2_cov,
        beta2_time, xb1, xb2, exp_xb1, exp_xb2, exp_beta2_time,
        Lam0_w, sum_log_lam0_visit, log_Se, log_1mSe, log_Sp, log_1mSp,
        Se, Sp, b1, b2, w);
    }
  }

  double term1 = std::exp(-cum_piecewise(w, alpha1, b1) * exp_xb1);

  double log_term2 = 0.0;
  for (int j = 0; j < n_test; ++j) {
    log_term2 += (R_keep[j] == 1) ? log_1mSp : log_Sp;
  }

  double Lam_tail = Lam0_w * exp_xb2;

  double log_prod_lam = sum_log_lam0_visit + n_visit * xb2;

  double tail = term1 * std::exp(log_term2 - Lam_tail + log_prod_lam);
  return std::log(previous + tail + 1e-300);
}

// Overall observed-data log-likelihood for all individuals
// [[Rcpp::export]]
double l_obs_cpp_joint(const List& data_fit,
                       const NumericVector& theta_pwc,
                       const NumericVector& phi,
                       const NumericVector& b1,
                       const NumericVector& b2,
                       const int K1,
                       const int p1,
                       const int K2,
                       const int p2,
                       const double c_val,
                       const NumericVector& leg_x,
                       const NumericVector& leg_w) {
  double total_loglik = 0.0;
  for (int i = 0; i < data_fit.size(); ++i) {
    total_loglik += l_obs_one_cpp(
      data_fit[i], theta_pwc, phi, b1, b2, K1, p1, K2, p2, c_val, leg_x, leg_w);
  }
  return total_loglik;
}
')

# R wrapper for the joint observed-data log-likelihood
l.obs <- function(theta.pwc, phi, data.fit, b1, b2) {
  l_obs_cpp_joint(
    data_fit  = data.fit,
    theta_pwc = theta.pwc,
    phi       = phi,
    b1        = b1,
    b2        = b2,
    K1        = K1,
    p1        = p1,
    K2        = K2,
    p2        = p2,
    c_val     = c,
    leg_x     = gl_base$x,
    leg_w     = gl_base$w
  )
}
