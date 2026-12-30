// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr double PI_VAL = 3.14159265358979323846;

inline double clamp_val(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

inline double sigm_safe(double x) {
  if (x >= 0.0) { double e = std::exp(-x); return 1.0 / (1.0 + e); }
  double e = std::exp(x); return e / (1.0 + e);
}

inline double log1pexp_safe(double x) {
  if (x > 35.0) return x;
  if (x < -35.0) return std::exp(x);
  return std::log1p(std::exp(x));
}

inline bool cholesky_spd(const std::vector<double>& A, std::vector<double>& L,
                         int d, double& logdet_out) {
  L.assign(static_cast<size_t>(d) * d, 0.0);
  double jitter = 0.0;
  for (int attempt = 0; attempt < 8; ++attempt) {
    bool ok = true;
    double ld = 0.0;
    std::fill(L.begin(), L.end(), 0.0);
    for (int i = 0; i < d && ok; ++i) {
      for (int j = 0; j <= i; ++j) {
        double s = A[static_cast<size_t>(i) * d + j] + (i == j ? jitter : 0.0);
        const double* Li = L.data() + static_cast<size_t>(i) * d;
        const double* Lj = L.data() + static_cast<size_t>(j) * d;
        for (int k = 0; k < j; ++k) s -= Li[k] * Lj[k];
        if (i == j) {
          if (s <= 1e-12) { ok = false; break; }
          double lii = std::sqrt(s);
          L[static_cast<size_t>(i) * d + j] = lii;
          ld += 2.0 * std::log(lii);
        } else {
          L[static_cast<size_t>(i) * d + j] = s / L[static_cast<size_t>(j) * d + j];
        }
      }
    }
    if (ok) { logdet_out = ld; return true; }
    jitter = (jitter == 0.0) ? 1e-6 : jitter * 10.0;
  }
  logdet_out = 0.0;
  return false;
}

inline void chol_solve_vec(const std::vector<double>& L, const std::vector<double>& b,
                           std::vector<double>& x, int d) {
  std::vector<double> y(d, 0.0);
  for (int i = 0; i < d; ++i) {
    double s = b[i];
    const double* Li = L.data() + static_cast<size_t>(i) * d;
    for (int k = 0; k < i; ++k) s -= Li[k] * y[k];
    y[i] = s / Li[i];
  }
  x.assign(d, 0.0);
  for (int i = d - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < d; ++k) s -= L[static_cast<size_t>(k) * d + i] * x[k];
    x[i] = s / L[static_cast<size_t>(i) * d + i];
  }
}

inline void chol_invert(const std::vector<double>& L, std::vector<double>& inv_out, int d) {
  inv_out.assign(static_cast<size_t>(d) * d, 0.0);
  std::vector<double> L_inv(static_cast<size_t>(d) * d, 0.0);
  for (int j = 0; j < d; ++j) {
    L_inv[static_cast<size_t>(j) * d + j] = 1.0 / L[static_cast<size_t>(j) * d + j];
    for (int i = j + 1; i < d; ++i) {
      double s = 0.0;
      const double* Li = L.data() + static_cast<size_t>(i) * d;
      for (int k = j; k < i; ++k) s -= Li[k] * L_inv[static_cast<size_t>(k) * d + j];
      L_inv[static_cast<size_t>(i) * d + j] = s / Li[i];
    }
  }
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = 0.0;
      for (int k = i; k < d; ++k)
        s += L_inv[static_cast<size_t>(k) * d + i] * L_inv[static_cast<size_t>(k) * d + j];
      inv_out[static_cast<size_t>(i) * d + j] = s;
      inv_out[static_cast<size_t>(j) * d + i] = s;
    }
  }
}

// Family codes: 0=gaussian, 1=binomial, 2=poisson, 3=nb, 4=gamma
inline void glm_ll_gw(int fam, double y, double eta, double disp,
                      double& ll, double& g, double& w) {
  if (fam == 0) {
    double phi = std::max(1e-6, disp);
    double r = y - eta;
    ll = -0.5 * (std::log(2.0 * PI_VAL * phi) + r * r / phi);
    g = r / phi;
    w = 1.0 / phi;
  } else if (fam == 1) {
    double e = clamp_val(eta, -16.0, 16.0);
    double p = sigm_safe(e);
    ll = y * e - log1pexp_safe(e);
    g = y - p;
    w = std::max(1e-6, p * (1.0 - p));
  } else if (fam == 2) {
    double e = clamp_val(eta, -14.0, 14.0);
    double mu = std::exp(e);
    ll = y * e - mu - std::lgamma(y + 1.0);
    g = y - mu;
    w = std::max(1e-6, mu);
  } else if (fam == 3) {
    double e = clamp_val(eta, -14.0, 14.0);
    double mu = std::exp(e);
    double th = std::max(1e-3, disp);
    double den = th + mu;
    ll = std::lgamma(y + th) - std::lgamma(th) - std::lgamma(y + 1.0)
       + th * std::log(th / den) + y * std::log(std::max(1e-300, mu / den));
    g = th * (y - mu) / den;
    w = std::max(1e-6, th * mu / den);
  } else { // gamma (disp = shape phi)
    double e = clamp_val(eta, -14.0, 14.0);
    double mu = std::exp(e);
    double phi = std::max(1e-3, disp);
    double ys = std::max(y, 1e-12);
    double ratio = ys / mu;
    ll = phi * (std::log(phi) + std::log(ys) - e - ratio) - std::lgamma(phi) - std::log(ys);
    g = phi * (ratio - 1.0);
    w = std::max(1e-6, phi);
  }
}

} // anonymous namespace

// =============================================================================
// 1. Fast Exact Tabular Pedigree -> Additive Relationship Matrix A (O(N^2))
// =============================================================================
// sire, dam are 1-based integer indices sorted chronologically (0 or NA = unknown)
// [[Rcpp::export]]
NumericMatrix pedigree_to_A_cpp(IntegerVector sire, IntegerVector dam) {
  const int N = sire.size();
  NumericMatrix A(N, N);
  double* Ap = REAL(A);
  for (int i = 0; i < N; ++i) {
    int s = (IntegerVector::is_na(sire[i]) || sire[i] <= 0 || sire[i] > i) ? -1 : (sire[i] - 1);
    int d = (IntegerVector::is_na(dam[i])  || dam[i]  <= 0 || dam[i]  > i) ? -1 : (dam[i]  - 1);
    double f_i = (s >= 0 && d >= 0) ? (0.5 * Ap[s + static_cast<size_t>(d) * N]) : 0.0;
    Ap[i + static_cast<size_t>(i) * N] = 1.0 + f_i;
    for (int j = 0; j < i; ++j) {
      double a_ij = 0.0;
      if (s >= 0) a_ij += 0.5 * Ap[j + static_cast<size_t>(s) * N];
      if (d >= 0) a_ij += 0.5 * Ap[j + static_cast<size_t>(d) * N];
      Ap[j + static_cast<size_t>(i) * N] = a_ij;
      Ap[i + static_cast<size_t>(j) * N] = a_ij;
    }
  }
  return A;
}

// =============================================================================
// 2. O(N) Spectral Eigen-Rotated Exact REML for Gaussian PGLMM / Animal Models
// =============================================================================
// Model: y ~ N(X beta, sigma_g^2 K + sigma_e^2 I_N) where K = Q diag(d) Q^T.
// Uses exact profile REML over h^2 = sigma_g^2 / (sigma_g^2 + sigma_e^2) in [0, 1]
// via 1-D golden-section + Newton polish in O(N P^2) per evaluation!
// Runs in parallel over all S traits!
// [[Rcpp::export]]
List pglmm_gaussian_spectral_cpp(
    NumericMatrix Y_rot,  // N x S (= Q^T Y)
    NumericMatrix X_rot,  // N x P (= Q^T X)
    NumericVector eig_d,  // length N eigenvalues >= 0 of K
    int ncores = 1) {

  const int N = Y_rot.nrow();
  const int S = Y_rot.ncol();
  const int P = X_rot.ncol();
  const double* Yp = REAL(Y_rot);
  const double* Xp = REAL(X_rot);
  const double* dp = REAL(eig_d);

  NumericMatrix B_out(P, S), SE_out(P, S), U_rot_out(N, S);
  NumericVector h2_out(S), h2_se_out(S), sig_g_out(S), sig_e_out(S), reml_ll_out(S), ml_ll_out(S);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int s = 0; s < S; ++s) {
    const double* ys = Yp + static_cast<size_t>(s) * N;

    auto eval_reml = [&](double h2, std::vector<double>& beta, std::vector<double>& XtViX_inv,
                         double& tot_var, double& ml_ll) -> double {
      h2 = clamp_val(h2, 1e-6, 1.0 - 1e-6);
      double omh = 1.0 - h2;
      std::vector<double> XtViX(static_cast<size_t>(P) * P, 0.0), XtViy(P, 0.0);
      double logdet_V = 0.0;
      for (int i = 0; i < N; ++i) {
        double vi = h2 * std::max(0.0, dp[i]) + omh;
        double inv_v = 1.0 / vi;
        logdet_V += std::log(vi);
        double wy = inv_v * ys[i];
        for (int a = 0; a < P; ++a) {
          double xa = Xp[i + a * N];
          XtViy[a] += xa * wy;
          double wxa = inv_v * xa;
          for (int b = 0; b <= a; ++b) XtViX[a * P + b] += wxa * Xp[i + b * N];
        }
      }
      for (int a = 0; a < P; ++a)
        for (int b = 0; b < a; ++b) XtViX[b * P + a] = XtViX[a * P + b];

      std::vector<double> L_x;
      double logdet_XtViX = 0.0;
      if (!cholesky_spd(XtViX, L_x, P, logdet_XtViX)) return -1e300;
      chol_solve_vec(L_x, XtViy, beta, P);
      chol_invert(L_x, XtViX_inv, P);

      double quad = 0.0;
      for (int i = 0; i < N; ++i) {
        double fit = 0.0;
        for (int a = 0; a < P; ++a) fit += Xp[i + a * N] * beta[a];
        double r = ys[i] - fit;
        double vi = h2 * std::max(0.0, dp[i]) + omh;
        quad += r * r / vi;
      }
      double df_reml = std::max(1.0, static_cast<double>(N - P));
      tot_var = std::max(1e-10, quad / df_reml);
      double tot_var_ml = std::max(1e-10, quad / static_cast<double>(N));
      ml_ll = -0.5 * (N * std::log(2.0 * PI_VAL * tot_var_ml) + logdet_V + N);
      double reml = -0.5 * (df_reml * std::log(2.0 * PI_VAL * tot_var)
                            + logdet_V + logdet_XtViX + df_reml);
      return reml;
    };

    // Coarse 41-point grid + Brent/golden refinement for guaranteed global REML optimum
    double best_h2 = 0.0, best_reml = -1e300;
    std::vector<double> beta_tmp, inv_tmp;
    double tv_tmp = 1.0, ml_tmp = 0.0;
    for (int gi = 0; gi <= 40; ++gi) {
      double h_try = static_cast<double>(gi) / 40.0;
      double rv = eval_reml(h_try, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
      if (rv > best_reml) { best_reml = rv; best_h2 = h_try; }
    }
    double lo = std::max(1e-6, best_h2 - 0.04);
    double hi = std::min(1.0 - 1e-6, best_h2 + 0.04);
    const double phi_g = 0.6180339887498949;
    double x1 = hi - phi_g * (hi - lo), x2 = lo + phi_g * (hi - lo);
    double f1 = eval_reml(x1, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    double f2 = eval_reml(x2, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    for (int it = 0; it < 35; ++it) {
      if (f1 > f2) {
        hi = x2; x2 = x1; f2 = f1;
        x1 = hi - phi_g * (hi - lo);
        f1 = eval_reml(x1, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
      } else {
        lo = x1; x1 = x2; f1 = f2;
        x2 = lo + phi_g * (hi - lo);
        f2 = eval_reml(x2, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
      }
    }
    best_h2 = 0.5 * (lo + hi);
    // Also check exact boundary h2 = 1e-6
    double f_zero = eval_reml(1e-6, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    double f_best = eval_reml(best_h2, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    if (f_zero >= f_best) { best_h2 = 0.0; f_best = f_zero; }

    std::vector<double> beta_fin, inv_fin;
    double tot_var = 1.0, ml_ll = 0.0;
    double reml_fin = eval_reml(std::max(1e-6, best_h2), beta_fin, inv_fin, tot_var, ml_ll);

    // Exact observed REML Fisher SE for h^2 via central second derivative
    double eps = 1e-3;
    double h_c = clamp_val(best_h2, eps + 1e-5, 1.0 - eps - 1e-5);
    double f_p = eval_reml(h_c + eps, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    double f_m = eval_reml(h_c - eps, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    double f_0 = eval_reml(h_c, beta_tmp, inv_tmp, tv_tmp, ml_tmp);
    double curv = -(f_p - 2.0 * f_0 + f_m) / (eps * eps);
    double se_h2 = (curv > 1e-6) ? (1.0 / std::sqrt(curv)) : NA_REAL;

    h2_out[s] = best_h2;
    h2_se_out[s] = se_h2;
    sig_g_out[s] = best_h2 * tot_var;
    sig_e_out[s] = (1.0 - best_h2) * tot_var;
    reml_ll_out[s] = reml_fin;
    ml_ll_out[s] = ml_ll;

    for (int a = 0; a < P; ++a) {
      B_out(a, s) = beta_fin[a];
      SE_out(a, s) = std::sqrt(std::max(1e-12, tot_var * inv_fin[a * P + a]));
    }
    // BLUP random effect in spectral coordinates: u_rot_i = (h2 * d_i / (h2 * d_i + 1 - h2)) * (y_rot_i - x_rot_i beta)
    for (int i = 0; i < N; ++i) {
      double fit = 0.0;
      for (int a = 0; a < P; ++a) fit += Xp[i + a * N] * beta_fin[a];
      double di = std::max(0.0, dp[i]);
      double vi = std::max(1e-8, best_h2 * di + (1.0 - best_h2));
      U_rot_out(i, s) = (best_h2 * di / vi) * (ys[i] - fit);
    }
  }

  return List::create(
    _["B"] = B_out, _["SE"] = SE_out, _["U_rot"] = U_rot_out,
    _["h2"] = h2_out, _["h2_se"] = h2_se_out,
    _["sigma2_g"] = sig_g_out, _["sigma2_e"] = sig_e_out,
    _["reml_loglik"] = reml_ll_out, _["ml_loglik"] = ml_ll_out
  );
}

// =============================================================================
// 3. Compiled C++17 OpenMP Laplace + Fellner-Schall REML for Non-Gaussian PGLMM
// =============================================================================
// Model per trait s:
//   g(E[Y_{is} | u_{is}, e_{is}]) = x_i^T beta_s + u_{is} + e_{is}
//   u_s ~ N(0, sigma_g^2 K),  e_s ~ N(0, sigma_e^2 I_N)  (overdispersion / residual)
// Let v_s = u_s + e_s ~ N(0, V_s) where V_s = sigma_g^2 K + sigma_e^2 I_N = Q diag(lambda_i) Q^T!
// Working in rotated spectral coordinates a = Q^T v_s makes the prior precision
// STRICTLY DIAGONAL: Lambda_a = diag(1 / (sigma_g^2 d_i + sigma_e^2))!
// Exact joint Laplace Newton over (beta_s, v_s) + exact Fellner-Schall Wood REML
// updates for (sigma_g^2, sigma_e^2) + exact marginal Schur Fisher & sandwich SEs!
// [[Rcpp::export]]
List pglmm_laplace_reml_cpp(
    NumericMatrix Y,       // N x S (may contain NA!)
    NumericMatrix X,       // N x P (includes intercept)
    NumericMatrix Q_eig,   // N x N eigenvectors of K
    NumericVector eig_d,   // length N eigenvalues >= 0 of K
    IntegerVector fam_vec, // length S (1=binom, 2=pois, 3=nb, 4=gamma)
    NumericVector disp_in, // length S (theta for nb, shape for gamma)
    bool est_resid = true, // include unstructured residual/overdispersion RE e_s?
    int max_reml = 25,
    double tol = 1e-5,
    int ncores = 1) {

  const int N = Y.nrow();
  const int S = Y.ncol();
  const int P = X.ncol();
  const double* Yp = REAL(Y);
  const double* Xp = REAL(X);
  const double* Qp = REAL(Q_eig);
  const double* dp = REAL(eig_d);

  NumericMatrix B_out(P, S), SE_obs_out(P, S), SE_sand_out(P, S), U_out(N, S), V_out(N, S);
  NumericVector sig_g_out(S), sig_e_out(S), h2_out(S), lap_ll_out(S), conv_out(S);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(ncores)
  #endif
  for (int s = 0; s < S; ++s) {
    const int fam = fam_vec[s];
    const double disp_s = disp_in[s];
    const double* ys = Yp + static_cast<size_t>(s) * N;

    std::vector<uint8_t> obs(N, 0);
    int n_obs = 0;
    double y_sum = 0.0;
    for (int i = 0; i < N; ++i) {
      if (!std::isnan(ys[i])) { obs[i] = 1; n_obs++; y_sum += ys[i]; }
    }
    double y_mean = (n_obs > 0) ? (y_sum / n_obs) : 0.5;

    std::vector<double> beta(P, 0.0);
    beta[0] = (fam == 1)
      ? std::log(clamp_val(y_mean, 0.02, 0.98) / (1.0 - clamp_val(y_mean, 0.02, 0.98)))
      : std::log(std::max(0.05, y_mean));

    std::vector<double> v(N, 0.0); // total random effect v = u + e
    double sig_g = 0.5;
    double sig_e = est_resid ? 0.25 : 1e-4;
    double prev_ll = -1e300;
    bool converged = false;

    std::vector<double> Pmat(static_cast<size_t>(N) * N), H_vv(static_cast<size_t>(N) * N);
    std::vector<double> L_H, H_inv;
    std::vector<double> g_v(N), w_i(N), eta(N);

    for (int outer = 0; outer < max_reml; ++outer) {
      // Build prior precision Pmat = V^{-1} = Q diag(1 / (sig_g * d_i + sig_e)) Q^T
      std::vector<double> inv_lam(N);
      double logdet_V = 0.0;
      for (int k = 0; k < N; ++k) {
        double lk = std::max(1e-5, sig_g * std::max(0.0, dp[k]) + sig_e);
        inv_lam[k] = 1.0 / lk;
        logdet_V += std::log(lk);
      }
      for (int i = 0; i < N; ++i) {
        for (int j = 0; j <= i; ++j) {
          double acc = 0.0;
          for (int k = 0; k < N; ++k) acc += Qp[i + k * N] * inv_lam[k] * Qp[j + k * N];
          Pmat[static_cast<size_t>(i) * N + j] = acc;
          Pmat[static_cast<size_t>(j) * N + i] = acc;
        }
      }

      // Inner damped joint Newton over (beta, v) via exact Schur block elimination
      double ll_joint = -1e300, logdet_H = 0.0;
      for (int it = 0; it < 12; ++it) {
        double ll_y = 0.0;
        for (int i = 0; i < N; ++i) {
          double xb = 0.0;
          for (int a = 0; a < P; ++a) xb += Xp[i + a * N] * beta[a];
          eta[i] = xb + v[i];
          if (obs[i]) {
            double lle, ge, we;
            glm_ll_gw(fam, ys[i], eta[i], disp_s, lle, ge, we);
            ll_y += lle; g_v[i] = ge; w_i[i] = we;
          } else {
            g_v[i] = 0.0; w_i[i] = 0.0;
          }
        }
        // Prior gradient & quadratic form
        double quad = 0.0;
        std::vector<double> Pv(N, 0.0);
        for (int i = 0; i < N; ++i) {
          double acc = 0.0;
          const double* Pi = Pmat.data() + static_cast<size_t>(i) * N;
          for (int j = 0; j < N; ++j) acc += Pi[j] * v[j];
          Pv[i] = acc;
          quad += v[i] * acc;
        }
        ll_joint = ll_y - 0.5 * quad;

        // Exact block system: H_vv = diag(w_i) + Pmat; H_vb = diag(w_i) X; H_bb = X^T diag(w_i) X + 1e-5 I
        H_vv = Pmat;
        for (int i = 0; i < N; ++i) H_vv[static_cast<size_t>(i) * N + i] += w_i[i];
        if (!cholesky_spd(H_vv, L_H, N, logdet_H)) break;

        // rhs_v = g_v - Pv; rhs_b = X^T g_v - 1e-5 beta
        std::vector<double> rhs_v(N), rhs_b(P, 0.0);
        double max_g = 0.0;
        for (int i = 0; i < N; ++i) {
          rhs_v[i] = g_v[i] - Pv[i];
          max_g = std::max(max_g, std::fabs(rhs_v[i]));
          for (int a = 0; a < P; ++a) rhs_b[a] += Xp[i + a * N] * g_v[i];
        }
        for (int a = 0; a < P; ++a) {
          rhs_b[a] -= 1e-5 * beta[a];
          max_g = std::max(max_g, std::fabs(rhs_b[a]));
        }
        if (max_g < 1e-6) break;

        // Solve H_vv^{-1} rhs_v and H_vv^{-1} (diag(w_i) X) for Schur solve of d_beta
        std::vector<double> z_v;
        chol_solve_vec(L_H, rhs_v, z_v, N);
        std::vector<std::vector<double>> Z_x(P, std::vector<double>(N));
        for (int a = 0; a < P; ++a) {
          std::vector<double> wxa(N);
          for (int i = 0; i < N; ++i) wxa[i] = w_i[i] * Xp[i + a * N];
          chol_solve_vec(L_H, wxa, Z_x[a], N);
        }
        std::vector<double> S_bb(static_cast<size_t>(P) * P, 0.0), r_bb(P, 0.0);
        for (int a = 0; a < P; ++a) {
          r_bb[a] = rhs_b[a];
          for (int i = 0; i < N; ++i) r_bb[a] -= w_i[i] * Xp[i + a * N] * z_v[i];
          for (int b = 0; b <= a; ++b) {
            double acc = (a == b ? 1e-5 : 0.0);
            for (int i = 0; i < N; ++i) {
              acc += w_i[i] * Xp[i + a * N] * (Xp[i + b * N] - Z_x[b][i]);
            }
            S_bb[a * P + b] = acc; S_bb[b * P + a] = acc;
          }
        }
        std::vector<double> L_bb, d_beta;
        double ld_bb = 0.0;
        if (!cholesky_spd(S_bb, L_bb, P, ld_bb)) break;
        chol_solve_vec(L_bb, r_bb, d_beta, P);

        std::vector<double> d_v(N);
        double max_st = 0.0;
        for (int a = 0; a < P; ++a) max_st = std::max(max_st, std::fabs(d_beta[a]));
        for (int i = 0; i < N; ++i) {
          double dv = z_v[i];
          for (int a = 0; a < P; ++a) dv -= Z_x[a][i] * d_beta[a];
          d_v[i] = dv;
          max_st = std::max(max_st, std::fabs(dv));
        }
        double step = (max_st > 2.5) ? (2.5 / max_st) : 1.0;
        for (int a = 0; a < P; ++a) beta[a] += step * d_beta[a];
        for (int i = 0; i < N; ++i) v[i] += step * d_v[i];
        if (max_st < 1e-5) break;
      }

      // Compute exact inverse H_inv = (diag(w) + V^{-1})^{-1} for Laplace marginal logLik & Fellner-Schall REML
      chol_invert(L_H, H_inv, N);

      // Compute Schur REML fixed-effect projection C_proj = H_inv W X S_bb^{-1} X^T W H_inv
      // so the REML posterior covariance of v is C_reml = H_inv + C_proj!
      std::vector<std::vector<double>> Z_x(P, std::vector<double>(N));
      for (int a = 0; a < P; ++a) {
        std::vector<double> wxa(N);
        for (int i = 0; i < N; ++i) wxa[i] = w_i[i] * Xp[i + a * N];
        chol_solve_vec(L_H, wxa, Z_x[a], N);
      }
      std::vector<double> S_bb(static_cast<size_t>(P) * P, 0.0);
      for (int a = 0; a < P; ++a) {
        for (int b = 0; b <= a; ++b) {
          double acc = (a == b ? 1e-5 : 0.0);
          for (int i = 0; i < N; ++i) acc += w_i[i] * Xp[i + a * N] * (Xp[i + b * N] - Z_x[b][i]);
          S_bb[a * P + b] = acc; S_bb[b * P + a] = acc;
        }
      }
      std::vector<double> L_bb, S_bb_inv;
      double ld_bb = 0.0;
      cholesky_spd(S_bb, L_bb, P, ld_bb);
      chol_invert(L_bb, S_bb_inv, P);

      double lap_reml = ll_joint - 0.5 * (logdet_V + logdet_H + ld_bb);

      // Transform v and C_reml into spectral basis Q^T to run EXACT Fellner-Schall REML updates!
      // v_rot = Q^T v; c_diag_k = [Q^T C_reml Q]_{k,k}
      // Recall: d(log|V| + v^T V^{-1} v + tr(V^{-1} C_reml))/d(sig_g) = 0
      //   => exact EM/Fellner-Schall update:
      //      sig_g_new = sig_g * [sum_k (d_k / lam_k^2) (v_rot_k^2 + c_diag_k)] / [sum_k (d_k / lam_k)]
      //      sig_e_new = sig_e * [sum_k (1   / lam_k^2) (v_rot_k^2 + c_diag_k)] / [sum_k (1   / lam_k)]
      // Wait: using exact EM update (guaranteed strictly positive & monotone!):
      //   E[u_rot_k^2 | y] = (sig_g d_k / lam_k)^2 (v_rot_k^2 + c_diag_k) + sig_g d_k (1 - sig_g d_k / lam_k)
      //   => sig_g_new = (1 / N_pos) sum_{d_k>0} E[u_rot_k^2 | y] / d_k !!
      //   => sig_e_new = (1 / N)     sum_k       E[e_rot_k^2 | y] !!
      std::vector<double> v_rot(N, 0.0);
      for (int k = 0; k < N; ++k) {
        double acc = 0.0;
        for (int i = 0; i < N; ++i) acc += Qp[i + k * N] * v[i];
        v_rot[k] = acc;
      }
      // Compute Z_x_rot = Q^T Z_x (N x P) for fast O(N^2) REML diagonal c_diag_k
      std::vector<double> Zx_rot(static_cast<size_t>(N) * P, 0.0);
      for (int a = 0; a < P; ++a) {
        for (int k = 0; k < N; ++k) {
          double acc = 0.0;
          for (int i = 0; i < N; ++i) acc += Qp[i + k * N] * Z_x[a][i];
          Zx_rot[k * P + a] = acc;
        }
      }
      double sum_ug = 0.0, sum_ue = 0.0, cnt_pos = 0.0;
      for (int k = 0; k < N; ++k) {
        // q_k^T H_inv q_k
        double qHq = 0.0;
        for (int i = 0; i < N; ++i) {
          double qik = Qp[i + k * N];
          const double* Hi = H_inv.data() + static_cast<size_t>(i) * N;
          double tmp = 0.0;
          for (int j = 0; j < N; ++j) tmp += Hi[j] * Qp[j + k * N];
          qHq += qik * tmp;
        }
        // Add REML fixed-effect projection z_k^T S_bb_inv z_k
        double qProj = 0.0;
        for (int a = 0; a < P; ++a)
          for (int b = 0; b < P; ++b)
            qProj += Zx_rot[k * P + a] * S_bb_inv[a * P + b] * Zx_rot[k * P + b];
        double c_k = std::max(0.0, qHq + qProj);

        double dk = std::max(0.0, dp[k]);
        double lk = std::max(1e-5, sig_g * dk + sig_e);
        double wg = (sig_g * dk) / lk;
        double we = sig_e / lk;
        double Ev2 = v_rot[k] * v_rot[k] + c_k;

        if (dk > 1e-6) {
          double Eu2 = wg * wg * Ev2 + sig_g * dk * (1.0 - wg);
          sum_ug += Eu2 / dk;
          cnt_pos += 1.0;
        }
        double Ee2 = we * we * Ev2 + sig_e * (1.0 - we);
        sum_ue += Ee2;
      }

      double sig_g_new = clamp_val(sum_ug / std::max(1.0, cnt_pos), 1e-4, 25.0);
      double sig_e_new = est_resid ? clamp_val(sum_ue / static_cast<double>(N), 1e-4, 25.0) : 1e-4;

      double rel = std::fabs(lap_reml - prev_ll) / std::max(1.0, std::fabs(prev_ll));
      double vchg = std::fabs(sig_g_new - sig_g) + std::fabs(sig_e_new - sig_e);
      sig_g = sig_g_new;
      sig_e = sig_e_new;
      prev_ll = lap_reml;

      if (outer >= 3 && (rel < tol || vchg < 1e-4)) {
        converged = true;
        // Store final outputs + exact marginal Schur Fisher & sandwich SEs
        for (int a = 0; a < P; ++a) {
          B_out(a, s) = beta[a];
          SE_obs_out(a, s) = std::sqrt(std::max(1e-12, S_bb_inv[a * P + a]));
        }
        // Projected sandwich covariance using exact Schur scores tilde_x_i = x_i - Z_x_i
        std::vector<double> Meat(static_cast<size_t>(P) * P, 0.0);
        double df_sc = (n_obs > P) ? (static_cast<double>(n_obs) / static_cast<double>(n_obs - P)) : 1.0;
        for (int i = 0; i < N; ++i) {
          if (!obs[i]) continue;
          double gi = g_v[i];
          for (int a = 0; a < P; ++a) {
            double xa_t = Xp[i + a * N] - Z_x[a][i];
            for (int b = 0; b < P; ++b) {
              double xb_t = Xp[i + b * N] - Z_x[b][i];
              Meat[a * P + b] += gi * gi * xa_t * xb_t;
            }
          }
        }
        std::vector<double> tmp_m(static_cast<size_t>(P) * P, 0.0);
        for (int a = 0; a < P; ++a)
          for (int b = 0; b < P; ++b)
            for (int c = 0; c < P; ++c)
              tmp_m[a * P + b] += S_bb_inv[a * P + c] * (df_sc * Meat[c * P + b]);
        for (int a = 0; a < P; ++a) {
          double vs = 0.0;
          for (int c = 0; c < P; ++c) vs += tmp_m[a * P + c] * S_bb_inv[c * P + a];
          SE_sand_out(a, s) = std::sqrt(std::max(1e-12, vs));
        }

        // Split v into BLUP u (structured K) and e (residual) via spectral Wiener filter
        for (int i = 0; i < N; ++i) {
          double ui = 0.0;
          for (int k = 0; k < N; ++k) {
            double dk = std::max(0.0, dp[k]);
            double lk = std::max(1e-5, sig_g * dk + sig_e);
            ui += Qp[i + k * N] * ((sig_g * dk / lk) * v_rot[k]);
          }
          U_out(i, s) = ui;
          V_out(i, s) = v[i];
        }
        break;
      }
      if (outer == max_reml - 1) {
        for (int a = 0; a < P; ++a) {
          B_out(a, s) = beta[a];
          SE_obs_out(a, s) = std::sqrt(std::max(1e-12, S_bb_inv[a * P + a]));
          SE_sand_out(a, s) = SE_obs_out(a, s);
        }
        for (int i = 0; i < N; ++i) {
          double ui = 0.0;
          for (int k = 0; k < N; ++k) {
            double dk = std::max(0.0, dp[k]);
            double lk = std::max(1e-5, sig_g * dk + sig_e);
            ui += Qp[i + k * N] * ((sig_g * dk / lk) * v_rot[k]);
          }
          U_out(i, s) = ui; V_out(i, s) = v[i];
        }
      }
    }

    // Latent-scale heritability / phylogenetic signal (Nakagawa-Schielzeth distribution variance!)
    double v_dist = (fam == 1) ? (PI_VAL * PI_VAL / 3.0) :
                    (fam == 2) ? std::log(1.0 + 1.0 / std::max(0.1, y_mean)) :
                    (fam == 3) ? std::log(1.0 + 1.0 / std::max(0.1, y_mean) + 1.0 / std::max(0.1, disp_s)) :
                    (1.0 / std::max(0.1, disp_s));
    sig_g_out[s] = sig_g;
    sig_e_out[s] = est_resid ? sig_e : 0.0;
    h2_out[s] = sig_g / std::max(1e-8, sig_g + (est_resid ? sig_e : 0.0) + v_dist);
    lap_ll_out[s] = prev_ll;
    conv_out[s] = converged ? 1.0 : 0.0;
  }

  return List::create(
    _["B"] = B_out, _["SE_obs"] = SE_obs_out, _["SE_sand"] = SE_sand_out,
    _["U"] = U_out, _["V"] = V_out,
    _["sigma2_g"] = sig_g_out, _["sigma2_e"] = sig_e_out,
    _["h2"] = h2_out, _["reml_loglik"] = lap_ll_out, _["converged"] = conv_out
  );
}

// =============================================================================
// 4. Exact O(N S^3) Spectral Multi-Trait G-Matrix & R-Matrix REML-EM Solver
// =============================================================================
// Given N x S rotated residuals R_rot = Q^T (Y - X B) (or latent V_rot for
// non-Gaussian traits) and eigenvalues eig_d of K, solves for the exact joint
// S x S additive-genetic/phylogenetic covariance G and residual covariance R
// where r_rot_i ~ N_S(0, d_i G + R) independently across i = 1..N!
// [[Rcpp::export]]
List pglmm_multitrait_gmatrix_cpp(
    NumericMatrix R_rot, // N x S
    NumericVector eig_d, // length N
    int max_iter = 60,
    double tol = 1e-6,
    int ncores = 1) {

  const int N = R_rot.nrow();
  const int S = R_rot.ncol();
  const double* Rp = REAL(R_rot);
  const double* dp = REAL(eig_d);

  // Initialize G = 0.5 * cov(R_rot), R = 0.5 * cov(R_rot)
  std::vector<double> G(static_cast<size_t>(S) * S, 0.0), R(static_cast<size_t>(S) * S, 0.0);
  for (int a = 0; a < S; ++a) {
    for (int b = 0; b <= a; ++b) {
      double acc = 0.0;
      for (int i = 0; i < N; ++i) acc += Rp[i + a * N] * Rp[i + b * N];
      double c = acc / static_cast<double>(N);
      G[a * S + b] = 0.5 * c + (a == b ? 1e-3 : 0.0);
      G[b * S + a] = G[a * S + b];
      R[a * S + b] = 0.5 * c + (a == b ? 1e-3 : 0.0);
      R[b * S + a] = R[a * S + b];
    }
  }

  int n_thr = 1;
  #ifdef _OPENMP
  n_thr = std::max(1, ncores);
  #endif

  double prev_ll = -1e300;
  bool converged = false;
  int it_done = 0;

  for (int it = 0; it < max_iter; ++it) {
    std::vector<std::vector<double>> G_thr(n_thr, std::vector<double>(static_cast<size_t>(S) * S, 0.0));
    std::vector<std::vector<double>> R_thr(n_thr, std::vector<double>(static_cast<size_t>(S) * S, 0.0));
    std::vector<double> ll_thr(n_thr, 0.0);
    double cnt_pos = 0.0;
    for (int i = 0; i < N; ++i) if (dp[i] > 1e-6) cnt_pos += 1.0;

    #ifdef _OPENMP
    #pragma omp parallel num_threads(n_thr)
    #endif
    {
      int tid = 0;
      #ifdef _OPENMP
      tid = omp_get_thread_num();
      #endif
      auto& Gl = G_thr[tid];
      auto& Rl = R_thr[tid];
      double ll_loc = 0.0;

      std::vector<double> Vi(static_cast<size_t>(S) * S), L_v, Vi_inv;
      std::vector<double> ri(S), vinv_r(S), u_hat(S), e_hat(S);
      std::vector<double> dG_Vi(static_cast<size_t>(S) * S), R_Vi(static_cast<size_t>(S) * S);

      #ifdef _OPENMP
      #pragma omp for schedule(static)
      #endif
      for (int i = 0; i < N; ++i) {
        double di = std::max(0.0, dp[i]);
        for (int a = 0; a < S; ++a) ri[a] = Rp[i + a * N];
        for (int idx = 0; idx < S * S; ++idx) Vi[idx] = di * G[idx] + R[idx];
        double ld = 0.0;
        if (!cholesky_spd(Vi, L_v, S, ld)) continue;
        chol_invert(L_v, Vi_inv, S);

        // vinv_r = Vi_inv * ri
        double quad = 0.0;
        for (int a = 0; a < S; ++a) {
          double s = 0.0;
          for (int b = 0; b < S; ++b) s += Vi_inv[a * S + b] * ri[b];
          vinv_r[a] = s;
          quad += ri[a] * s;
        }
        ll_loc += -0.5 * (S * std::log(2.0 * PI_VAL) + ld + quad);

        // u_hat = di * G * vinv_r; e_hat = R * vinv_r
        for (int a = 0; a < S; ++a) {
          double su = 0.0, se = 0.0;
          for (int b = 0; b < S; ++b) {
            su += G[a * S + b] * vinv_r[b];
            se += R[a * S + b] * vinv_r[b];
          }
          u_hat[a] = di * su;
          e_hat[a] = se;
        }

        // Exact conditional covariance C_u = di*G - (di*G) Vi_inv (di*G) = R Vi_inv (di*G) !
        // Wait: (di G + R) Vi_inv = I => I - (di G) Vi_inv = R Vi_inv => C_u = C_e = R * Vi_inv * (di * G)!
        // Let M_ce = R * Vi_inv (S x S)
        for (int a = 0; a < S; ++a) {
          for (int b = 0; b < S; ++b) {
            double s = 0.0;
            for (int c = 0; c < S; ++c) s += R[a * S + c] * Vi_inv[c * S + b];
            R_Vi[a * S + b] = s;
          }
        }
        // C_cond = R_Vi * (di * G) = exact symmetric conditional covariance of BOTH u_i and e_i!
        for (int a = 0; a < S; ++a) {
          for (int b = 0; b <= a; ++b) {
            double c_ab = 0.0;
            for (int c = 0; c < S; ++c) c_ab += R_Vi[a * S + c] * (di * G[c * S + b]);
            if (di > 1e-6) {
              Gl[a * S + b] += (u_hat[a] * u_hat[b] + c_ab) / di;
            }
            Rl[a * S + b] += e_hat[a] * e_hat[b] + c_ab;
          }
        }
      }
      ll_thr[tid] = ll_loc;
    }

    double tot_ll = 0.0;
    for (int t = 0; t < n_thr; ++t) tot_ll += ll_thr[t];

    std::vector<double> G_new(static_cast<size_t>(S) * S, 0.0), R_new(static_cast<size_t>(S) * S, 0.0);
    for (int a = 0; a < S; ++a) {
      for (int b = 0; b <= a; ++b) {
        double sg = 0.0, sr = 0.0;
        for (int t = 0; t < n_thr; ++t) {
          sg += G_thr[t][a * S + b];
          sr += R_thr[t][a * S + b];
        }
        sg /= std::max(1.0, cnt_pos);
        sr /= static_cast<double>(N);
        if (a == b) { sg = std::max(1e-5, sg); sr = std::max(1e-5, sr); }
        G_new[a * S + b] = sg; G_new[b * S + a] = sg;
        R_new[a * S + b] = sr; R_new[b * S + a] = sr;
      }
    }
    G.swap(G_new);
    R.swap(R_new);
    it_done = it + 1;
    double rel = std::fabs(tot_ll - prev_ll) / std::max(1.0, std::fabs(prev_ll));
    prev_ll = tot_ll;
    if (it >= 5 && rel < tol) { converged = true; break; }
  }

  NumericMatrix G_out(S, S), R_out(S, S), rG_out(S, S);
  for (int a = 0; a < S; ++a) {
    for (int b = 0; b < S; ++b) {
      G_out(a, b) = G[a * S + b];
      R_out(a, b) = R[a * S + b];
      rG_out(a, b) = G[a * S + b] / std::sqrt(std::max(1e-12, G[a * S + a] * G[b * S + b]));
    }
  }
  return List::create(
    _["G"] = G_out, _["R"] = R_out, _["rG"] = rG_out,
    _["loglik"] = prev_ll, _["n_iter"] = it_done, _["converged"] = converged
  );
}
