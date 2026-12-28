// Variance steps of the Laplace Cholesky kernels for fixed allocations and
// off-diagonal means, with SQUAREM extrapolation, as in laplace_inner_update():
// one pass over the off-diagonal elements per step, in parallel over clusters.
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#include "flush_denormals.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

struct VarianceProblem {
  int D, T0;
  const double* U;        // off-diagonal means, D x D x T0
  const double* a1;       // T0 x D
  const double* b0;       // T0 x D
  const double* a0;       // T0 x D
  const double* Q1;       // T0 x D
  const double* S1;       // T0 x D
  const double* lam;      // T0
  const double* RP;       // T0
  double elbo_const;
  int threads;
  // offsets of the clusters in the compact vectors of off-diagonal elements
  size_t n_off_k;

  // state: h (compact, n_off_k per cluster, columns d then rows j > d) and B1
  void step(const std::vector<double>& h, const std::vector<double>& B1,
            std::vector<double>& h_out, std::vector<double>& B1_out) const {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < T0; k++) {
      FlushDenormals ftz;
      const double* Uk = U + (size_t) k * D * D;
      size_t pos = (size_t) k * n_off_k;
      for (int d = 0; d < D; d++) {
        const double ep = a1[k + d * T0] / B1[k + d * T0];
        double cs = 0.0;
        for (int j = d + 1; j < D; j++, pos++) {
          const double u = Uk[j + (size_t) d * D];
          const double u2 = u * u;
          const double el2 = ep * u2 + 1.0 / h[pos];
          const double e = std::sqrt(lam[k] / el2);
          h_out[pos] = S1[k + j * T0] + e;
          cs += e * u2;
        }
        B1_out[k + d * T0] = b0[k + d * T0] + 0.5 * (Q1[k + d * T0] + cs);
      }
    }
  }

  // terms of the ELBO that change in the variance step
  double elbo(const std::vector<double>& h, const std::vector<double>& B1) const {
    std::vector<double> acc(T0, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < T0; k++) {
      FlushDenormals ftz;
      const double* Uk = U + (size_t) k * D * D;
      size_t pos = (size_t) k * n_off_k;
      std::vector<double> v(D, 0.0);
      double s = 0.0;
      for (int d = 0; d < D; d++) {
        const double ep = a1[k + d * T0] / B1[k + d * T0];
        for (int j = d + 1; j < D; j++, pos++) {
          const double u = Uk[j + (size_t) d * D];
          const double hv = h[pos];
          const double el2 = ep * u * u + 1.0 / hv;
          s += -std::sqrt(lam[k] * el2) - 0.5 * std::log(hv);
          v[j] += 1.0 / hv;
        }
      }
      for (int d = 0; d < D; d++) {
        const int kd = k + d * T0;
        const double lb = std::log(B1[kd]);
        s += -0.5 * RP[k] * lb - 0.5 * (a1[kd] / B1[kd]) * Q1[kd] -
          0.5 * v[d] * S1[kd] - (a0[kd] - 1.0) * lb - b0[kd] * a1[kd] / B1[kd] -
          lb;
      }
      acc[k] = s;
    }
    double out = elbo_const;
    for (int k = 0; k < T0; k++) out += acc[k];
    return out;
  }
};

}  // namespace

//' Variance steps of the Laplace Cholesky model with SQUAREM extrapolation
//'
//' Same steps, extrapolation and stopping rule as the R version of
//' laplace_inner_update(), after its kernel step.
//'
//' @param U off-diagonal means (D x D x T0)
//' @param H off-diagonal precisions after the kernel step (D x D x T0)
//' @param B1 rates of the squared diagonal after the kernel step (T0 x D)
//' @param a1,b0,a0,Q1,S1 T0 x D matrices, see laplace_variance_step()
//' @param lam squared Laplace rates (length T0)
//' @param RP cluster sizes (length T0)
//' @param elbo_const the terms of laplace_variance_elbo() that do not change
//' @param tol relative tolerance on the ELBO
//' @param max_cycles maximum number of SQUAREM cycles
//' @param threads number of threads
//' @noRd
// [[Rcpp::export]]
List laplace_variance_loop_cpp(const NumericVector& U, const NumericVector& H,
                               const NumericMatrix& B1, const NumericMatrix& a1,
                               const NumericMatrix& b0, const NumericMatrix& a0,
                               const NumericMatrix& Q1, const NumericMatrix& S1,
                               const NumericVector& lam, const NumericVector& RP,
                               const double elbo_const, const double tol,
                               const int max_cycles, const int threads) {
  FlushDenormals ftz_master;
  const int T0 = B1.nrow();
  const int D = B1.ncol();
  VarianceProblem pr;
  pr.D = D;
  pr.T0 = T0;
  pr.U = U.begin();
  pr.a1 = a1.begin();
  pr.b0 = b0.begin();
  pr.a0 = a0.begin();
  pr.Q1 = Q1.begin();
  pr.S1 = S1.begin();
  pr.lam = lam.begin();
  pr.RP = RP.begin();
  pr.elbo_const = elbo_const;
  pr.threads = threads;
  pr.n_off_k = (size_t) D * (D - 1) / 2;
  const size_t n_off = pr.n_off_k * T0;
  const size_t nb = (size_t) T0 * D;

  // compact the lower triangles of H
  std::vector<double> h0(n_off), b10(B1.begin(), B1.end());
  for (int k = 0; k < T0; k++) {
    size_t pos = (size_t) k * pr.n_off_k;
    const double* Hk = H.begin() + (size_t) k * D * D;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++, pos++) h0[pos] = Hk[j + (size_t) d * D];
    }
  }

  int n_steps = 0;
  std::vector<double> cur_h(n_off), cur_b(nb);
  pr.step(h0, b10, cur_h, cur_b);
  n_steps++;
  std::vector<double>().swap(h0);
  double el0 = pr.elbo(cur_h, cur_b);
  std::vector<double> q1_h(n_off), q1_b(nb), q2_h(n_off), q2_b(nb);
  std::vector<double> ex_h(n_off), ex_b(nb), ext_h(n_off), ext_b(nb);
  for (int cycle = 0; cycle < max_cycles; cycle++) {
    const double el_start = el0;
    pr.step(cur_h, cur_b, q1_h, q1_b);
    pr.step(q1_h, q1_b, q2_h, q2_b);
    n_steps += 2;
    // r = log q1 - log cur, v = log q2 - 2 log q1 + log cur
    double rr = 0.0, vv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:rr,vv) schedule(static) num_threads(threads)
#endif
    for (long long i = 0; i < (long long) n_off; i++) {
      const double t0 = std::log(cur_h[i]);
      const double t1 = std::log(q1_h[i]);
      const double t2 = std::log(q2_h[i]);
      const double r = t1 - t0;
      const double v = t2 - 2.0 * t1 + t0;
      rr += r * r;
      vv += v * v;
    }
    for (size_t i = 0; i < nb; i++) {
      const double t0 = std::log(cur_b[i]);
      const double t1 = std::log(q1_b[i]);
      const double t2 = std::log(q2_b[i]);
      const double r = t1 - t0;
      const double v = t2 - 2.0 * t1 + t0;
      rr += r * r;
      vv += v * v;
    }
    const double alpha = std::max(-std::sqrt(rr / vv), -100.0);
    bool accepted = false;
    if (std::isfinite(alpha) && alpha < -1) {
      // extrapolated state, then one step from it
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
      for (long long i = 0; i < (long long) n_off; i++) {
        const double t0 = std::log(cur_h[i]);
        const double t1 = std::log(q1_h[i]);
        const double t2 = std::log(q2_h[i]);
        ex_h[i] = std::exp(t0 - 2.0 * alpha * (t1 - t0) +
                           alpha * alpha * (t2 - 2.0 * t1 + t0));
      }
      for (size_t i = 0; i < nb; i++) {
        const double t0 = std::log(cur_b[i]);
        const double t1 = std::log(q1_b[i]);
        const double t2 = std::log(q2_b[i]);
        ex_b[i] = std::exp(t0 - 2.0 * alpha * (t1 - t0) +
                           alpha * alpha * (t2 - 2.0 * t1 + t0));
      }
      pr.step(ex_h, ex_b, ext_h, ext_b);
      n_steps++;
      const double el_ext = pr.elbo(ext_h, ext_b);
      if (std::isfinite(el_ext) && el_ext >= el0 - 1e-10 * std::abs(el0)) {
        cur_h.swap(ext_h);
        cur_b.swap(ext_b);
        el0 = el_ext;
        accepted = true;
      }
    }
    if (!accepted) {
      cur_h.swap(q2_h);
      cur_b.swap(q2_b);
      el0 = pr.elbo(cur_h, cur_b);
    }
    if (el0 - el_start <= tol * std::abs(el0)) {
      break;
    }
  }

  // back to D x D x T0, zero on and above the diagonal
  NumericVector Hout(H.size(), 0.0);
  Hout.attr("dim") = H.attr("dim");
  for (int k = 0; k < T0; k++) {
    size_t pos = (size_t) k * pr.n_off_k;
    double* Hk = Hout.begin() + (size_t) k * D * D;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++, pos++) Hk[j + (size_t) d * D] = cur_h[pos];
    }
  }
  NumericMatrix Bout(T0, D);
  std::copy(cur_b.begin(), cur_b.end(), Bout.begin());
  return List::create(Named("H") = Hout, Named("B1") = Bout,
                      Named("steps") = n_steps, Named("elbo") = el0);
}
