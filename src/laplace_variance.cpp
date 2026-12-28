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

  // state: h (compact, n_off_k per cluster, columns d then rows j > d) and
  // B1. The divisions and square roots of a column are done on arrays
  // (vectorized, with the same correctly rounded results); the sums are
  // accumulated in the same order as element by element.
  void step(const std::vector<double>& h, const std::vector<double>& B1,
            std::vector<double>& h_out, std::vector<double>& B1_out) const {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < T0; k++) {
      FlushDenormals ftz;
      const double* Uk = U + (size_t) k * D * D;
      Eigen::ArrayXd s1(D), u2(D), e(D);
      for (int j = 0; j < D; j++) s1[j] = S1[k + j * T0];
      size_t pos = (size_t) k * n_off_k;
      for (int d = 0; d < D; d++) {
        const int p = D - 1 - d;
        const double ep = a1[k + d * T0] / B1[k + d * T0];
        Eigen::Map<const Eigen::ArrayXd> u(Uk + (d + 1) + (size_t) d * D, p);
        Eigen::Map<const Eigen::ArrayXd> hv(h.data() + pos, p);
        Eigen::Map<Eigen::ArrayXd> ho(h_out.data() + pos, p);
        u2.head(p) = u * u;
        e.head(p) = (lam[k] / (ep * u2.head(p) + 1.0 / hv)).sqrt();
        ho = s1.segment(d + 1, p) + e.head(p);
        double cs = 0.0;
        for (int i = 0; i < p; i++) cs += e[i] * u2[i];
        B1_out[k + d * T0] = b0[k + d * T0] + 0.5 * (Q1[k + d * T0] + cs);
        pos += p;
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
      Eigen::ArrayXd ih(D), sq(D);
      double s = 0.0;
      for (int d = 0; d < D; d++) {
        const int p = D - 1 - d;
        const double ep = a1[k + d * T0] / B1[k + d * T0];
        Eigen::Map<const Eigen::ArrayXd> u(Uk + (d + 1) + (size_t) d * D, p);
        Eigen::Map<const Eigen::ArrayXd> hv(h.data() + pos, p);
        ih.head(p) = 1.0 / hv;
        sq.head(p) = (lam[k] * ((ep * u) * u + ih.head(p))).sqrt();
        for (int i = 0; i < p; i++) {
          s += -sq[i] - 0.5 * std::log(hv[i]);
          v[d + 1 + i] += ih[i];
        }
        pos += p;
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

// The variance steps with SQUAREM extrapolation, in place on the lower
// triangles of H (D x D x T0) and on B1 (T0 x D); returns the number of
// steps. Four compact state vectors: the current state, the two steps from
// it, and the extrapolated state (the logs and differences of the
// extrapolation are kept in the vectors that are not needed any more).
int variance_loop(const VarianceProblem& pr, double* H, double* B1,
                  const double tol, const int max_cycles) {
  const int D = pr.D;
  const int T0 = pr.T0;
  const size_t n_off = pr.n_off_k * T0;
  const size_t nb = (size_t) T0 * D;
  std::vector<double> hA(n_off), hB(n_off);
  std::vector<double> bA(nb), bB(B1, B1 + nb);
  // the lower triangles of H, compacted
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(pr.threads)
#endif
  for (int k = 0; k < T0; k++) {
    size_t pos = (size_t) k * pr.n_off_k;
    const double* Hk = H + (size_t) k * D * D;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++, pos++) hB[pos] = Hk[j + (size_t) d * D];
    }
  }
  int n_steps = 0;
  pr.step(hB, bB, hA, bA);
  n_steps++;
  double el0 = pr.elbo(hA, bA);
  std::vector<double> hC(n_off), hX(n_off), bC(nb), bX(nb);
  for (int cycle = 0; cycle < max_cycles; cycle++) {
    const double el_start = el0;
    // q1 in B, q2 in C
    pr.step(hA, bA, hB, bB);
    pr.step(hB, bB, hC, bC);
    n_steps += 2;
    // r = log q1 - log cur, v = log q2 - 2 log q1 + log cur; then log cur
    // in A, r in X and v in B
    double rr = 0.0, vv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:rr,vv) schedule(static) num_threads(pr.threads)
#endif
    for (long long i = 0; i < (long long) n_off; i++) {
      const double t0 = std::log(hA[i]);
      const double t1 = std::log(hB[i]);
      const double t2 = std::log(hC[i]);
      const double r = t1 - t0;
      const double v = t2 - 2.0 * t1 + t0;
      rr += r * r;
      vv += v * v;
      hA[i] = t0;
      hX[i] = r;
      hB[i] = v;
    }
    for (size_t i = 0; i < nb; i++) {
      const double t0 = std::log(bA[i]);
      const double t1 = std::log(bB[i]);
      const double t2 = std::log(bC[i]);
      const double r = t1 - t0;
      const double v = t2 - 2.0 * t1 + t0;
      rr += r * r;
      vv += v * v;
      bA[i] = t0;
      bX[i] = r;
      bB[i] = v;
    }
    const double alpha = std::max(-std::sqrt(rr / vv), -100.0);
    bool accepted = false;
    if (std::isfinite(alpha) && alpha < -1) {
      // extrapolated state in X, then one step from it into A
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(pr.threads)
#endif
      for (long long i = 0; i < (long long) n_off; i++) {
        hX[i] = std::exp(hA[i] - 2.0 * alpha * hX[i] + alpha * alpha * hB[i]);
      }
      for (size_t i = 0; i < nb; i++) {
        bX[i] = std::exp(bA[i] - 2.0 * alpha * bX[i] + alpha * alpha * bB[i]);
      }
      pr.step(hX, bX, hA, bA);
      n_steps++;
      const double el_ext = pr.elbo(hA, bA);
      if (std::isfinite(el_ext) && el_ext >= el0 - 1e-10 * std::abs(el0)) {
        el0 = el_ext;
        accepted = true;
      }
    }
    if (!accepted) {
      hA.swap(hC);
      bA.swap(bC);
      el0 = pr.elbo(hA, bA);
    }
    if (el0 - el_start <= tol * std::abs(el0)) {
      break;
    }
  }
  // back to the lower triangles of H
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(pr.threads)
#endif
  for (int k = 0; k < T0; k++) {
    size_t pos = (size_t) k * pr.n_off_k;
    double* Hk = H + (size_t) k * D * D;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++, pos++) Hk[j + (size_t) d * D] = hA[pos];
    }
  }
  std::copy(bA.begin(), bA.end(), B1);
  return n_steps;
}

VarianceProblem make_problem(int D, int T0, const double* U, const double* a1,
                             const double* b0, const double* a0,
                             const double* Q1, const double* S1,
                             const double* lam, const double* RP,
                             double elbo_const, int threads) {
  VarianceProblem pr;
  pr.D = D;
  pr.T0 = T0;
  pr.U = U;
  pr.a1 = a1;
  pr.b0 = b0;
  pr.a0 = a0;
  pr.Q1 = Q1;
  pr.S1 = S1;
  pr.lam = lam;
  pr.RP = RP;
  pr.elbo_const = elbo_const;
  pr.threads = threads;
  pr.n_off_k = (size_t) D * (D - 1) / 2;
  return pr;
}

}  // namespace

int laplace_variance_inplace(int D, int T0, const double* U, double* H,
                             double* B1, const double* a1, const double* b0,
                             const double* a0, const double* Q1,
                             const double* S1, const double* lam,
                             const double* RP, double elbo_const, double tol,
                             int max_cycles, int threads) {
  VarianceProblem pr = make_problem(D, T0, U, a1, b0, a0, Q1, S1, lam, RP,
                                    elbo_const, threads);
  return variance_loop(pr, H, B1, tol, max_cycles);
}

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
  // zero on and above the diagonal, as before
  NumericVector Hout(H.size(), 0.0);
  Hout.attr("dim") = H.attr("dim");
  for (int k = 0; k < T0; k++) {
    const double* Hk = H.begin() + (size_t) k * D * D;
    double* Ok = Hout.begin() + (size_t) k * D * D;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++) Ok[j + (size_t) d * D] = Hk[j + (size_t) d * D];
    }
  }
  NumericMatrix Bout = clone(B1);
  const int n_steps = laplace_variance_inplace(D, T0, U.begin(), Hout.begin(),
                                               Bout.begin(), a1.begin(),
                                               b0.begin(), a0.begin(),
                                               Q1.begin(), S1.begin(),
                                               lam.begin(), RP.begin(),
                                               elbo_const, tol, max_cycles,
                                               threads);
  return List::create(Named("H") = Hout, Named("B1") = Bout,
                      Named("steps") = n_steps);
}
