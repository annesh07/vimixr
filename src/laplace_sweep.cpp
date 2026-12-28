#include <RcppEigen.h>
#include <cmath>
#include <vector>
#include "flush_denormals.h"
#include "linalg.h"
#include <algorithm>
#include "stick_breaking_loo.h"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
using Eigen::Map;
using Eigen::MatrixXd;

static const int SWEEP_BLOCK = 256;

//' One sequential sweep of the allocation update for the Laplace Cholesky
//' model
//'
//' The regressions `U` and the expected inverse variances `E[1/tau]` are held
//' fixed. Each sample is removed from the cluster statistics and from the
//' collapsed stick-breaking counts, the means, the posteriors of the squared
//' diagonal of the Cholesky factors and the precisions of its off-diagonal
//' elements are computed from the remaining samples, the allocation
//' probabilities of the sample are updated, and it is added back.
//'
//' @param X data matrix (N x D)
//' @param P allocation probability matrix (N x T0)
//' @param Mu0 prior mean (length D)
//' @param a0,b0 prior shapes and rates of the squared diagonal (T0 x D)
//' @param U regressions (D x D x T0 array, strictly lower triangular)
//' @param H off-diagonal precisions (D x D x T0 array, strictly lower
//' triangular)
//' @param a1,B1 posterior shapes and rates of the squared diagonal (T0 x D)
//' @param lam squared Laplace rates (length T0); E[1/tau] is
//' sqrt(lam / (U^2 a1/B1 + 1/H))
//' @param k0 scaling of the prior covariance of the means
//' @param ea mean of the concentration parameter alpha
//' @param va variance of the concentration parameter alpha (0 if alpha is
//' fixed)
//' @param order 0-based order in which the samples are visited
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//'
//' @return the updated allocation probability matrix
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericMatrix laplace_sequential_sweep_cpp(const NumericMatrix& X,
                                           const NumericMatrix& P,
                                           const NumericVector& Mu0,
                                           const NumericMatrix& a0,
                                           const NumericMatrix& b0,
                                           const NumericVector& U,
                                           const NumericVector& H,
                                           const NumericMatrix& a1,
                                           const NumericMatrix& B1,
                                           const NumericVector& lam,
                                           const double k0, const double ea,
                                           const double va,
                                           const IntegerVector& order,
                                           const int threads, const bool blas) {
  const int N = X.nrow();
  const int D = X.ncol();
  const int T0 = P.ncol();
  const int DD = D * D;
  FlushDenormals ftz_master;
  NumericMatrix Pn = clone(P);
  const Map<const MatrixXd> Xm(X.begin(), N, D);
  const double* Up = U.begin();
  // E[1/tau] = sqrt(lambda^2 / E[L^2]) below the diagonal, with
  // E[L^2] = U^2 a1/B1 + 1/H
  std::vector<double> Ev((size_t) T0 * DD, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for (int k = 0; k < T0; k++) {
    FlushDenormals ftz;
    const double* Uk = Up + (size_t) k * DD;
    const double* Hk = H.begin() + (size_t) k * DD;
    double* Ek = &Ev[(size_t) k * DD];
    for (int d = 0; d < D; d++) {
      const double ep = a1(k, d) / B1(k, d);
      for (int j = d + 1; j < D; j++) {
        const double u = Uk[j + (size_t) d * D];
        const double el2 = u * u * ep + 1.0 / Hk[j + (size_t) d * D];
        Ek[j + (size_t) d * D] = std::sqrt(lam[k] / el2);
      }
    }
  }
  const double* Ep = Ev.data();

  // y = B_k' x with B_k = I + U_k, for a block of samples (rows of Xb) and
  // every cluster, as matrix products: Yb[k] = Xb B_k
  std::vector<MatrixXd> Yb(T0, MatrixXd(SWEEP_BLOCK, D));
  auto transform_block = [&](const MatrixXd& Xb) {
    const int b = Xb.rows();
    if (blas) {
      for (int k = 0; k < T0; k++) {
        Yb[k].topRows(b) = Xb;
        blas_trmm_right_lower(Yb[k].data(), b, D, Up + (size_t) k * DD, D,
                              SWEEP_BLOCK, true);
      }
      return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < T0; k++) {
      FlushDenormals ftz;
      const Map<const MatrixXd> Uk(Up + (size_t) k * DD, D, D);
      Yb[k].topRows(b) = Xb;
      Yb[k].topRows(b).noalias() +=
        Xb * Uk.triangularView<Eigen::StrictlyLower>();
    }
  };

  std::vector<double> nu(T0 * D), pen(T0 * D, 0.0);
  {
    MatrixXd mu(1, D);
    for (int d = 0; d < D; d++) mu(0, d) = Mu0[d];
    transform_block(mu);
    for (int k = 0; k < T0; k++) {
      for (int d = 0; d < D; d++) nu[k * D + d] = Yb[k](0, d);
    }
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for (int k = 0; k < T0; k++) {
    for (int d = 0; d < D; d++) {
      double s = 0.0;
      for (int j = d + 1; j < D; j++) {
        const double u = Up[(size_t) k * DD + j + d * D];
        s += Ep[(size_t) k * DD + j + d * D] * u * u;
      }
      pen[k * D + d] = s;
    }
  }

  std::vector<double> RP(T0, 0.0), SX(T0 * D, 0.0), SXX(T0 * D, 0.0);
  std::vector<double> SY(T0 * D, 0.0), SYY(T0 * D, 0.0);
  StickBreakingCounts counts(T0, ea, va);
  std::vector<double> pn(T0), lp(T0), x(D);
  for (int r0 = 0; r0 < N; r0 += SWEEP_BLOCK) {
    const int b = std::min(SWEEP_BLOCK, N - r0);
    MatrixXd Xb = Xm.middleRows(r0, b);
    transform_block(Xb);
    for (int i = 0; i < b; i++) {
      const int n = r0 + i;
      for (int k = 0; k < T0; k++) pn[k] = Pn(n, k);
      counts.move(pn.data(), 1.0);
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < T0; k++) {
      for (int i = 0; i < b; i++) {
        const int n = r0 + i;
        const double p = Pn(n, k);
        RP[k] += p;
        for (int d = 0; d < D; d++) {
          const double xd = Xm(n, d);
          const double yd = Yb[k](i, d);
          SX[k * D + d] += p * xd;
          SXX[k * D + d] += p * xd * xd;
          SY[k * D + d] += p * yd;
          SYY[k * D + d] += p * yd * yd;
        }
      }
    }
  }

  std::vector<double> L1(T0 * D), M1(T0 * D), Prec(T0 * D), Hs(T0 * D), Sd(D);
  std::vector<double> cst(T0);
  std::vector<char> dirty(T0, 1);
  // Hs[k, j] = f(Sd[j]) with f(s) = sum over d < j of 1/(s + E[j, d]). After
  // an exact evaluation at s0, f(s0 + h) = sum_m (-h)^(m - 1) F_m, with
  // F_m = sum 1/(s0 + E[j, d])^m; the first NT terms are used when
  // |h| <= RT (s0 + min_d E[j, d]), where the rest is below RT^NT F_1 / (1 - RT),
  // about 4e-19 F_1: far below the rounding of the exact sum.
  const int NT = 8;
  const double RT = 5e-3;
  std::vector<double> s0(T0 * D, 0.0), F((size_t) NT * T0 * D, 0.0),
    emin(T0 * D, R_PosInf);
  std::vector<char> known(T0 * D, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for (int k = 0; k < T0; k++) {
    const double* Ek = Ep + (size_t) k * DD;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++) {
        emin[k * D + j] = std::min(emin[k * D + j], Ek[j + (size_t) d * D]);
      }
    }
  }
  // the digamma terms do not depend on d when the prior shapes do not
  std::vector<char> a0_const(T0, 1);
  for (int k = 0; k < T0; k++) {
    for (int d = 1; d < D; d++) {
      if (a0(k, d) != a0(k, 0)) {
        a0_const[k] = 0;
        break;
      }
    }
  }
  const int JB = 64;
  const int njb = (D + JB - 1) / JB;
  std::vector<int> exact_j;
  exact_j.reserve(D);
  auto refresh = [&](const int k) {
    const double kr = k0 + RP[k];
    double c = -0.5 * D / kr;
    double dg = a0_const[k] ? R::digamma(a0(k, 0) + 0.5 * RP[k]) : 0.0;
    for (int d = 0; d < D; d++) {
      const double l1 = (k0 * Mu0[d] + SX[k * D + d]) / kr;
      const double m1 = (k0 * nu[k * D + d] + SY[k * D + d]) / kr;
      L1[k * D + d] = l1;
      M1[k * D + d] = m1;
      Sd[d] = SXX[k * D + d] + k0 * Mu0[d] * Mu0[d] - kr * l1 * l1;
      const double a1 = a0(k, d) + 0.5 * RP[k];
      const double b1 = b0(k, d) + 0.5 * (SYY[k * D + d] +
        k0 * nu[k * D + d] * nu[k * D + d] - kr * m1 * m1 + pen[k * D + d]);
      Prec[k * D + d] = a1 / b1;
      c += 0.5 * ((a0_const[k] ? dg : R::digamma(a1)) - std::log(b1));
    }
    const double* Ek = Ep + (size_t) k * DD;
    double* H = &Hs[k * D];
    exact_j.clear();
    for (int j = 1; j < D; j++) {
      const int kj = k * D + j;
      const double den = s0[kj] + emin[kj];
      const double h = Sd[j] - s0[kj];
      if (known[kj] && den > 0 && std::abs(h) <= RT * den) {
        const double* Fk = &F[(size_t) NT * kj];
        double t = Fk[NT - 1];
        for (int m = NT - 2; m >= 0; m--) t = Fk[m] - h * t;
        H[j] = t;
      } else {
        exact_j.push_back(j);
      }
    }
    H[0] = 0.0;
    const int ne = exact_j.size();
    if (ne > D / 8) {
      // all the columns, by blocks of j so that E is read by columns
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if (D >= 256)
#endif
      for (int jb = 0; jb < njb; jb++) {
        FlushDenormals ftz;
        const int j0 = jb * JB;
        const int j1 = std::min(D, j0 + JB);
        double f[NT][JB];
        for (int m = 0; m < NT; m++)
          for (int j = 0; j < JB; j++) f[m][j] = 0.0;
        for (int d = 0; d < j1 - 1; d++) {
          const double* Ed = Ek + (size_t) d * D;
          for (int j = std::max(j0, d + 1); j < j1; j++) {
            const double iv = 1.0 / (Sd[j] + Ed[j]);
            double pw = iv;
            for (int m = 0; m < NT; m++) {
              f[m][j - j0] += pw;
              pw *= iv;
            }
          }
        }
        for (int j = j0; j < j1; j++) {
          const int kj = k * D + j;
          H[j] = f[0][j - j0];
          for (int m = 0; m < NT; m++) F[(size_t) NT * kj + m] = f[m][j - j0];
          s0[kj] = Sd[j];
          known[kj] = 1;
        }
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8) num_threads(threads) if (ne * D >= 65536)
#endif
      for (int i = 0; i < ne; i++) {
        FlushDenormals ftz;
        const int j = exact_j[i];
        const int kj = k * D + j;
        double f[NT];
        for (int m = 0; m < NT; m++) f[m] = 0.0;
        for (int d = 0; d < j; d++) {
          const double iv = 1.0 / (Sd[j] + Ek[j + (size_t) d * D]);
          double pw = iv;
          for (int m = 0; m < NT; m++) {
            f[m] += pw;
            pw *= iv;
          }
        }
        H[j] = f[0];
        for (int m = 0; m < NT; m++) F[(size_t) NT * kj + m] = f[m];
        s0[kj] = Sd[j];
        known[kj] = 1;
      }
    }
    cst[k] = c;
    dirty[k] = 0;
  };
  auto move = [&](const int k, const double p, const double sign,
                  const double* yk) {
    const double rp = RP[k];
    RP[k] += sign * p;
    bool changed = RP[k] != rp;
    for (int d = 0; d < D; d++) {
      const double s[4] = {SX[k * D + d], SXX[k * D + d], SY[k * D + d],
                           SYY[k * D + d]};
      SX[k * D + d] += sign * p * x[d];
      SXX[k * D + d] += sign * p * x[d] * x[d];
      SY[k * D + d] += sign * p * yk[d];
      SYY[k * D + d] += sign * p * yk[d] * yk[d];
      changed = changed || SX[k * D + d] != s[0] || SXX[k * D + d] != s[1] ||
        SY[k * D + d] != s[2] || SYY[k * D + d] != s[3];
    }
    if (changed) {
      dirty[k] = 1;
    }
  };

  std::vector<double> yv(T0 * D);
  const int n_order = order.size();
  for (int o0 = 0; o0 < n_order; o0 += SWEEP_BLOCK) {
    const int b = std::min(SWEEP_BLOCK, n_order - o0);
    MatrixXd Xb(b, D);
    for (int i = 0; i < b; i++) Xb.row(i) = Xm.row(order[o0 + i]);
    transform_block(Xb);
    for (int i = 0; i < b; i++) {
      const int n = order[o0 + i];
      for (int d = 0; d < D; d++) {
        x[d] = Xm(n, d);
      }
      for (int k = 0; k < T0; k++) {
        pn[k] = Pn(n, k);
        for (int d = 0; d < D; d++) yv[k * D + d] = Yb[k](i, d);
      }

      counts.move(pn.data(), -1.0);
      for (int k = 0; k < T0; k++) {
        move(k, pn[k], -1.0, &yv[k * D]);
      }

      counts.log_prior(lp.data());
      double lmax = R_NegInf;
      for (int k = 0; k < T0; k++) {
        if (dirty[k]) {
          refresh(k);
        }
        double quad = 0.0;
        for (int d = 0; d < D; d++) {
          const double ry = yv[k * D + d] - M1[k * D + d];
          const double rx = x[d] - L1[k * D + d];
          quad += Prec[k * D + d] * ry * ry + Hs[k * D + d] * rx * rx;
        }
        lp[k] = lp[k] + cst[k] - 0.5 * quad;
        lmax = std::max(lmax, lp[k]);
      }
      double tot_p = 0.0;
      for (int k = 0; k < T0; k++) {
        pn[k] = std::exp(lp[k] - lmax);
        tot_p += pn[k];
      }

      for (int k = 0; k < T0; k++) {
        pn[k] /= tot_p;
      }
      counts.move(pn.data(), 1.0);
      for (int k = 0; k < T0; k++) {
        move(k, pn[k], 1.0, &yv[k * D]);
        Pn(n, k) = pn[k];
      }
    }
  }
  return Pn;
}
