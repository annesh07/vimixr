#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include "stick_breaking_loo.h"
using namespace Rcpp;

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
//' @param E expected inverse variances `E[1/tau]` (D x D x T0 array,
//' strictly lower triangular)
//' @param k0 scaling of the prior covariance of the means
//' @param ea mean of the concentration parameter alpha
//' @param va variance of the concentration parameter alpha (0 if alpha is
//' fixed)
//' @param order 0-based order in which the samples are visited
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
                                           const NumericVector& E,
                                           const double k0, const double ea,
                                           const double va,
                                           const IntegerVector& order) {
  const int N = X.nrow();
  const int D = X.ncol();
  const int T0 = P.ncol();
  const int DD = D * D;
  NumericMatrix Pn = clone(P);

  // y = B' x with B = I + U, the residuals of the column regressions
  auto transform = [&](const int k, const double* x, double* y) {
    const double* u = &U[k * DD];
    for (int d = 0; d < D; d++) {
      double s = x[d];
      for (int j = d + 1; j < D; j++) {
        s += u[j + d * D] * x[j];
      }
      y[d] = s;
    }
  };

  // transformed prior means and penalties sum_j E[1/tau_jd] U_jd^2
  std::vector<double> nu(T0 * D), pen(T0 * D, 0.0);
  for (int k = 0; k < T0; k++) {
    transform(k, Mu0.begin(), &nu[k * D]);
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++) {
        const double u = U[k * DD + j + d * D];
        pen[k * D + d] += E[k * DD + j + d * D] * u * u;
      }
    }
  }

  // cluster statistics, on the original and transformed scales
  std::vector<double> RP(T0, 0.0), SX(T0 * D, 0.0), SXX(T0 * D, 0.0);
  std::vector<double> SY(T0 * D, 0.0), SYY(T0 * D, 0.0);
  StickBreakingCounts counts(T0, ea, va);
  std::vector<double> pn(T0), lp(T0), x(D), y(T0 * D);
  for (int n = 0; n < N; n++) {
    for (int d = 0; d < D; d++) {
      x[d] = X(n, d);
    }
    for (int k = 0; k < T0; k++) {
      pn[k] = Pn(n, k);
    }
    counts.move(pn.data(), 1.0);
    for (int k = 0; k < T0; k++) {
      const double p = pn[k];
      transform(k, x.data(), &y[k * D]);
      RP[k] += p;
      for (int d = 0; d < D; d++) {
        const double yd = y[k * D + d];
        SX[k * D + d] += p * x[d];
        SXX[k * D + d] += p * x[d] * x[d];
        SY[k * D + d] += p * yd;
        SYY[k * D + d] += p * yd * yd;
      }
    }
  }

  // kernel of each cluster: means, expected diagonal precisions, sums of
  // the inverse off-diagonal precisions by row, and the part of the
  // log-weight that does not depend on the sample
  std::vector<double> L1(T0 * D), M1(T0 * D), Prec(T0 * D), Hs(T0 * D), Sd(D);
  std::vector<double> cst(T0);
  std::vector<char> dirty(T0, 1);
  auto refresh = [&](const int k) {
    const double kr = k0 + RP[k];
    double c = -0.5 * D / kr;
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
      c += 0.5 * (R::digamma(a1) - std::log(b1));
    }
    for (int j = 0; j < D; j++) {
      double h = 0.0;
      for (int d = 0; d < j; d++) {
        h += 1.0 / (Sd[j] + E[k * DD + j + d * D]);
      }
      Hs[k * D + j] = h;
    }
    cst[k] = c;
    dirty[k] = 0;
  };
  // add sign * p * (x, y) to the statistics of cluster k, flag it if they
  // change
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

  for (int o = 0; o < order.size(); o++) {
    const int n = order[o];
    for (int d = 0; d < D; d++) {
      x[d] = X(n, d);
    }
    for (int k = 0; k < T0; k++) {
      pn[k] = Pn(n, k);
      transform(k, x.data(), &y[k * D]);
    }

    // remove sample n
    counts.move(pn.data(), -1.0);
    for (int k = 0; k < T0; k++) {
      move(k, pn[k], -1.0, &y[k * D]);
    }

    // leave-one-out log-weights
    counts.log_prior(lp.data());
    double lmax = R_NegInf;
    for (int k = 0; k < T0; k++) {
      if (dirty[k]) {
        refresh(k);
      }
      double quad = 0.0;
      for (int d = 0; d < D; d++) {
        const double ry = y[k * D + d] - M1[k * D + d];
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

    // add sample n back
    for (int k = 0; k < T0; k++) {
      pn[k] /= tot_p;
    }
    counts.move(pn.data(), 1.0);
    for (int k = 0; k < T0; k++) {
      move(k, pn[k], 1.0, &y[k * D]);
      Pn(n, k) = pn[k];
    }
  }
  return Pn;
}
