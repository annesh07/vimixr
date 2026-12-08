#include <Rcpp.h>
#include <cmath>
#include <cfloat>
#include <vector>
#include <algorithm>
using namespace Rcpp;

//' Off-diagonal statistics of the Sparse DPMM kernel
//'
//' For each cluster k and each pair i > j, computes
//' v = 1/c0 + |sum_n P(n, k) (x_ni - m_ki) (x_nj - m_kj)
//'             + k0 n_k / (k0 + n_k) (m_ki - Mu0_i) (m_kj - Mu0_j)|,
//' where n_k and m_k are the weight and the weighted mean of cluster k, and
//' returns the sum of v, the sum of 1/v and minus the sum of log(v), as
//' lower_tri_stats(). Samples whose weights are too small to change any v
//' beyond its rounding error are skipped.
//'
//' @param X data matrix (N x D)
//' @param P allocation probability matrix (N x T0)
//' @param Mu0 prior mean (length D)
//' @param k0 scaling of the prior covariance of the means
//' @param c0 prior variance of the off-diagonal precisions
//'
//' @return a T0 x 3 matrix
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
 NumericMatrix sparse_offdiag_stats(const NumericMatrix& X,
                                    const NumericMatrix& P,
                                    const NumericVector& Mu0, const double k0,
                                    const double c0) {
   const int N = X.nrow();
   const int D = X.ncol();
   const int T0 = P.ncol();
   const int npair = D * (D - 1) / 2;
   const double inv_c0 = 1.0 / c0;
   
   // samples in rows, for contiguous access
   std::vector<double> Xr((size_t) N * D);
   for (int n = 0; n < N; n++) {
     for (int d = 0; d < D; d++) {
       Xr[(size_t) n * D + d] = X(n, d);
     }
   }
   
   // a weighted mean lies within the range of each variable, so the squared
   // deviations from it are below R2; weights below thr change no v beyond
   // its rounding error
   double R2 = 0.0;
   for (int d = 0; d < D; d++) {
     double lo = R_PosInf, hi = R_NegInf;
     for (int n = 0; n < N; n++) {
       lo = std::min(lo, X(n, d));
       hi = std::max(hi, X(n, d));
     }
     R2 = std::max(R2, (hi - lo) * (hi - lo));
   }
   double thr = 0.0;
   if (R2 > 0.0 && std::isfinite(inv_c0)) {
     thr = 0.5 * DBL_EPSILON * inv_c0 / (N * R2);
   }
   
   NumericMatrix out(T0, 3);
   std::vector<double> s(npair), m(D), xc(D);
   std::vector<int> rows;
   rows.reserve(N);
   for (int k = 0; k < T0; k++) {
     // weight and weighted mean of the cluster
     rows.clear();
     double nk = 0.0;
     std::fill(m.begin(), m.end(), 0.0);
     for (int n = 0; n < N; n++) {
       const double p = P(n, k);
       if (p <= thr) continue;
       rows.push_back(n);
       nk += p;
       const double* x = &Xr[(size_t) n * D];
       for (int d = 0; d < D; d++) {
         m[d] += p * x[d];
       }
     }
     if (nk > 0.0) {
       for (int d = 0; d < D; d++) {
         m[d] /= nk;
       }
     }
     
     std::fill(s.begin(), s.end(), 0.0);
     for (const int n : rows) {
       const double p = P(n, k);
       const double* x = &Xr[(size_t) n * D];
       for (int d = 0; d < D; d++) {
         xc[d] = x[d] - m[d];
       }
       int idx = 0;
       for (int j = 0; j < D; j++) {
         const double pxj = p * xc[j];
         for (int i = j + 1; i < D; i++) {
           s[idx++] += xc[i] * pxj;
         }
       }
     }
     
     const double w = nk > 0.0 ? k0 * nk / (k0 + nk) : 0.0;
     double s_x = 0.0, s_inv = 0.0, s_logx = 0.0;
     int idx = 0;
     for (int j = 0; j < D; j++) {
       const double dj = m[j] - Mu0[j];
       for (int i = j + 1; i < D; i++) {
         const double v = inv_c0 +
           std::fabs(s[idx++] + w * ((m[i] - Mu0[i]) * dj));
         s_x += v;
         s_inv += 1.0 / v;
         s_logx -= std::log(v);
       }
     }
     out(k, 0) = s_x;
     out(k, 1) = s_inv;
     out(k, 2) = s_logx;
   }
   return out;
 }
