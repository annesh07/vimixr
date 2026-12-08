#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

//' One sequential sweep of the allocation update for the Sparse DPMM
//'
//' Each sample is removed from the cluster statistics and from the collapsed
//' stick-breaking counts, its allocation probabilities are computed from the
//' remaining samples, and it is added back. The logarithms of a cluster are
//' recomputed only when its kernel parameters have changed.
//'
//' @param X data matrix (N x D)
//' @param P allocation probability matrix (N x T0)
//' @param Mu0 prior mean (length D)
//' @param a0 prior shape of the diagonal precisions (length T0)
//' @param b0 prior rate of the diagonal precisions (T0 x D)
//' @param k0 scaling of the prior covariance of the means
//' @param W1 posterior shape of the concentration parameter
//' @param W2 posterior rate of the concentration parameter
//' @param order 0-based order in which the samples are visited
//'
//' @return the updated allocation probability matrix
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
 NumericMatrix sparse_sequential_sweep_cpp(const NumericMatrix& X,
                                           const NumericMatrix& P,
                                           const NumericVector& Mu0,
                                           const NumericVector& a0,
                                           const NumericMatrix& b0,
                                           const double k0, const double W1,
                                           const double W2,
                                           const IntegerVector& order) {
   const int N = X.nrow();
   const int D = X.ncol();
   const int T0 = P.ncol();
   const double ea = W1 / W2;
   const double va = W1 / (W2 * W2);
   NumericMatrix Pn = clone(P);
   
   // cluster statistics and collapsed stick-breaking counts
   std::vector<double> RP(T0, 0.0), SX(T0 * D, 0.0), SXX(T0 * D, 0.0);
   std::vector<double> eni(T0, 0.0), vni(T0, 0.0), enj(T0, 0.0), vnj(T0, 0.0);
   for (int n = 0; n < N; n++) {
     double cum = 0.0;
     for (int k = 0; k < T0; k++) {
       const double p = Pn(n, k);
       cum += p;
       RP[k] += p;
       eni[k] += p;
       vni[k] += p * (1.0 - p);
       enj[k] += 1.0 - cum;
       vnj[k] += cum * (1.0 - cum);
       for (int d = 0; d < D; d++) {
         const double x = X(n, d);
         SX[k * D + d] += p * x;
         SXX[k * D + d] += p * x * x;
       }
     }
   }
   
   // kernel parameters of each cluster: posterior means, expected precisions
   // and the part of the log-weight that does not depend on the sample
   std::vector<double> L1(T0 * D), B1(T0 * D), Prec(T0 * D), cst(T0);
   std::vector<double> A1(T0, R_NaN), KR(T0, R_NaN);
   std::vector<char> dirty(T0, 1);
   auto refresh = [&](const int k) {
     const double a1 = a0[k] + 0.5 * RP[k];
     const double kr = k0 + RP[k];
     bool same = a1 == A1[k] && kr == KR[k];
     for (int d = 0; d < D; d++) {
       const double l1 = (k0 * Mu0[d] + SX[k * D + d]) / kr;
       const double b1 = b0(k, d) + 0.5 * SXX[k * D + d] +
         0.5 * k0 * Mu0[d] * Mu0[d] - 0.5 * kr * l1 * l1;
       same = same && l1 == L1[k * D + d] && b1 == B1[k * D + d];
       L1[k * D + d] = l1;
       B1[k * D + d] = b1;
     }
     dirty[k] = 0;
     if (same) {
       return;
     }
     A1[k] = a1;
     KR[k] = kr;
     const double dg = R::digamma(a1);
     double c = -0.5 * D / kr;
     for (int d = 0; d < D; d++) {
       const double b1 = B1[k * D + d];
       Prec[k * D + d] = a1 / b1;
       c += 0.5 * (dg - std::log(b1));
     }
     cst[k] = c;
   };
   // add sign * p * x to the statistics of cluster k, flag it if they change
   auto move = [&](const int k, const double p, const double sign,
                   const double* x) {
     const double rp = RP[k];
     RP[k] += sign * p;
     bool changed = RP[k] != rp;
     for (int d = 0; d < D; d++) {
       const double sx = SX[k * D + d];
       const double sxx = SXX[k * D + d];
       SX[k * D + d] += sign * p * x[d];
       SXX[k * D + d] += sign * p * x[d] * x[d];
       changed = changed || SX[k * D + d] != sx || SXX[k * D + d] != sxx;
     }
     if (changed) {
       dirty[k] = 1;
     }
   };
   
   std::vector<double> pn(T0), lp(T0), x(D);
   for (int o = 0; o < order.size(); o++) {
     const int n = order[o];
     for (int d = 0; d < D; d++) {
       x[d] = X(n, d);
     }
     for (int k = 0; k < T0; k++) {
       pn[k] = Pn(n, k);
     }
     
     // remove sample n
     double cum = 0.0;
     for (int k = 0; k < T0; k++) {
       cum += pn[k];
       eni[k] -= pn[k];
       vni[k] -= pn[k] * (1.0 - pn[k]);
       enj[k] -= 1.0 - cum;
       vnj[k] -= cum * (1.0 - cum);
       move(k, pn[k], -1.0, x.data());
     }
     
     // leave-one-out log-weights
     double p21cum = 0.0;
     double lmax = R_NegInf;
     for (int k = 0; k < T0; k++) {
       if (dirty[k]) {
         refresh(k);
       }
       double quad = 0.0;
       for (int d = 0; d < D; d++) {
         const double r = x[d] - L1[k * D + d];
         quad += Prec[k * D + d] * r * r;
       }
       const double tot = 1.0 + eni[k] + enj[k] + ea;
       const double vge = k > 0 ? vnj[k - 1] : 0.0;
       const double vtot = 0.5 * (vge + va) / (tot * tot);
       const double p20 = std::log(1.0 + eni[k]) -
         0.5 * vni[k] / ((1.0 + eni[k]) * (1.0 + eni[k])) - std::log(tot) + vtot;
       lp[k] = p20 + p21cum + cst[k] - 0.5 * quad;
       const double p21 = std::log(ea + enj[k]) -
         0.5 * (vnj[k] + va) / ((ea + enj[k]) * (ea + enj[k])) - std::log(tot) +
         vtot;
       p21cum += p21;
       lmax = std::max(lmax, lp[k]);
     }
     double tot_p = 0.0;
     for (int k = 0; k < T0; k++) {
       pn[k] = std::exp(lp[k] - lmax);
       tot_p += pn[k];
     }
     
     // add sample n back
     cum = 0.0;
     for (int k = 0; k < T0; k++) {
       pn[k] /= tot_p;
       cum += pn[k];
       eni[k] += pn[k];
       vni[k] += pn[k] * (1.0 - pn[k]);
       enj[k] += 1.0 - cum;
       vnj[k] += cum * (1.0 - cum);
       move(k, pn[k], 1.0, x.data());
       Pn(n, k) = pn[k];
     }
   }
   return Pn;
 }
