#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

//' Collapsed stick-breaking term of the allocation update, by sample
//'
//' Second-order expansion of the collapsed stick-breaking prior, from the
//' leave-one-out statistics of each sample (cumulative sums in long double).
//'
//' @param P allocation probability matrix (N x T0)
//' @param eni,vni,enj,vnj stick-breaking statistics over all samples
//' @param row_T row sums of P
//' @param W1 posterior shape parameter of the DP concentration alpha
//' @param W2 posterior rate parameter of the DP concentration alpha
//'
//' @return a N x T0 matrix of log-weights
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
 NumericMatrix stick_breaking_rows(const NumericMatrix& P,
                                   const NumericVector& eni,
                                   const NumericVector& vni,
                                   const NumericVector& enj,
                                   const NumericVector& vnj,
                                   const NumericVector& row_T,
                                   const double W1, const double W2) {
   const int N = P.nrow();
   const int T0 = P.ncol();
   NumericMatrix P2(N, T0);
   std::vector<double> sn(T0), P21(T0);
   for (int n = 0; n < N; n++) {
     long double cum = 0.0;
     for (int k = 0; k < T0; k++) {
       cum += P(n, k);
       sn[k] = (double) cum;
     }
     const double tn = row_T[n];
     // variance of the number of samples in clusters k and above
     double p_vge = 0.0;
     for (int k = 0; k < T0; k++) {
       const double pn = P(n, k);
       const double p_eni = eni[k] - pn;
       const double p_vni = vni[k] - pn * (1 - pn);
       const double p_enj = enj[k] - (tn - sn[k]);
       const double p_vnj = vnj[k] - sn[k] * (tn - sn[k]);
       const double e1 = 1 + p_eni;
       const double tot = 1 + p_eni + p_enj + (W1 / W2);
       const double vtot = 0.5 * (p_vge + (W1 / (W2 * W2))) / (tot * tot);
       const double P20 = std::log(e1) - 0.5 * p_vni / (e1 * e1) - std::log(tot) +
         vtot;
       const double ej = (W1 / W2) + p_enj;
       P21[k] = std::log(ej) - 0.5 * (p_vnj + (W1 / (W2 * W2))) / (ej * ej) -
         std::log(tot) + vtot;
       P2(n, k) = P20;
       p_vge = p_vnj;
     }
     long double cum21 = 0.0;
     for (int k = 1; k < T0; k++) {
       cum21 += P21[k - 1];
       P2(n, k) = P2(n, k) + (double) cum21;
     }
   }
   return P2;
 }
