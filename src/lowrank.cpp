// Kernels of the cluster-specific Inverse-Wishart (M6) and Cholesky
// Normal-Gamma (M8) models.
//
// The scale matrix of a cluster is V = A + Z'Z, with A diagonal (the prior
// scale and the jitter) and Z the (n + 1) x D matrix of the weighted and
// centred samples of the cluster and of the prior term of its mean. When n is
// small compared with D (fewer samples in the cluster than dimensions), the
// quantities of the ELBO and of the allocations follow exactly from the
// (n + 1) x (n + 1) matrix K = I + Z A^{-1} Z' (Woodbury identity), at a cost
// O(n^2 D + N n D) instead of O(D^3) for the Cholesky factor of V. The
// variational parameters (V itself) are still formed and stored.
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#include "flush_denormals.h"
#include "linalg.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

Eigen::MatrixXd quad_forms_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                               const Eigen::Map<Eigen::MatrixXd> M,
                               const Eigen::Map<Eigen::VectorXd> G,
                               const Eigen::Map<Eigen::MatrixXd> V,
                               const int threads, const bool blas,
                               const bool upper);
void lower_tcrossprod_into(const double* G, int D, double* E, int threads,
                           bool blas);
void gemm_ld(double* C, int ldc, int m, int n, int k, const double* A,
             int lda, bool transA, const double* B, int ldb, bool blas,
             int threads);
Eigen::MatrixXd weighted_scatter_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                     const Eigen::Map<Eigen::VectorXd> w,
                                     const Eigen::Map<Eigen::VectorXd> m,
                                     const double thr, const int threads,
                                     const bool blas);

namespace {

typedef Eigen::Ref<MatrixXd, 0, Eigen::OuterStride<> > RefMat;

// inverse of an upper triangular matrix in place, by halves: the
// off-diagonal block is -A11^{-1} A12 A22^{-1}, by matrix products that run
// in parallel
void triinv_upper_eigen(RefMat A, int threads) {
  const int n = A.rows();
  if (n <= 96) {
    MatrixXd I = MatrixXd::Identity(n, n);
    A.triangularView<Eigen::Upper>().solveInPlace(I);
    A = I;
    return;
  }
  const int h = n / 2;
  triinv_upper_eigen(A.topLeftCorner(h, h), threads);
  triinv_upper_eigen(A.bottomRightCorner(n - h, n - h), threads);
  Eigen::setNbThreads(threads);
  MatrixXd A11 = A.topLeftCorner(h, h).triangularView<Eigen::Upper>();
  MatrixXd A22 = A.bottomRightCorner(n - h, n - h).triangularView<Eigen::Upper>();
  MatrixXd T;
  T.noalias() = A.topRightCorner(h, n - h) * A22;
  A.topRightCorner(h, n - h).noalias() = -(A11 * T);
  A.bottomLeftCorner(n - h, h).setZero();
}

}  // namespace

// whether the strictly upper triangle of A (D x D) is zero
bool upper_is_zero(const double* A, int D) {
  for (int j = 1; j < D; j++) {
    const double* a = A + (size_t) j * D;
    for (int i = 0; i < j; i++) {
      if (a[i] != 0.0) return false;
    }
  }
  return true;
}

// inverse of an upper triangular matrix (D x D) in place: LAPACK or Eigen
// (for a diagonal matrix, the reciprocals of the diagonal, as both give)
void tri_inverse_upper_inplace(double* A, int D, bool blas, int threads) {
  if (D == 0) return;
  if (upper_is_zero(A, D)) {
    for (int j = 0; j < D; j++) {
      if (A[j + (size_t) j * D] == 0.0) Rcpp::stop("singular triangular matrix");
      A[j + (size_t) j * D] = 1.0 / A[j + (size_t) j * D];
    }
    return;
  }
  if (blas) {
    if (lapack_trtri_upper(A, D) != 0) Rcpp::stop("singular triangular matrix");
    return;
  }
  Map<MatrixXd> Am(A, D, D);
  for (int j = 0; j < D; j++) {
    if (Am(j, j) == 0.0) Rcpp::stop("singular triangular matrix");
  }
  triinv_upper_eigen(Am, threads);
}

// upper Cholesky factor R (A = R'R) of A (D x D) in place, zero below the
// diagonal: LAPACK (as chol()) or Eigen
void chol_upper_inplace(double* A, int D, bool blas) {
  if (D == 0) return;
  Map<MatrixXd> Am(A, D, D);
  if (upper_is_zero(A, D)) {
    // a diagonal matrix: the square roots of the diagonal, as both give
    for (int j = 0; j < D; j++) {
      const double a = A[j + (size_t) j * D];
      if (!(a > 0.0)) Rcpp::stop("the leading minor is not positive");
      A[j + (size_t) j * D] = std::sqrt(a);
    }
    Am.triangularView<Eigen::StrictlyLower>().setZero();
    return;
  }
  if (blas) {
    if (lapack_potrf_upper(A, D) != 0) {
      Rcpp::stop("the leading minor is not positive");
    }
  } else {
    Eigen::LLT<MatrixXd, Eigen::Upper> llt(Am);
    if (llt.info() != Eigen::Success) {
      Rcpp::stop("the leading minor is not positive");
    }
    Am = llt.matrixU();
  }
  Am.triangularView<Eigen::StrictlyLower>().setZero();
}

namespace {

// Z (rows with weight above 1e-12, then the prior term of the mean): the
// matrix with Z'Z = the scatter of the cluster around m plus
// k0 (m - Mu0)(m - Mu0)'
MatrixXd cluster_rows(const Map<MatrixXd>& X, const double* w,
                      const VectorXd& m, const Map<VectorXd>& Mu0,
                      const double k0) {
  const int N = X.rows();
  const int D = X.cols();
  std::vector<int> rows;
  for (int n = 0; n < N; n++) {
    if (w[n] > 1e-12) rows.push_back(n);
  }
  const int nz = rows.size() + 1;
  MatrixXd Z(nz, D);
  for (int i = 0; i < nz - 1; i++) {
    const int n = rows[i];
    Z.row(i) = std::sqrt(w[n]) * (X.row(n) - m.transpose());
  }
  Z.row(nz - 1) = std::sqrt(k0) * (m - Mu0).transpose();
  return Z;
}

// x'y with a long double sum, as sum(x*y) in R
double ldot(const VectorXd& x, const VectorXd& y) {
  long double s = 0.0;
  for (int i = 0; i < x.size(); i++) s += x[i] * y[i];
  return (double) s;
}

int cluster_size(const double* w, int N) {
  int n = 0;
  for (int i = 0; i < N; i++) {
    if (w[i] > 1e-12) n++;
  }
  return n;
}

}  // namespace

//' Scale matrices of the cluster-specific Inverse-Wishart model
//'
//' V1[, , k] = V0 + S_k + k0 (m_k - Mu0)(m_k - Mu0)' + diag(1e-6, D), with
//' S_k the weighted scatter matrix of the samples around m_k (weights above
//' 1e-12), in the same order of operations as in R.
//'
//' @param X data (N x D)
//' @param P allocation probabilities (N x T0)
//' @param L1 means (T0 x D)
//' @param Mu0 prior mean (length D)
//' @param k0 scaling of the prior covariance of the means
//' @param V0 prior scale (D x D)
//' @param threads number of threads
//' @param blas use R's BLAS
//' @return a D x D x T0 array
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector iw_scale_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                 const Eigen::Map<Eigen::MatrixXd> P,
                                 const Eigen::Map<Eigen::MatrixXd> L1,
                                 const Eigen::Map<Eigen::VectorXd> Mu0,
                                 const double k0,
                                 const Eigen::Map<Eigen::MatrixXd> V0,
                                 const int threads, const bool blas) {
  FlushDenormals ftz;
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  Rcpp::NumericVector out(Rcpp::no_init(DD * T0));
  out.attr("dim") = Rcpp::IntegerVector::create(D, D, T0);
  for (int k = 0; k < T0; k++) {
    VectorXd m = L1.row(k).transpose();
    VectorXd w = P.col(k);
    Map<VectorXd> wm(w.data(), w.size()), mm(m.data(), D);
    MatrixXd S = weighted_scatter_cpp(X, wm, mm, 1e-12, threads, blas);
    VectorXd dv = m - Mu0;
    double* Vk = out.begin() + DD * k;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int j = 0; j < D; j++) {
      for (int i = 0; i < D; i++) {
        double v = (V0(i, j) + S(i, j)) + k0 * (dv[i] * dv[j]);
        if (i == j) v = v + 1e-6;
        Vk[i + (size_t) j * D] = v;
      }
    }
  }
  return out;
}

//' Kernel quantities of the cluster-specific Inverse-Wishart model
//'
//' For each cluster: E[C0^{-1}] = nu1 V1^{-1}, the quadratic forms of the
//' samples around the mean (N x T0), logdet(V1), m' E m, m' E Mu0,
//' Mu0' E Mu0 and tr(V0 E), with E = E[C0^{-1}]. From the Cholesky factor of
//' V1[, , k] or, when P is given, V0 is diagonal and the cluster has fewer
//' samples than a third of D, exactly from the (n + 1) x (n + 1) matrix
//' K = I + Z A^{-1} Z' with A = V0 + diag(1e-6), V1 = A + Z'Z.
//'
//' @param X data (N x D)
//' @param P allocation probabilities (N x T0), or a 0 x 0 matrix
//' @param L1 means (T0 x D)
//' @param Mu0 prior mean (length D)
//' @param k0 scaling of the prior covariance of the means
//' @param V1 scale matrices (D x D x T0)
//' @param V0 prior scale (D x D)
//' @param V0_diag whether V0 is diagonal
//' @param nu1 degrees of freedom (length T0)
//' @param threads number of threads
//' @param blas use R's BLAS and LAPACK
//' @return a list with quad, logdet_V1, mLm, mLmu, muLmu, trV0L (by cluster),
//' lowrank (whether the cluster used the small matrix) and W: for those
//' clusters W = L^{-1} Z A^{-1/2} with K = L L', NULL for the others
//' @noRd
// [[Rcpp::export]]
Rcpp::List iw_stats_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                        const Eigen::Map<Eigen::MatrixXd> P,
                        const Eigen::Map<Eigen::MatrixXd> L1,
                        const Eigen::Map<Eigen::VectorXd> Mu0,
                        const double k0, const Rcpp::NumericVector& V1,
                        const Eigen::Map<Eigen::MatrixXd> V0,
                        const bool V0_diag,
                        const Eigen::Map<Eigen::VectorXd> nu1,
                        const int threads, const bool blas) {
  FlushDenormals ftz;
  const int N = X.rows();
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  if ((size_t) V1.size() != DD * T0) Rcpp::stop("V1 must be a D x D x T0 array");
  const bool has_P = P.rows() == N && P.cols() == T0;
  MatrixXd quad(N, T0);
  VectorXd logdet(T0), mLm(T0), mLmu(T0), muLmu(T0), trV0L(T0);
  Rcpp::LogicalVector lowrank(T0);
  Rcpp::List Wl(T0);
  MatrixXd G;
  for (int k = 0; k < T0; k++) {
    VectorXd m = L1.row(k).transpose();
    const bool lr = has_P && V0_diag &&
      3 * (cluster_size(P.col(k).data(), N) + 1) <= D;
    lowrank[k] = lr;
    if (lr) {
      MatrixXd Z = cluster_rows(X, P.col(k).data(), m, Mu0, k0);
      const int nz = Z.rows();
      VectorXd a(D), sa(D);
      for (int d = 0; d < D; d++) {
        a[d] = V0(d, d) + 1e-6;
        sa[d] = std::sqrt(a[d]);
      }
      MatrixXd Zt = Z * sa.cwiseInverse().asDiagonal();
      MatrixXd K = MatrixXd::Identity(nz, nz);
      K.selfadjointView<Eigen::Lower>().rankUpdate(Zt);
      Eigen::LLT<MatrixXd> llt(K);
      if (llt.info() != Eigen::Success) Rcpp::stop("K is not positive definite");
      MatrixXd W = Zt;
      llt.matrixL().solveInPlace(W);
      // sums in long double, as sum() in R
      long double ld = 0.0, lk = 0.0;
      for (int d = 0; d < D; d++) ld += std::log(a[d]);
      const MatrixXd& Lk = llt.matrixLLT();
      for (int r = 0; r < nz; r++) lk += std::log(Lk(r, r));
      logdet[k] = (double) (ld + 2.0L * lk);
      long double tr = 0.0;
      for (int d = 0; d < D; d++) {
        tr += V0(d, d) * (1.0 - W.col(d).squaredNorm()) / a[d];
      }
      trV0L[k] = nu1[k] * (double) tr;
      VectorXd mt = m.cwiseQuotient(sa), ut = Mu0.cwiseQuotient(sa);
      VectorXd cm = W * mt, cu = W * ut;
      mLm[k] = nu1[k] * (ldot(mt, mt) - ldot(cm, cm));
      mLmu[k] = nu1[k] * (ldot(mt, ut) - ldot(cm, cu));
      muLmu[k] = nu1[k] * (ldot(ut, ut) - ldot(cu, cu));
      // the samples, by blocks of rows
      const int RB = 1024;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
#endif
      for (int r0 = 0; r0 < N; r0 += RB) {
        FlushDenormals ftz2;
        const int b = std::min(RB, N - r0);
        MatrixXd Y = X.middleRows(r0, b);
        Y.rowwise() -= m.transpose();
        Y = Y * sa.cwiseInverse().asDiagonal();
        MatrixXd C = Y * W.transpose();
        quad.block(r0, k, b, 1) = nu1[k] * (Y.rowwise().squaredNorm() -
          C.rowwise().squaredNorm());
      }
      Wl[k] = W;
    } else {
      // Cholesky factor V1 = R'R; E = G G' with G = sqrt(nu1) R^{-1}
      G = Map<const MatrixXd>(V1.begin() + DD * k, D, D);
      chol_upper_inplace(G.data(), D, blas);
      long double ld = 0.0;
      for (int d = 0; d < D; d++) ld += std::log(G(d, d));
      logdet[k] = 2.0 * (double) ld;
      tri_inverse_upper_inplace(G.data(), D, blas, threads);
      G *= std::sqrt(nu1[k]);
      VectorXd Gm = G.transpose() * m, Gu = G.transpose() * Mu0;
      mLm[k] = ldot(Gm, Gm);
      mLmu[k] = ldot(Gm, Gu);
      muLmu[k] = ldot(Gu, Gu);
      if (V0_diag) {
        long double tr = 0.0;
        for (int d = 0; d < D; d++) tr += V0(d, d) * G.row(d).squaredNorm();
        trV0L[k] = (double) tr;
      } else {
        Eigen::setNbThreads(threads);
        MatrixXd VG = V0 * G;
        trV0L[k] = VG.cwiseProduct(G).sum();
      }
      MatrixXd Mm = m.transpose(), Vm(0, 0);
      Map<MatrixXd> Mmap(Mm.data(), 1, D), Vmap(Vm.data(), 0, 0);
      Map<VectorXd> Gmap(G.data(), DD);
      quad.col(k) = quad_forms_cpp(X, Mmap, Gmap, Vmap, threads, blas,
                                   true).col(0);
    }
  }
  return Rcpp::List::create(Rcpp::Named("quad") = quad,
                            Rcpp::Named("logdet_V1") = logdet,
                            Rcpp::Named("mLm") = mLm,
                            Rcpp::Named("mLmu") = mLmu,
                            Rcpp::Named("muLmu") = muLmu,
                            Rcpp::Named("trV0L") = trV0L,
                            Rcpp::Named("lowrank") = lowrank,
                            Rcpp::Named("W") = Wl);
}

//' Inverses of symmetric positive definite matrices
//'
//' For each slice of A: chol2inv(chol(A[, , k])) with LAPACK, or from the
//' Cholesky factor by Eigen: A^{-1} = R^{-1} R^{-T}.
//'
//' @param A D x D x T0 array
//' @param threads number of threads
//' @param blas use LAPACK
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector spd_inverse_all_cpp(const Rcpp::NumericVector& A,
                                        const int threads, const bool blas) {
  FlushDenormals ftz;
  Rcpp::IntegerVector dim = A.attr("dim");
  if (dim.size() != 3 || dim[0] != dim[1]) Rcpp::stop("A must be D x D x T0");
  const int D = dim[0];
  const int T0 = dim[2];
  const size_t DD = (size_t) D * D;
  Rcpp::NumericVector out(Rcpp::no_init(DD * T0));
  out.attr("dim") = dim;
  MatrixXd R;
  for (int k = 0; k < T0; k++) {
    Map<MatrixXd> O(out.begin() + DD * k, D, D);
    R = Map<const MatrixXd>(A.begin() + DD * k, D, D);
    chol_upper_inplace(R.data(), D, blas);
    if (blas) {
      if (lapack_potri_upper(R.data(), D) != 0) Rcpp::stop("singular matrix");
      O = R.selfadjointView<Eigen::Upper>();
    } else {
      // with U = R^{-1} upper triangular and J the reversal, U U' = J G G' J
      // with G = J U J lower triangular
      tri_inverse_upper_inplace(R.data(), D, false, threads);
      MatrixXd Gr(D, D), E(D, D);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < D; i++) Gr(i, j) = R(D - 1 - i, D - 1 - j);
      }
      lower_tcrossprod_into(Gr.data(), D, E.data(), threads, false);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < D; i++) O(i, j) = E(D - 1 - i, D - 1 - j);
      }
    }
  }
  return out;
}

//' Scale matrices of the cluster-specific Cholesky Normal-Gamma model
//'
//' M[, , k] = S_k + k0 (m_k - Mu0)(m_k - Mu0)' + diag(1/c0, D), with S_k
//' the weighted scatter matrix of the samples around m_k (weights above
//' 1e-12), in the same order of operations as in R.
//'
//' @inheritParams iw_scale_cpp
//' @param c0 prior variance of the off-diagonal elements
//' @return a D x D x T0 array
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector offd_scale_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                   const Eigen::Map<Eigen::MatrixXd> P,
                                   const Eigen::Map<Eigen::MatrixXd> L1,
                                   const Eigen::Map<Eigen::VectorXd> Mu0,
                                   const double k0, const double c0,
                                   const int threads, const bool blas) {
  FlushDenormals ftz;
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  const double ic0 = 1 / c0;
  Rcpp::NumericVector out(Rcpp::no_init(DD * T0));
  out.attr("dim") = Rcpp::IntegerVector::create(D, D, T0);
  for (int k = 0; k < T0; k++) {
    VectorXd m = L1.row(k).transpose();
    VectorXd w = P.col(k);
    Map<VectorXd> wm(w.data(), w.size()), mm(m.data(), D);
    MatrixXd S = weighted_scatter_cpp(X, wm, mm, 1e-12, threads, blas);
    VectorXd dv = m - Mu0;
    double* Mk = out.begin() + DD * k;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int j = 0; j < D; j++) {
      for (int i = 0; i < D; i++) {
        double v = S(i, j) + k0 * (dv[i] * dv[j]);
        if (i == j) v = v + ic0;
        Mk[i + (size_t) j * D] = v;
      }
    }
  }
  return out;
}

//' Cholesky Normal-Gamma factor of a cluster with few samples
//'
//' With M = Z'Z + I/c0 (Z: the weighted and centred samples of the cluster,
//' weights above 1e-12, then the prior term of the mean) and the variables in
//' reverse order, variable e (t = D - e in reverse order) regressed on those
//' after it (P = (e + 1):D) has residual variance r2[t] = M[e, e] -
//' M[e, P] M[P, P]^{-1} M[P, e] = 1/c0 + z_e' g_e and regression
//' coefficients beta_e = c0 Z_P' g_e, with z_e = Z[, e], g_e = K_P^{-1} z_e
//' and K_P = I + c0 Z_P Z_P' (Woodbury identity). K_P grows by one rank-one
//' term per variable, so its Cholesky factor is updated in O(n^2). Returns
//' r2 and t2 = 1 + |beta_e|^2 in reverse order (as chol_ng_factor() and
//' chol_ng_moments()), and Z and the g_e (columns of g) for the quadratic
//' forms.
//'
//' @param X data (N x D)
//' @param w weights of the samples (length N)
//' @param m mean of the cluster (length D)
//' @param Mu0 prior mean (length D)
//' @param k0 scaling of the prior covariance of the mean
//' @param c0 prior variance of the off-diagonal elements
//' @noRd
// [[Rcpp::export]]
Rcpp::List chol_ng_lowrank_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                               const Eigen::Map<Eigen::VectorXd> w,
                               const Eigen::Map<Eigen::VectorXd> m,
                               const Eigen::Map<Eigen::VectorXd> Mu0,
                               const double k0, const double c0) {
  FlushDenormals ftz;
  const int D = X.cols();
  VectorXd mv = m;
  MatrixXd Z = cluster_rows(X, w.data(), mv, Mu0, k0);
  const int nz = Z.rows();
  MatrixXd L = MatrixXd::Identity(nz, nz);
  MatrixXd C = MatrixXd::Zero(nz, nz);
  MatrixXd g(nz, D);
  VectorXd r2(D), t2(D), v(nz), h(nz), Cg(nz);
  const double sc0 = std::sqrt(c0);
  const double ic0 = 1 / c0;
  for (int t = 0; t < D; t++) {
    const int e = D - 1 - t;
    // g_e = K^{-1} z_e with K = L L'
    h = L.triangularView<Eigen::Lower>().solve(Z.col(e));
    g.col(t) = L.triangularView<Eigen::Lower>().transpose().solve(h);
    r2[t] = ic0 + Z.col(e).dot(g.col(t));
    Cg.noalias() = C.selfadjointView<Eigen::Lower>() * g.col(t);
    t2[t] = 1.0 + c0 * c0 * g.col(t).dot(Cg);
    // K <- K + c0 z_e z_e' (rank-one update of L), C <- C + z_e z_e'
    v = sc0 * Z.col(e);
    for (int k = 0; k < nz; k++) {
      const double lkk = L(k, k);
      const double r = std::sqrt(lkk * lkk + v[k] * v[k]);
      const double c = r / lkk;
      const double s = v[k] / lkk;
      L(k, k) = r;
      for (int i = k + 1; i < nz; i++) {
        L(i, k) = (L(i, k) + s * v[i]) / c;
        v[i] = c * v[i] - s * L(i, k);
      }
    }
    C.selfadjointView<Eigen::Lower>().rankUpdate(Z.col(e));
  }
  return Rcpp::List::create(Rcpp::Named("r2") = r2, Rcpp::Named("t2") = t2,
                            Rcpp::Named("Z") = Z, Rcpp::Named("g") = g);
}

//' Quadratic forms of the Cholesky Normal-Gamma kernel of a cluster with few
//' samples
//'
//' sum_t w[t] res_t(y)^2 for y = x_n - m (each sample) and y = m - Mu0, with
//' res_t(y) = y_e - c0 g_e' Z_P y_P the residual of the regression of
//' variable e = D - t on the variables after it (see chol_ng_lowrank_cpp()):
//' the quadratic forms |G' y|^2 of chol_ng_moments(), from Z and g.
//'
//' @param X data (N x D)
//' @param m mean of the cluster (length D)
//' @param Mu0 prior mean (length D)
//' @param Z,g from chol_ng_lowrank_cpp()
//' @param wt weights w of chol_ng_moments() (length D, reverse order)
//' @param c0 prior variance of the off-diagonal elements
//' @param threads number of threads
//' @return a list with quad (length N) and dLd
//' @noRd
// [[Rcpp::export]]
Rcpp::List chol_ng_lowrank_quad_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                    const Eigen::Map<Eigen::VectorXd> m,
                                    const Eigen::Map<Eigen::VectorXd> Mu0,
                                    const Eigen::Map<Eigen::MatrixXd> Z,
                                    const Eigen::Map<Eigen::MatrixXd> g,
                                    const Eigen::Map<Eigen::VectorXd> wt,
                                    const double c0, const int threads) {
  FlushDenormals ftz;
  const int N = X.rows();
  const int D = X.cols();
  const int nz = Z.rows();
  VectorXd quad = VectorXd::Zero(N);
  const int RB = 256;
  const int nb = (N + RB - 1) / RB;
  // the samples by blocks, then y = m - Mu0 (block nb)
  double dLd = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
#endif
  for (int blk = 0; blk <= nb; blk++) {
    FlushDenormals ftz2;
    const int r0 = blk * RB;
    const int b = blk < nb ? std::min(RB, N - r0) : 1;
    // B = Z_P Y_P' (nz x b) for the variables already passed
    MatrixXd B = MatrixXd::Zero(nz, b);
    VectorXd q = VectorXd::Zero(b), y(b), res(b);
    for (int t = 0; t < D; t++) {
      const int e = D - 1 - t;
      if (blk < nb) {
        for (int i = 0; i < b; i++) y[i] = X(r0 + i, e) - m[e];
      } else {
        y[0] = m[e] - Mu0[e];
      }
      res.noalias() = B.transpose() * g.col(t);
      res = y - c0 * res;
      q += wt[t] * res.cwiseProduct(res);
      B.noalias() += Z.col(e) * y.transpose();
    }
    if (blk < nb) {
      quad.segment(r0, b) = q;
    } else {
      dLd = q[0];
    }
  }
  return Rcpp::List::create(Rcpp::Named("quad") = quad,
                            Rcpp::Named("dLd") = dLd);
}

//' Inverses of the scale matrices of the cluster-specific Inverse-Wishart
//' model
//'
//' V1[, , k]^{-1} = A^{-1/2} (I - W'W) A^{-1/2} (Woodbury identity) for the
//' clusters with W (see iw_stats_cpp()), chol2inv(chol(V1[, , k])) for the
//' others, see spd_inverse_all_cpp().
//'
//' @param V1 scale matrices (D x D x T0)
//' @param W list of length T0 of the matrices W, or NULL
//' @param a diagonal of A, V0 + diag(1e-6)
//' @param threads number of threads
//' @param blas use R's BLAS and LAPACK
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector iw_inverse_all_cpp(const Rcpp::NumericVector& V1,
                                       const Rcpp::List& W,
                                       const Eigen::Map<Eigen::VectorXd> a,
                                       const int threads, const bool blas) {
  FlushDenormals ftz;
  Rcpp::IntegerVector dim = V1.attr("dim");
  const int D = dim[0];
  const int T0 = dim[2];
  const size_t DD = (size_t) D * D;
  Rcpp::NumericVector out(Rcpp::no_init(DD * T0));
  out.attr("dim") = dim;
  VectorXd isa = a.cwiseSqrt().cwiseInverse();
  MatrixXd R;
  for (int k = 0; k < T0; k++) {
    Map<MatrixXd> O(out.begin() + DD * k, D, D);
    if (W.size() == T0 && !Rf_isNull(W[k])) {
      const Map<MatrixXd> Wk(Rcpp::as<Map<MatrixXd> >(W[k]));
      O.setZero();
      O.selfadjointView<Eigen::Lower>().rankUpdate(Wk.transpose(), -1.0);
      O.diagonal().array() += 1.0;
      O.triangularView<Eigen::StrictlyUpper>() = O.transpose();
      O = isa.asDiagonal() * O * isa.asDiagonal();
      continue;
    }
    R = Map<const MatrixXd>(V1.begin() + DD * k, D, D);
    chol_upper_inplace(R.data(), D, blas);
    if (blas) {
      if (lapack_potri_upper(R.data(), D) != 0) Rcpp::stop("singular matrix");
      O = R.selfadjointView<Eigen::Upper>();
    } else {
      tri_inverse_upper_inplace(R.data(), D, false, threads);
      MatrixXd Gr(D, D), E(D, D);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < D; i++) Gr(i, j) = R(D - 1 - i, D - 1 - j);
      }
      lower_tcrossprod_into(Gr.data(), D, E.data(), threads, false);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < D; i++) O(i, j) = E(D - 1 - i, D - 1 - j);
      }
    }
  }
  return out;
}

//' Expected precision of the Cholesky Normal-Gamma kernel of a cluster with
//' few samples
//'
//' E[Lambda] = sum_e w_e tau_e tau_e', tau_e = e_e - beta_e (see
//' chol_ng_lowrank_cpp()): for i > j, E[i, j] = z_i' v_j with
//' v_j = c0^2 Q_j z_j - c0 w_j g_j and Q_j = sum_{e < j} w_e g_e g_e', and
//' E[j, j] = w_j + c0^2 z_j' Q_j z_j; O(D^2 n) instead of O(D^3).
//'
//' @param Z,g from chol_ng_lowrank_cpp()
//' @param wt weights w of chol_ng_moments() (length D, reverse order)
//' @param c0 prior variance of the off-diagonal elements
//' @param threads number of threads
//' @param blas use R's BLAS
//' @return a D x D matrix
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd chol_ng_lowrank_lambda_cpp(const Eigen::Map<Eigen::MatrixXd> Z,
                                           const Eigen::Map<Eigen::MatrixXd> g,
                                           const Eigen::Map<Eigen::VectorXd> wt,
                                           const double c0, const int threads,
                                           const bool blas) {
  FlushDenormals ftz;
  const int nz = Z.rows();
  const int D = Z.cols();
  MatrixXd Q = MatrixXd::Zero(nz, nz), V(nz, D);
  VectorXd dg(D), qz(nz);
  for (int j = 0; j < D; j++) {
    const int t = D - 1 - j;
    qz.noalias() = Q.selfadjointView<Eigen::Lower>() * Z.col(j);
    V.col(j) = c0 * c0 * qz - c0 * wt[t] * g.col(t);
    dg[j] = wt[t] + c0 * c0 * Z.col(j).dot(qz);
    Q.selfadjointView<Eigen::Lower>().rankUpdate(g.col(t), wt[t]);
  }
  MatrixXd E(D, D);
  gemm_ld(E.data(), D, D, D, nz, Z.data(), nz, true, V.data(), nz, blas,
          threads);
  for (int j = 0; j < D; j++) {
    E(j, j) = dg[j];
    for (int i = 0; i < j; i++) E(i, j) = E(j, i);
  }
  return E;
}

//' Whether a matrix is diagonal
//'
//' @param A a square matrix
//' @noRd
// [[Rcpp::export]]
bool is_diagonal_cpp(const Eigen::Map<Eigen::MatrixXd> A) {
  const int D = A.rows();
  for (int j = 0; j < A.cols(); j++) {
    for (int i = 0; i < D; i++) {
      if (i != j && A(i, j) != 0.0) return false;
    }
  }
  return true;
}
