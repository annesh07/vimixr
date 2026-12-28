// Kernels for large N and D: weighted scatter matrices and the quadratic
// forms of the expected log-likelihoods, computed by blocks of rows so that
// the products run as matrix-matrix products, in parallel with OpenMP.
#include <RcppEigen.h>
#include <vector>
#include "flush_denormals.h"
#include "linalg.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

static const int ROW_BLOCK = 256;

void tri_inverse_upper_inplace(double* A, int D, bool blas, int threads);
void chol_upper_inplace(double* A, int D, bool blas);
static const int BLAS_BLOCK = 2048;

//' Quadratic forms of the rows of X under each cluster
//'
//' Q[n, k] = |(x_n - m_k)' G_k|^2 + sum_j v[k, j] (x_nj - m_kj)^2, with G_k the
//' lower (or upper) triangle of G[, , k], so that
//' E[Lambda_k] = G_k G_k' + diag(v[k, ]).
//'
//' @param X data (N x D)
//' @param M means (T0 x D)
//' @param G lower triangular factors (D x D x T0, as a vector)
//' @param V diagonal terms (T0 x D), or a 0 x 0 matrix for none
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//' @param upper the factors are upper instead of lower triangular
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd quad_forms_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                               const Eigen::Map<Eigen::MatrixXd> M,
                               const Eigen::Map<Eigen::VectorXd> G,
                               const Eigen::Map<Eigen::MatrixXd> V,
                               const int threads, const bool blas,
                               const bool upper) {
  const int N = X.rows();
  const int D = X.cols();
  const int T0 = M.rows();
  const bool has_v = V.rows() == T0 && V.cols() == D;
  const int nb = (N + ROW_BLOCK - 1) / ROW_BLOCK;
  MatrixXd Q(N, T0);
  if (blas) {
    // the BLAS runs its own threads: large blocks, one at a time
    FlushDenormals ftz;
    MatrixXd Xc, Y;
    for (int k = 0; k < T0; k++) {
      for (int r0 = 0; r0 < N; r0 += BLAS_BLOCK) {
        const int b = std::min(BLAS_BLOCK, N - r0);
        Xc = X.middleRows(r0, b);
        Xc.rowwise() -= M.row(k);
        Y = Xc;
        blas_trmm_right(Y.data(), b, D, G.data() + (size_t) k * D * D, D, b,
                        upper, false);
        VectorXd q = Y.rowwise().squaredNorm();
        if (has_v) {
          q.noalias() += Xc.array().square().matrix() * V.row(k).transpose();
        }
        Q.block(r0, k, b, 1) = q;
      }
    }
    return Q;
  }
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
  FlushDenormals ftz;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
  for (int job = 0; job < nb * T0; job++) {
    const int k = job / nb;
    const int r0 = (job % nb) * ROW_BLOCK;
    const int b = std::min(ROW_BLOCK, N - r0);
    Map<const MatrixXd> Gk(G.data() + (size_t) k * D * D, D, D);
    MatrixXd Xc = X.middleRows(r0, b);
    Xc.rowwise() -= M.row(k);
    MatrixXd Y(b, D);
    if (upper) {
      Y.noalias() = Xc * Gk.triangularView<Eigen::Upper>();
    } else {
      Y.noalias() = Xc * Gk.triangularView<Eigen::Lower>();
    }
    VectorXd q = Y.rowwise().squaredNorm();
    if (has_v) {
      q.noalias() += Xc.array().square().matrix() * V.row(k).transpose();
    }
    Q.block(r0, k, b, 1) = q;
  }
  }
  return Q;
}

//' Weighted scatter matrix of the rows of X around m
//'
//' S = sum over the rows with w_n > thr of w_n (x_n - m)(x_n - m)'.
//'
//' @param X data (N x D)
//' @param w weights (length N)
//' @param m centre (length D)
//' @param thr weights at or below thr are left out
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd weighted_scatter_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                     const Eigen::Map<Eigen::VectorXd> w,
                                     const Eigen::Map<Eigen::VectorXd> m,
                                     const double thr, const int threads,
                                     const bool blas) {
  const int N = X.rows();
  const int D = X.cols();
  std::vector<int> rows;
  rows.reserve(N);
  for (int n = 0; n < N; n++) {
    if (w[n] > thr) rows.push_back(n);
  }
  const int R = rows.size();
  if (blas) {
    FlushDenormals ftz;
    MatrixXd S = MatrixXd::Zero(D, D);
    MatrixXd Z(std::min(BLAS_BLOCK, std::max(R, 1)), D);
    for (int r0 = 0; r0 < R; r0 += BLAS_BLOCK) {
      const int b = std::min(BLAS_BLOCK, R - r0);
      for (int i = 0; i < b; i++) {
        const int n = rows[r0 + i];
        Z.row(i) = std::sqrt(w[n]) * (X.row(n) - m.transpose());
      }
      blas_syrk_lower(S.data(), D, b, Z.data(), Z.rows(), 1.0);
    }
    S.triangularView<Eigen::StrictlyUpper>() = S.transpose();
    return S;
  }
  const int nb = (R + ROW_BLOCK - 1) / ROW_BLOCK;
  int nt = std::max(1, std::min(threads, nb));
  std::vector<MatrixXd> parts(nt, MatrixXd::Zero(D, D));
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    FlushDenormals ftz;
    int t = 0;
#ifdef _OPENMP
    t = omp_get_thread_num();
#endif
    MatrixXd Z(ROW_BLOCK, D);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int blk = 0; blk < nb; blk++) {
      const int r0 = blk * ROW_BLOCK;
      const int b = std::min(ROW_BLOCK, R - r0);
      for (int i = 0; i < b; i++) {
        const int n = rows[r0 + i];
        const double s = std::sqrt(w[n]);
        Z.row(i) = s * (X.row(n) - m.transpose());
      }
      parts[t].selfadjointView<Eigen::Lower>().rankUpdate(
          Z.topRows(b).transpose());
    }
  }
  MatrixXd S = parts[0];
  for (int t = 1; t < nt; t++) S += parts[t];
  S.triangularView<Eigen::StrictlyUpper>() = S.transpose();
  return S;
}

// Z'Z (D x D) of Z (n x D) into S, in parallel by blocks of rows
void crossprod_into(const double* Zp, int n, int D, double* Sp, int threads,
                    bool blas) {
  Map<const MatrixXd> Z(Zp, n, D);
  Map<MatrixXd> S(Sp, D, D);
  if (blas) {
    FlushDenormals ftz;
    S.setZero();
    if (n > 0) blas_syrk_lower(Sp, D, n, Zp, n, 0.0);
    S.triangularView<Eigen::StrictlyUpper>() = S.transpose();
    return;
  }
  const int nb = (n + ROW_BLOCK - 1) / ROW_BLOCK;
  int nt = std::max(1, std::min(threads, nb));
  // the first thread accumulates in S, the others in their own matrices
  S.setZero();
  std::vector<MatrixXd> parts(nt - 1, MatrixXd::Zero(D, D));
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    FlushDenormals ftz;
    int t = 0;
#ifdef _OPENMP
    t = omp_get_thread_num();
#endif
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int blk = 0; blk < nb; blk++) {
      const int r0 = blk * ROW_BLOCK;
      const int b = std::min(ROW_BLOCK, n - r0);
      if (t == 0) {
        S.selfadjointView<Eigen::Lower>().rankUpdate(
            Z.middleRows(r0, b).transpose());
      } else {
        parts[t - 1].selfadjointView<Eigen::Lower>().rankUpdate(
            Z.middleRows(r0, b).transpose());
      }
    }
  }
  for (int t = 1; t < nt; t++) S += parts[t - 1];
  S.triangularView<Eigen::StrictlyUpper>() = S.transpose();
}

//' Cross-product Z'Z of a matrix, in parallel by blocks of rows
//'
//' @param Z matrix (n x D)
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd crossprod_cpp(const Eigen::Map<Eigen::MatrixXd> Z,
                              const int threads, const bool blas) {
  const int D = Z.cols();
  MatrixXd S(D, D);
  crossprod_into(Z.data(), Z.rows(), D, S.data(), threads, blas);
  return S;
}

// C (m x n, leading dimension ldc) <- op(A) B, op(A) m x k with leading
// dimension lda (of A), B k x n with leading dimension ldb
void gemm_ld(double* C, int ldc, int m, int n, int k, const double* A,
             int lda, bool transA, const double* B, int ldb, bool blas,
             int threads) {
  typedef Map<MatrixXd, 0, Eigen::OuterStride<> > SMap;
  typedef Map<const MatrixXd, 0, Eigen::OuterStride<> > CSMap;
  if (m <= 0 || n <= 0) return;
  SMap Cm(C, m, n, Eigen::OuterStride<>(ldc));
  if (k <= 0) {
    Cm.setZero();
    return;
  }
  if (blas) {
    blas_gemm_ld(C, ldc, m, n, k, A, lda, transA, B, ldb);
    return;
  }
  Eigen::setNbThreads(threads);
  CSMap Bm(B, k, n, Eigen::OuterStride<>(ldb));
  if (transA) {
    CSMap Am(A, k, m, Eigen::OuterStride<>(lda));
    Cm.noalias() = Am.transpose() * Bm;
  } else {
    CSMap Am(A, m, k, Eigen::OuterStride<>(lda));
    Cm.noalias() = Am * Bm;
  }
}

// E (D x D) <- G G' for G lower triangular, by blocks of columns of E: the
// block of columns l0:(l1 - 1) is G[l0:D, 1:l1] G[l0:l1, 1:l1]' (a sixth of
// the products of a dense G G')
void lower_tcrossprod_into(const double* G, int D, double* E, int threads,
                           bool blas) {
  const int bs = 256;
  for (int l0 = 0; l0 < D; l0 += bs) {
    const int b = std::min(bs, D - l0);
    const int l1 = l0 + b;
    const int m = D - l0;
    double* C = E + l0 + (size_t) l0 * D;
    if (blas) {
      blas_gemm_nt(C, D, m, b, l1, G + l0, D, G + l0, D);
    } else {
      Eigen::setNbThreads(threads);
      typedef Map<MatrixXd, 0, Eigen::OuterStride<> > SMap;
      typedef Map<const MatrixXd, 0, Eigen::OuterStride<> > CSMap;
      SMap Cm(C, m, b, Eigen::OuterStride<>(D));
      CSMap Am(G + l0, m, l1, Eigen::OuterStride<>(D));
      CSMap Bm(G + l0, b, l1, Eigen::OuterStride<>(D));
      Cm.noalias() = Am * Bm.transpose();
    }
  }
  for (int l = 1; l < D; l++) {
    for (int r = 0; r < l; r++) E[r + (size_t) l * D] = E[l + (size_t) r * D];
  }
}

//' G G' for a lower triangular G
//'
//' @param G lower triangular matrix (D x D); its upper triangle is not used
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd lower_tcrossprod_cpp(const Eigen::Map<Eigen::MatrixXd> G,
                                     const int threads, const bool blas) {
  FlushDenormals ftz;
  const int D = G.rows();
  MatrixXd L = G.triangularView<Eigen::Lower>();
  MatrixXd E(D, D);
  lower_tcrossprod_into(L.data(), D, E.data(), threads, blas);
  return E;
}

//' Slices of a D x D x T0 array in a new order
//'
//' @param A array (D x D x T0)
//' @param ord new order of the slices (1-based)
//' @return A[, , ord]
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector permute_slices_cpp(const Rcpp::NumericVector& A,
                                       const Rcpp::IntegerVector& ord) {
  Rcpp::IntegerVector dim = A.attr("dim");
  if (dim.size() != 3 || dim[2] != ord.size()) {
    Rcpp::stop("A must be a D1 x D2 x T0 array and ord of length T0");
  }
  const size_t sl = (size_t) dim[0] * dim[1];
  const int T0 = dim[2];
  Rcpp::NumericVector out(Rcpp::no_init(A.size()));
  for (int k = 0; k < T0; k++) {
    const int o = ord[k] - 1;
    if (o < 0 || o >= T0) Rcpp::stop("ord must be a permutation of 1:T0");
    std::copy(A.begin() + sl * o, A.begin() + sl * (o + 1),
              out.begin() + sl * k);
  }
  out.attr("dim") = dim;
  return out;
}

//' Product of a large matrix with a small one, without copying the large one
//'
//' @param A matrix (n x p), or (p x n) when transA is TRUE
//' @param B matrix (p x m)
//' @param transA use t(A)
//' @param threads number of threads
//' @param blas use R's BLAS for the products instead of Eigen
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd prod_cpp(const Eigen::Map<Eigen::MatrixXd> A,
                         const Eigen::Map<Eigen::MatrixXd> B,
                         const bool transA, const int threads,
                         const bool blas) {
  FlushDenormals ftz;
  if (blas) {
    const int m = transA ? A.cols() : A.rows();
    const int k = transA ? A.rows() : A.cols();
    MatrixXd C(m, B.cols());
    if (m > 0 && B.cols() > 0 && k > 0) {
      blas_gemm(C.data(), m, B.cols(), k, A.data(), A.rows(), transA, B.data(),
                B.rows());
    } else {
      C.setZero();
    }
    return C;
  }
  Eigen::setNbThreads(threads);
  if (transA) {
    return A.transpose() * B;
  }
  return A * B;
}

//' Row vectors times the slices of an array
//'
//' out[k, ] = L1[k, ] %*% L2[, , k]
//'
//' @param L1 matrix (T0 x D)
//' @param L2 array (D x D x T0, as a vector)
//' @param threads number of threads
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd slice_rowprod_cpp(const Eigen::Map<Eigen::MatrixXd> L1,
                                  const Eigen::Map<Eigen::VectorXd> L2,
                                  const int threads) {
  const int T0 = L1.rows();
  const int D = L1.cols();
  MatrixXd out(T0, D);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for (int k = 0; k < T0; k++) {
    FlushDenormals ftz;
    Map<const MatrixXd> Lk(L2.data() + (size_t) k * D * D, D, D);
    out.row(k) = L1.row(k) * Lk;
  }
  return out;
}

//' sum(t(A) * L2[, , k]) for each slice k of an array
//'
//' @param L2 array (D x D x T0, as a vector)
//' @param At t(A) (D x D)
//' @param threads number of threads
//' @noRd
// [[Rcpp::export]]
Eigen::VectorXd slice_dot_cpp(const Eigen::Map<Eigen::VectorXd> L2,
                              const Eigen::Map<Eigen::MatrixXd> At,
                              const int threads) {
  const size_t DD = (size_t) At.rows() * At.cols();
  const int T0 = L2.size() / DD;
  Map<const VectorXd> a(At.data(), DD);
  VectorXd out(T0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for (int k = 0; k < T0; k++) {
    FlushDenormals ftz;
    out[k] = a.dot(L2.segment((size_t) k * DD, DD));
  }
  return out;
}


//' Inverse of an upper triangular matrix
//'
//' @param R upper triangular matrix (D x D)
//' @param blas use LAPACK instead of Eigen
//' @param threads number of threads (Eigen)
//' @noRd
// [[Rcpp::export]]
Eigen::MatrixXd tri_inverse_upper_cpp(const Eigen::Map<Eigen::MatrixXd> R,
                                      const bool blas, const int threads) {
  FlushDenormals ftz;
  const int D = R.rows();
  MatrixXd A = R.triangularView<Eigen::Upper>();
  tri_inverse_upper_inplace(A.data(), D, blas, threads);
  return A;
}

//' Cholesky factor of a scale matrix in reverse order, for the Cholesky
//' Normal-Gamma kernels
//'
//' With M[D:1, D:1] = R'R (R = chol(M[D:1, D:1]), by LAPACK as chol() does):
//' r2 = diag(R)^2 and TrT = R^{-1} diag(diag(R)), the transpose of Tr in
//' chol_ng_factor().
//'
//' @param M scale matrix (D x D)
//' @param blas use LAPACK for the Cholesky factor and the triangular inverse
//' instead of Eigen
//' @param threads number of threads (Eigen)
//' @noRd
// [[Rcpp::export]]
Rcpp::List chol_ng_factor_cpp(const Eigen::Map<Eigen::MatrixXd> M,
                              const bool blas, const int threads) {
  FlushDenormals ftz;
  const int D = M.rows();
  MatrixXd A(D, D);
  for (int j = 0; j < D; j++) {
    for (int i = 0; i <= j; i++) A(i, j) = M(D - 1 - i, D - 1 - j);
  }
  chol_upper_inplace(A.data(), D, blas);
  VectorXd r = A.diagonal();
  MatrixXd Ri = A;
  tri_inverse_upper_inplace(Ri.data(), D, blas, threads);
  for (int j = 0; j < D; j++) Ri.col(j) *= r[j];
  return Rcpp::List::create(Rcpp::Named("r2") = r.cwiseProduct(r),
                            Rcpp::Named("TrT") = Ri);
}

//' Lower triangular factor of the expected precision of a Cholesky
//' Normal-Gamma kernel
//'
//' G = (TrT diag(sqrt(w)))[D:1, D:1] and t2 = colSums(TrT^2), as in
//' chol_ng_moments().
//'
//' @param TrT output of chol_ng_factor_cpp()
//' @param w weights (length D)
//' @noRd
// [[Rcpp::export]]
Rcpp::List chol_ng_lower_cpp(const Eigen::Map<Eigen::MatrixXd> TrT,
                             const Eigen::Map<Eigen::VectorXd> w) {
  FlushDenormals ftz;
  const int D = TrT.rows();
  MatrixXd G = MatrixXd::Zero(D, D);
  VectorXd t2(D);
  for (int j = 0; j < D; j++) {
    const double sw = std::sqrt(w[j]);
    double s = 0.0;
    for (int i = 0; i <= j; i++) {
      const double v = TrT(i, j);
      s += v * v;
      G(D - 1 - i, D - 1 - j) = v * sw;
    }
    t2[j] = s;
  }
  return Rcpp::List::create(Rcpp::Named("G") = G, Rcpp::Named("t2") = t2);
}
