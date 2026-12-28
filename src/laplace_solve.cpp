// Kernels of the Laplace Cholesky model (sparse model): the column
// regressions from one cross-product of the data, the kernel step of all the
// clusters, the kernel quantities used by the allocations and the ELBO, and
// the expected precisions. The clusters are handled one after the other in
// C++ with the work matrices allocated once, so that no D x D slice of the
// D x D x T0 arrays is copied in R.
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

void crossprod_into(const double* Z, int n, int D, double* S, int threads,
                    bool blas);
void gemm_ld(double* C, int ldc, int m, int n, int k, const double* A,
             int lda, bool transA, const double* B, int ldb, bool blas,
             int threads);
void lower_tcrossprod_into(const double* G, int D, double* E, int threads,
                           bool blas);
Eigen::MatrixXd quad_forms_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                               const Eigen::Map<Eigen::MatrixXd> M,
                               const Eigen::Map<Eigen::VectorXd> G,
                               const Eigen::Map<Eigen::MatrixXd> V,
                               const int threads, const bool blas,
                               const bool upper);

namespace {

const double PI_ = 3.141592653589793238462643383280;

// columns of the batched Woodbury systems handled together: the rows of W
// above a block are zero, so its products start at the row below the block's
// first column, and the work matrices hold one block
const int COL_BLOCK = 128;

// a buffer that grows as needed and is reused from one cluster to the next
struct Buf {
  std::vector<double> v;
  double* get(size_t n) {
    if (v.size() < n) v.resize(n);
    return v.data();
  }
};

struct SolveWork {
  Buf S, Y, W, WS, Kall, T, V, R;
};

void check_arrays(const Rcpp::NumericVector& U, const Rcpp::NumericVector& H,
                  size_t size) {
  if ((size_t) U.size() != size || (size_t) H.size() != size) {
    Rcpp::stop("the off-diagonal means and precisions must be D x D x T0 arrays");
  }
}

// The column regressions (see laplace_column_solve_cpp()): writes the
// strictly lower triangle of U (D x D) and q, and leaves the cross-product
// S = Z'Z in w.S.
void column_solve(const MatrixXd& Z, const double* Ep, int threads, bool blas,
                  double* Up, VectorXd& q, SolveWork& w) {
  const int n = Z.rows();
  const int D = Z.cols();
  double* Sp = w.S.get((size_t) D * D);
  crossprod_into(Z.data(), n, D, Sp, threads, blas);
  Map<const MatrixXd> S(Sp, D, D);
  Map<const MatrixXd> E(Ep, D, D);
  Map<MatrixXd> U(Up, D, D);
  q = S.diagonal();
  std::vector<double> qs(D, 0.0);
  bool bad = false;
  // columns with more unknowns than samples: through the n x n Woodbury
  // systems K_d = I + sum_{j > d} z_j z_j' / E[j, d], all formed at once
  const int dW = std::max(0, D - 1 - n);
  const int npair = n * (n + 1) / 2;
  const bool batched = dW > 0 && (double) D * npair <= 5e7;
  if (batched) {
    // Y[j, (a, b)] = Z[a, j] Z[b, j] for a <= b
    double* Y = w.Y.get((size_t) D * npair);
    for (int a = 0, c = 0; a < n; a++) {
      for (int b = a; b < n; b++, c++) {
        double* y = Y + (size_t) c * D;
        for (int j = 0; j < D; j++) y[j] = Z(a, j) * Z(b, j);
      }
    }
    // by blocks of columns d0:(d0 + b - 1), with the rows j > d0 (those
    // above are zeros of W): W[j, d] = 1/E[j, d] and WS = W S for j > d,
    // K_d from W'Y, T = Z WS, V[, d] = K_d^{-1} T[, d], R = Z'V and the
    // regressions U[j, d] = -(WS[j, d] - W[j, d] R[j, d])
    const int bs = std::min(COL_BLOCK, dW);
    double* W = w.W.get((size_t) D * bs);
    double* WS = w.WS.get((size_t) D * bs);
    double* Kb = w.Kall.get((size_t) bs * npair);
    double* T = w.T.get((size_t) n * bs);
    double* V = w.V.get((size_t) n * bs);
    double* R = w.R.get((size_t) D * bs);
    for (int d0 = 0; d0 < dW; d0 += bs) {
      const int b = std::min(bs, dW - d0);
      const int k = D - d0 - 1;
      // row r of the block is j = d0 + 1 + r, column c is d = d0 + c
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
      for (int c = 0; c < b; c++) {
        const int d = d0 + c;
        double* wc = W + (size_t) c * k;
        double* sc = WS + (size_t) c * k;
        for (int r = 0; r < c; r++) {
          wc[r] = 0.0;
          sc[r] = 0.0;
        }
        for (int r = c; r < k; r++) {
          const int j = d0 + 1 + r;
          const double wv = 1.0 / E(j, d);
          wc[r] = wv;
          sc[r] = wv * S(j, d);
        }
      }
      gemm_ld(Kb, b, b, npair, k, W, k, true, Y + d0 + 1, D, blas, threads);
      gemm_ld(T, n, n, b, k, Z.data() + (size_t) (d0 + 1) * n, n, false, WS,
              k, blas, threads);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
      for (int c = 0; c < b; c++) {
        FlushDenormals ftz;
        MatrixXd K(n, n);
        for (int a = 0, e = 0; a < n; a++) {
          for (int bb = a; bb < n; bb++, e++) {
            const double kv = Kb[c + (size_t) e * b];
            K(a, bb) = kv;
            K(bb, a) = kv;
          }
        }
        K.diagonal().array() += 1.0;
        Map<const VectorXd> tc(T + (size_t) c * n, n);
        Map<VectorXd> vc(V + (size_t) c * n, n);
        vc = K.llt().solve(tc);
      }
      gemm_ld(R, k, k, b, n, Z.data() + (size_t) (d0 + 1) * n, n, true, V, n,
              blas, threads);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
      for (int c = 0; c < b; c++) {
        const int d = d0 + c;
        const double* wc = W + (size_t) c * k;
        const double* sc = WS + (size_t) c * k;
        const double* rc = R + (size_t) c * k;
        double qd = 0.0;
        for (int r = c; r < k; r++) {
          const int j = d0 + 1 + r;
          const double u = -(sc[r] - wc[r] * rc[r]);
          U(j, d) = u;
          qd += u * S(j, d);
        }
        qs[d] = qd;
      }
    }
  }
#ifdef _OPENMP
#pragma omp parallel num_threads(blas ? 1 : threads)
#endif
  {
  FlushDenormals ftz;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
  for (int d = batched ? dW : 0; d < D - 1; d++) {
    const int p = D - 1 - d;
    VectorXd s = S.col(d).tail(p);
    VectorXd e = E.col(d).tail(p);
    VectorXd u(p);
    if (p <= n && blas) {
      // LAPACK runs its own threads; the loop over columns is then serial
      MatrixXd A = S.bottomRightCorner(p, p);
      A.diagonal() += e;
      if (lapack_potrf_lower(A.data(), p) != 0) {
        bad = true;
        continue;
      }
      u = s;
      lapack_potrs_lower(A.data(), p, u.data());
      u = -u;
    } else if (p <= n) {
      MatrixXd A = S.bottomRightCorner(p, p);
      A.diagonal() += e;
      Eigen::LLT<MatrixXd> llt(A);
      if (llt.info() != Eigen::Success) {
        bad = true;
        continue;
      }
      u = -llt.solve(s);
    } else {
      VectorXd wv = e.cwiseInverse();
      MatrixXd Zw = Z.rightCols(p) * wv.cwiseSqrt().asDiagonal();
      MatrixXd K = Zw * Zw.transpose();
      K.diagonal().array() += 1.0;
      VectorXd ws = wv.cwiseProduct(s);
      VectorXd t = Z.rightCols(p) * ws;
      VectorXd r = Z.rightCols(p).transpose() * K.llt().solve(t);
      u = -(ws - wv.cwiseProduct(r));
    }
    U.col(d).tail(p) = u;
    qs[d] = u.dot(s);
  }
  }
  if (bad) {
    Rcpp::stop("a column system of the sparse kernel is not positive definite");
  }
  for (int d = 0; d < D; d++) q[d] += qs[d];
}

}  // namespace

//' Means of the off-diagonal ratios of the Laplace Cholesky kernels
//'
//' For each column d, with idx = (d + 1):D, s = Z[, idx]' Z[, d] and
//' e = E[idx, d]: U[idx, d] = -(Z[, idx]' Z[, idx] + diag(e))^{-1} s and
//' q[d] = |Z[, d]|^2 + U[idx, d]' s. The system is solved by Cholesky when
//' it has at most n = nrow(Z) unknowns, and through the n x n Woodbury
//' system otherwise (all those systems formed at once by matrix products).
//'
//' @param Z weighted and centred data (n x D)
//' @param E precisions E[1/tau] of the Laplace mixing variances (D x D)
//' @param threads number of threads
//' @param blas use R's BLAS and LAPACK for the Cholesky systems instead of
//' Eigen
//' @noRd
// [[Rcpp::export]]
Rcpp::List laplace_column_solve_cpp(const Eigen::Map<Eigen::MatrixXd> Z,
                                    const Eigen::Map<Eigen::MatrixXd> E,
                                    const int threads, const bool blas) {
  FlushDenormals ftz;
  const int D = Z.cols();
  MatrixXd Zc = Z;
  MatrixXd U = MatrixXd::Zero(D, D);
  VectorXd q;
  SolveWork w;
  column_solve(Zc, E.data(), threads, blas, U.data(), q, w);
  return Rcpp::List::create(Rcpp::Named("U") = U, Rcpp::Named("q") = q);
}

namespace {

// the kernel step of all the clusters into Uo and Ho (D x D x T0, written
// below the diagonal) and a1n, b1n, Q1, S1 (T0 x D)
void kernel_all(const Map<MatrixXd>& X, const Map<MatrixXd>& P,
                const Map<MatrixXd>& L1, const Map<VectorXd>& Mu0,
                const double k0, const double* U, const double* H,
                const Map<MatrixXd>& a1, const Map<MatrixXd>& B1,
                const Map<VectorXd>& lam, const Map<MatrixXd>& a0,
                const Map<MatrixXd>& b0, const Map<VectorXd>& RP,
                const int threads, const bool blas, double* Uo, double* Ho,
                MatrixXd& a1n, MatrixXd& b1n, MatrixXd& Q1, MatrixXd& S1) {
  const int N = X.rows();
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  a1n.resize(T0, D);
  b1n.resize(T0, D);
  Q1.resize(T0, D);
  S1.resize(T0, D);
  SolveWork w;
  MatrixXd Z;
  VectorXd q;
  std::vector<int> rows;
  rows.reserve(N);
  for (int k = 0; k < T0; k++) {
    const double* Uk = U + DD * k;
    const double* Hk = H + DD * k;
    double* Uok = Uo + DD * k;
    double* Hok = Ho + DD * k;
    const double lk = lam[k];
    // E[1/tau] = sqrt(lambda^2 / E[L^2]) below the diagonal, written where
    // the new precisions go
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int d = 0; d < D; d++) {
      const double ep = a1(k, d) / B1(k, d);
      for (int j = d + 1; j < D; j++) {
        const size_t ij = j + (size_t) d * D;
        const double u = Uk[ij];
        const double el2 = u * u * ep + 1.0 / Hk[ij];
        Hok[ij] = std::sqrt(lk / el2);
      }
    }
    // the samples with weight above 1e-12, then the prior term of the mean
    rows.clear();
    for (int n = 0; n < N; n++) {
      if (P(n, k) > 1e-12) rows.push_back(n);
    }
    const int nz = rows.size() + 1;
    Z.resize(nz, D);
    for (int i = 0; i < nz - 1; i++) {
      const int n = rows[i];
      Z.row(i) = (X.row(n) - L1.row(k)) * std::sqrt(P(n, k));
    }
    Z.row(nz - 1) = std::sqrt(k0) * (L1.row(k) - Mu0.transpose());
    column_solve(Z, Hok, threads, blas, Uok, q, w);
    const double* Sp = w.S.v.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int d = 0; d < D; d++) {
      double eu = 0.0;
      for (int j = d + 1; j < D; j++) {
        const size_t ij = j + (size_t) d * D;
        const double e = Hok[ij];
        Hok[ij] = Sp[j + (size_t) j * D] + e;
        eu += e * Uok[ij] * Uok[ij];
      }
      a1n(k, d) = a0(k, d) + 0.5 * RP[k];
      b1n(k, d) = b0(k, d) + 0.5 * q[d];
      Q1(k, d) = 2.0 * (b1n(k, d) - b0(k, d)) - eu;
      S1(k, d) = Sp[d + (size_t) d * D];
    }
  }
}

}  // namespace

int laplace_variance_inplace(int D, int T0, const double* U, double* H,
                             double* B1, const double* a1, const double* b0,
                             const double* a0, const double* Q1,
                             const double* S1, const double* lam,
                             const double* RP, double elbo_const, double tol,
                             int max_cycles, int threads);

//' Kernel step of the clusters of the Laplace Cholesky model
//'
//' For each cluster k: E[1/tau] from the current posterior (U, H, a1, B1),
//' the weighted and centred data Z (the samples with weight above 1e-12,
//' then the prior term of the mean), the column regressions and the new
//' posterior of the cluster: the computations of laplace_kernel_step().
//'
//' @param X data (N x D)
//' @param P allocation probabilities (N x T0)
//' @param L1 means of the clusters (T0 x D)
//' @param Mu0 prior mean (length D)
//' @param k0 scaling of the prior covariance of the mean
//' @param U,H off-diagonal means and precisions (D x D x T0)
//' @param a1,B1 posterior shapes and rates of the squared diagonal (T0 x D)
//' @param lam squared Laplace rates (length T0)
//' @param a0,b0 prior shapes and rates (T0 x D)
//' @param RP sizes of the clusters (length T0)
//' @param threads number of threads
//' @param blas use R's BLAS and LAPACK
//' @return a list with a1, b1 (T0 x D), U, H (D x D x T0), Q1 and S1 (T0 x D)
//' @noRd
// [[Rcpp::export]]
Rcpp::List laplace_kernel_all_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                  const Eigen::Map<Eigen::MatrixXd> P,
                                  const Eigen::Map<Eigen::MatrixXd> L1,
                                  const Eigen::Map<Eigen::VectorXd> Mu0,
                                  const double k0,
                                  const Rcpp::NumericVector& U,
                                  const Rcpp::NumericVector& H,
                                  const Eigen::Map<Eigen::MatrixXd> a1,
                                  const Eigen::Map<Eigen::MatrixXd> B1,
                                  const Eigen::Map<Eigen::VectorXd> lam,
                                  const Eigen::Map<Eigen::MatrixXd> a0,
                                  const Eigen::Map<Eigen::MatrixXd> b0,
                                  const Eigen::Map<Eigen::VectorXd> RP,
                                  const int threads, const bool blas) {
  FlushDenormals ftz;
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  check_arrays(U, H, DD * T0);
  Rcpp::NumericVector Uo(DD * T0), Ho(DD * T0);
  Rcpp::IntegerVector dims = Rcpp::IntegerVector::create(D, D, T0);
  Uo.attr("dim") = dims;
  Ho.attr("dim") = dims;
  MatrixXd a1n, b1n, Q1, S1;
  kernel_all(X, P, L1, Mu0, k0, U.begin(), H.begin(), a1, B1, lam, a0, b0, RP,
             threads, blas, Uo.begin(), Ho.begin(), a1n, b1n, Q1, S1);
  return Rcpp::List::create(Rcpp::Named("a1") = a1n, Rcpp::Named("b1") = b1n,
                            Rcpp::Named("U") = Uo, Rcpp::Named("H") = Ho,
                            Rcpp::Named("Q1") = Q1, Rcpp::Named("S1") = S1);
}

//' Kernels of the Laplace Cholesky model for fixed allocations
//'
//' The kernel step of laplace_kernel_all_cpp(), then the variance steps
//' with SQUAREM extrapolation of laplace_variance_loop_cpp(), on the same
//' arrays: the computations of laplace_inner_update().
//'
//' @inheritParams laplace_kernel_all_cpp
//' @param elbo_const the terms of laplace_variance_elbo() that do not change
//' @param tol relative tolerance on the ELBO
//' @param max_cycles maximum number of SQUAREM cycles
//' @return a list with a1, b1 (T0 x D), U, H (D x D x T0), Q1, S1 (T0 x D)
//' and the number of variance steps
//' @noRd
// [[Rcpp::export]]
Rcpp::List laplace_inner_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                             const Eigen::Map<Eigen::MatrixXd> P,
                             const Eigen::Map<Eigen::MatrixXd> L1,
                             const Eigen::Map<Eigen::VectorXd> Mu0,
                             const double k0,
                             const Rcpp::NumericVector& U,
                             const Rcpp::NumericVector& H,
                             const Eigen::Map<Eigen::MatrixXd> a1,
                             const Eigen::Map<Eigen::MatrixXd> B1,
                             const Eigen::Map<Eigen::VectorXd> lam,
                             const Eigen::Map<Eigen::MatrixXd> a0,
                             const Eigen::Map<Eigen::MatrixXd> b0,
                             const Eigen::Map<Eigen::VectorXd> RP,
                             const double elbo_const, const double tol,
                             const int max_cycles, const int threads,
                             const bool blas) {
  FlushDenormals ftz;
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  check_arrays(U, H, DD * T0);
  Rcpp::NumericVector Uo(DD * T0), Ho(DD * T0);
  Rcpp::IntegerVector dims = Rcpp::IntegerVector::create(D, D, T0);
  Uo.attr("dim") = dims;
  Ho.attr("dim") = dims;
  MatrixXd a1n, b1n, Q1, S1;
  kernel_all(X, P, L1, Mu0, k0, U.begin(), H.begin(), a1, B1, lam, a0, b0, RP,
             threads, blas, Uo.begin(), Ho.begin(), a1n, b1n, Q1, S1);
  Eigen::MatrixXd a0m = a0, b0m = b0;
  Eigen::VectorXd lamv = lam, RPv = RP;
  const int steps = laplace_variance_inplace(D, T0, Uo.begin(), Ho.begin(),
                                             b1n.data(), a1n.data(),
                                             b0m.data(), a0m.data(),
                                             Q1.data(), S1.data(),
                                             lamv.data(), RPv.data(),
                                             elbo_const, tol, max_cycles,
                                             threads);
  return Rcpp::List::create(Rcpp::Named("a1") = a1n, Rcpp::Named("b1") = b1n,
                            Rcpp::Named("U") = Uo, Rcpp::Named("H") = Ho,
                            Rcpp::Named("Q1") = Q1, Rcpp::Named("S1") = S1,
                            Rcpp::Named("steps") = steps);
}

//' Kernel quantities of the clusters of the Laplace Cholesky model
//'
//' The expected precision of cluster k is G G' + diag(v) with
//' G = B diag(sqrt(E[psi])) lower triangular (B unit lower triangular with
//' the off-diagonal means) and v the row sums of the variances of the
//' off-diagonal elements. Returns the quadratic forms of the samples around
//' the means (N x T0), the quadratic forms dLd of the means around Mu0, and
//' the off-diagonal prior and entropy terms of the ELBO: the computations of
//' laplace_kernel_stats() for all the clusters.
//'
//' @param X data (N x D)
//' @param L1 means of the clusters (T0 x D)
//' @param Mu0 prior mean (length D)
//' @param U,H off-diagonal means and precisions (D x D x T0)
//' @param a1,B1 posterior shapes and rates of the squared diagonal (T0 x D)
//' @param lam squared Laplace rates (length T0)
//' @param threads number of threads
//' @param blas use R's BLAS
//' @noRd
// [[Rcpp::export]]
Rcpp::List laplace_stats_all_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                                 const Eigen::Map<Eigen::MatrixXd> L1,
                                 const Eigen::Map<Eigen::VectorXd> Mu0,
                                 const Rcpp::NumericVector& U,
                                 const Rcpp::NumericVector& H,
                                 const Eigen::Map<Eigen::MatrixXd> a1,
                                 const Eigen::Map<Eigen::MatrixXd> B1,
                                 const Eigen::Map<Eigen::VectorXd> lam,
                                 const int threads, const bool blas) {
  FlushDenormals ftz;
  const int N = X.rows();
  const int D = X.cols();
  const int T0 = L1.rows();
  const size_t DD = (size_t) D * D;
  check_arrays(U, H, DD * T0);
  MatrixXd quad(N, T0);
  VectorXd dLd(T0), e_prior(T0), entropy(T0);
  MatrixXd G = MatrixXd::Zero(D, D);
  for (int k = 0; k < T0; k++) {
    const double* Uk = U.begin() + DD * k;
    const double* Hk = H.begin() + DD * k;
    const double lk = lam[k];
    VectorXd v = VectorXd::Zero(D);
    double s_sqrt = 0.0, s_logh = 0.0;
    for (int d = 0; d < D; d++) {
      const double ep = a1(k, d) / B1(k, d);
      const double sep = std::sqrt(ep);
      G(d, d) = sep;
      for (int j = d + 1; j < D; j++) {
        const size_t ij = j + (size_t) d * D;
        const double u = Uk[ij];
        const double h = Hk[ij];
        G(j, d) = u * sep;
        const double ih = 1.0 / h;
        v[j] += ih;
        s_sqrt += std::sqrt(lk * (u * u * ep + ih));
        s_logh += std::log(h);
      }
    }
    VectorXd m = L1.row(k).transpose();
    VectorXd d0 = m - Mu0;
    dLd[k] = (G.transpose() * d0).squaredNorm() + v.dot(d0.cwiseProduct(d0));
    const double n_off = 0.5 * (double) D * (D - 1);
    e_prior[k] = n_off * (std::log(lk) - std::log(2.0) - 0.5 * std::log(lk)) -
      s_sqrt;
    entropy[k] = 0.5 * n_off * std::log(2 * PI_ * std::exp(1.0)) -
      0.5 * s_logh;
    MatrixXd Mm = m.transpose();
    MatrixXd Vm = v.transpose();
    Map<MatrixXd> Mmap(Mm.data(), 1, D), Vmap(Vm.data(), 1, D);
    Map<VectorXd> Gmap(G.data(), DD);
    quad.col(k) = quad_forms_cpp(X, Mmap, Gmap, Vmap, threads, blas,
                                 false).col(0);
  }
  return Rcpp::List::create(Rcpp::Named("quad") = quad,
                            Rcpp::Named("dLd") = dLd,
                            Rcpp::Named("e_prior") = e_prior,
                            Rcpp::Named("entropy") = entropy);
}

//' Expected precisions of the clusters of the Laplace Cholesky model
//'
//' E[Lambda] = G G' + diag(v) for each cluster, with G and v as in
//' laplace_stats_all_cpp(): laplace_moments()$E_Lambda for all the
//' clusters, with G G' from blocks of the triangular factor.
//'
//' @param U,H off-diagonal means and precisions (D x D x T0)
//' @param a1,B1 posterior shapes and rates of the squared diagonal (T0 x D)
//' @param threads number of threads
//' @param blas use R's BLAS
//' @return a D x D x T0 array
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector laplace_precision_all_cpp(const Rcpp::NumericVector& U,
                                              const Rcpp::NumericVector& H,
                                              const Eigen::Map<Eigen::MatrixXd> a1,
                                              const Eigen::Map<Eigen::MatrixXd> B1,
                                              const int threads,
                                              const bool blas) {
  FlushDenormals ftz;
  const int T0 = a1.rows();
  const int D = a1.cols();
  const size_t DD = (size_t) D * D;
  check_arrays(U, H, DD * T0);
  Rcpp::NumericVector out(DD * T0);
  out.attr("dim") = Rcpp::IntegerVector::create(D, D, T0);
  MatrixXd G = MatrixXd::Zero(D, D);
  for (int k = 0; k < T0; k++) {
    const double* Uk = U.begin() + DD * k;
    const double* Hk = H.begin() + DD * k;
    double* Ek = out.begin() + DD * k;
    for (int d = 0; d < D; d++) {
      const double s = std::sqrt(a1(k, d) / B1(k, d));
      G(d, d) = s;
      for (int j = d + 1; j < D; j++) G(j, d) = Uk[j + (size_t) d * D] * s;
    }
    lower_tcrossprod_into(G.data(), D, Ek, threads, blas);
    // plus the row sums of the variances of the off-diagonal elements
    for (int j = 1; j < D; j++) {
      long double s = 0.0;
      for (int d = 0; d < j; d++) s += 1.0 / Hk[j + (size_t) d * D];
      Ek[j + (size_t) j * D] += (double) s;
    }
  }
  return out;
}

//' Initial off-diagonal precisions of the Laplace Cholesky model
//'
//' @param D dimension
//' @param lam squared Laplace rates (length T0)
//' @return a D x D x T0 array with lam[k] below the diagonal of slice k and 0
//' elsewhere
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector laplace_init_prec_cpp(const int D,
                                          const Rcpp::NumericVector& lam) {
  const int T0 = lam.size();
  const size_t DD = (size_t) D * D;
  Rcpp::NumericVector out(DD * T0);
  out.attr("dim") = Rcpp::IntegerVector::create(D, D, T0);
  for (int k = 0; k < T0; k++) {
    double* Ok = out.begin() + DD * k;
    for (int d = 0; d < D; d++) {
      for (int j = d + 1; j < D; j++) Ok[j + (size_t) d * D] = lam[k] * 1.0;
    }
  }
  return out;
}
