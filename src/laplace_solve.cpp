// Column regressions of the Laplace Cholesky kernels, in parallel over the
// columns, from one cross-product of the data.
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

Eigen::MatrixXd crossprod_cpp(const Eigen::Map<Eigen::MatrixXd> Z,
                              const int threads, const bool blas);

//' Means of the off-diagonal ratios of the Laplace Cholesky kernels
//'
//' For each column d, with idx = (d + 1):D, s = Z[, idx]' Z[, d] and
//' e = E[idx, d]: U[idx, d] = -(Z[, idx]' Z[, idx] + diag(e))^{-1} s and
//' q[d] = |Z[, d]|^2 + U[idx, d]' s. The system is solved by Cholesky when
//' it has at most n = nrow(Z) unknowns, and through the n x n Woodbury
//' system otherwise.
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
  const int n = Z.rows();
  const int D = Z.cols();
  FlushDenormals ftz;
  MatrixXd S = crossprod_cpp(Z, threads, blas);
  VectorXd q = S.diagonal();
  MatrixXd U = MatrixXd::Zero(D, D);
  std::vector<double> qs(D, 0.0);
  bool bad = false;
#ifdef _OPENMP
#pragma omp parallel num_threads(blas ? 1 : threads)
#endif
  {
  FlushDenormals ftz;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
  for (int d = 0; d < D - 1; d++) {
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
      VectorXd w = e.cwiseInverse();
      MatrixXd Zw = Z.rightCols(p) * w.cwiseSqrt().asDiagonal();
      MatrixXd K = Zw * Zw.transpose();
      K.diagonal().array() += 1.0;
      VectorXd ws = w.cwiseProduct(s);
      VectorXd t = Z.rightCols(p) * ws;
      VectorXd r = Z.rightCols(p).transpose() * K.llt().solve(t);
      u = -(ws - w.cwiseProduct(r));
    }
    U.col(d).tail(p) = u;
    qs[d] = u.dot(s);
  }
  }
  if (bad) {
    Rcpp::stop("a column system of the sparse kernel is not positive definite");
  }
  for (int d = 0; d < D; d++) q[d] += qs[d];
  return Rcpp::List::create(Rcpp::Named("U") = U, Rcpp::Named("q") = q);
}
