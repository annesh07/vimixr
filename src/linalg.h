// Matrix products of the C++ kernels through R's BLAS and LAPACK: with an
// optimised BLAS (OpenBLAS, MKL, Accelerate, ...) these are much faster than
// Eigen's own products, which R compiles for generic processors. The kernels
// use these functions when `blas` is true, and Eigen with OpenMP otherwise.
#ifndef VIMIXR_LINALG_H
#define VIMIXR_LINALG_H

#define USE_FC_LEN_T
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif

// Y (m x n, leading dimension ldy) <- Y tri(A), with A (n x n) lower (or
// upper) triangular, unit diagonal if `unit`
inline void blas_trmm_right(double* Y, int m, int n, const double* A,
                            int lda, int ldy, bool upper, bool unit) {
  const double one = 1.0;
  F77_CALL(dtrmm)("R", upper ? "U" : "L", "N", unit ? "U" : "N", &m, &n, &one,
                  A, &lda, Y, &ldy FCONE FCONE FCONE FCONE);
}

inline void blas_trmm_right_lower(double* Y, int m, int n, const double* A,
                                  int lda, int ldy, bool unit) {
  blas_trmm_right(Y, m, n, A, lda, ldy, false, unit);
}

// inverse of an upper triangular matrix A (n x n) in place; returns info
inline int lapack_trtri_upper(double* A, int n) {
  int info = 0;
  F77_CALL(dtrtri)("U", "N", &n, A, &n, &info FCONE FCONE);
  return info;
}

// lower triangle of S (n x n) <- beta S + Z' Z, with Z (k x n)
inline void blas_syrk_lower(double* S, int n, int k, const double* Z, int ldz,
                            double beta) {
  const double one = 1.0;
  F77_CALL(dsyrk)("L", "T", &n, &k, &one, Z, &ldz, &beta, S, &n FCONE FCONE);
}

// C (m x n) <- op(A) B, with op(A) m x k
inline void blas_gemm(double* C, int m, int n, int k, const double* A, int lda,
                      bool transA, const double* B, int ldb) {
  const double one = 1.0, zero = 0.0;
  F77_CALL(dgemm)(transA ? "T" : "N", "N", &m, &n, &k, &one, A, &lda, B, &ldb,
                  &zero, C, &m FCONE FCONE);
}

// C (m x n, leading dimension ldc) <- op(A) B, with op(A) m x k
inline void blas_gemm_ld(double* C, int ldc, int m, int n, int k,
                         const double* A, int lda, bool transA,
                         const double* B, int ldb) {
  const double one = 1.0, zero = 0.0;
  F77_CALL(dgemm)(transA ? "T" : "N", "N", &m, &n, &k, &one, A, &lda, B, &ldb,
                  &zero, C, &ldc FCONE FCONE);
}

// C (m x n, leading dimension ldc) <- A B', with A (m x k) and B (n x k)
inline void blas_gemm_nt(double* C, int ldc, int m, int n, int k,
                         const double* A, int lda, const double* B, int ldb) {
  const double one = 1.0, zero = 0.0;
  F77_CALL(dgemm)("N", "T", &m, &n, &k, &one, A, &lda, B, &ldb, &zero, C, &ldc
                  FCONE FCONE);
}

// inverse of A (n x n) from its upper Cholesky factor, in place (upper
// triangle); returns info
inline int lapack_potri_upper(double* A, int n) {
  int info = 0;
  F77_CALL(dpotri)("U", &n, A, &n, &info FCONE);
  return info;
}

// Cholesky factorization (lower) of A (n x n) in place; returns info
inline int lapack_potrf_lower(double* A, int n) {
  int info = 0;
  F77_CALL(dpotrf)("L", &n, A, &n, &info FCONE);
  return info;
}

// Cholesky factorization (upper, A = R'R) of A (n x n) in place; returns info
inline int lapack_potrf_upper(double* A, int n) {
  int info = 0;
  F77_CALL(dpotrf)("U", &n, A, &n, &info FCONE);
  return info;
}

// solves A x = b in place with the lower Cholesky factor of A
inline void lapack_potrs_lower(const double* L, int n, double* b) {
  int info = 0, one = 1;
  F77_CALL(dpotrs)("L", &n, &one, L, &n, b, &n, &info FCONE);
}

#endif
