#' Number of threads of the C++ kernels
#'
#' The option `vimixr.threads` if set, otherwise the number of physical cores
#' (at most 2 during `R CMD check`).
#'
#' @return a positive integer
#'
#' @keywords internal
#' @noRd
vmx_threads <- function(){
  n <- getOption("vimixr.threads")
  if (is.null(n)) {
    n <- vmx_env$cores
    if (is.null(n)) {
      n <- parallel::detectCores(logical = FALSE)
      if (is.na(n)) {
        n <- 1L
      }
      if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) {
        n <- min(n, 2L)
      }
      vmx_env$cores <- n
    }
  }
  return(max(1L, as.integer(n)))
}

vmx_env <- new.env(parent = emptyenv())


#' Whether the C++ kernels use R's BLAS and LAPACK
#'
#' The option `vimixr.blas` if set (`TRUE` or `FALSE`); otherwise `TRUE` when
#' R uses an optimised BLAS (OpenBLAS, MKL, BLIS, Accelerate, ...), whose
#' products are much faster than Eigen's, and `FALSE` with the reference
#' BLAS, which is slower than Eigen.
#'
#' @return a logical
#'
#' @keywords internal
#' @noRd
vmx_blas <- function(){
  b <- getOption("vimixr.blas")
  if (!is.null(b)) {
    return(isTRUE(b))
  }
  if (is.null(vmx_env$blas)) {
    lib <- tolower(paste(c(extSoftVersion()[["BLAS"]], La_library(),
                           utils::sessionInfo()$BLAS), collapse = " "))
    vmx_env$blas <- grepl(paste0("openblas|mkl|blis|accelerate|veclib|",
                                 "flexiblas|atlas|armpl|aocl|goto"), lib)
  }
  return(vmx_env$blas)
}


#' Weights at or below this value are left out of the scatter matrices
#'
#' @keywords internal
#' @noRd
vmx_weight_floor <- 1e-12


#' Quadratic forms of the rows of X under each cluster
#'
#' `Q[n, k] = |(x_n - m_k)' G_k|^2 + sum_j v[k, j] (x_nj - m_kj)^2`, with
#' `G_k` lower triangular, so that `Q[n, k]` is the quadratic form of
#' `x_n - m_k` under `G_k G_k' + diag(v[k, ])`.
#'
#' @param X data (N x D)
#' @param M means (T0 x D)
#' @param G lower triangular factors (D x D x T0 array, or a D x D matrix
#' when T0 = 1)
#' @param V `NULL` or diagonal terms (T0 x D)
#' @param upper `TRUE` if the factors are upper triangular
#'
#' @return a N x T0 matrix
#'
#' @keywords internal
#' @noRd
quad_forms <- function(X, M, G, V = NULL, upper = FALSE){
  if (is.null(V)) {
    V <- matrix(0, 0, 0)
  }
  return(quad_forms_cpp(X, M, as.vector(G), V, vmx_threads(), vmx_blas(),
                        upper))
}


#' Inverse of an upper triangular matrix
#'
#' @param R upper triangular matrix, such as the output of `chol()`
#'
#' @return `backsolve(R, diag(nrow(R)))`, with LAPACK's triangular inverse
#'
#' @keywords internal
#' @noRd
tri_inverse <- function(R){
  return(tri_inverse_upper_cpp(R, vmx_blas(), vmx_threads()))
}


#' Weighted scatter matrix around a centre
#'
#' `sum_n w_n (x_n - m)(x_n - m)'` over the samples with weight above
#' [vmx_weight_floor].
#'
#' @param X data (N x D)
#' @param w weights (length N)
#' @param m centre (length D)
#'
#' @return a D x D matrix
#'
#' @keywords internal
#' @noRd
weighted_scatter <- function(X, w, m){
  return(weighted_scatter_cpp(X, as.numeric(w), as.numeric(m),
                              vmx_weight_floor, vmx_threads(), vmx_blas()))
}


#' Lower triangular factor of a symmetric positive definite matrix
#'
#' @param A matrix (D x D)
#'
#' @return `G` lower triangular with `G G' = A`
#'
#' @keywords internal
#' @noRd
lower_factor <- function(A){
  return(t(chol(A)))
}


#' Inverse and log-determinant of a symmetric positive definite matrix
#'
#' @param A matrix (D x D)
#'
#' @return a list with `inv` and `logdet`
#'
#' @keywords internal
#' @noRd
spd_inverse <- function(A){
  R <- chol(A)
  return(list("inv" = chol2inv(R), "logdet" = 2*sum(log(diag(R)))))
}


#' Inverse of a symmetric positive definite matrix
#'
#' The same as `Rfast::spdinv()`, through LAPACK.
#'
#' @param A matrix (D x D)
#'
#' @return the inverse of `A`
#'
#' @keywords internal
#' @noRd
spd_inv <- function(A){
  return(chol2inv(chol(A)))
}


#' Quadratic forms of the samples around a centre, by a dense product
#'
#' Used when a precision matrix is numerically not positive definite enough
#' for its Cholesky factor.
#'
#' @param X data (N x D)
#' @param m centre (length D)
#' @param A matrix (D x D)
#'
#' @return `diag((X - m) A (X - m)')`
#'
#' @keywords internal
#' @noRd
quad_dense <- function(X, m, A){
  Xc <- sweep(X, 2, m)
  return(Rfast::rowsums((Xc %*% A)*Xc))
}


#' Products of the data with small matrices
#'
#' `x_prod(X, B)` is `X %*% B` and `t_prod(P, X)` is `t(P) %*% X`, in C++
#' without copying `X`, in parallel.
#'
#' @param X,P large matrices (N rows)
#' @param B small matrix
#'
#' @return the product
#'
#' @keywords internal
#' @noRd
x_prod <- function(X, B){
  B <- as.matrix(B)
  storage.mode(B) <- "double"
  return(prod_cpp(X, B, FALSE, vmx_threads(), vmx_blas()))
}

#' @rdname x_prod
#' @noRd
t_prod <- function(P, X){
  return(prod_cpp(P, X, TRUE, vmx_threads(), vmx_blas()))
}


#' Means and traces with the covariances of the cluster means
#'
#' `slice_rowprod(L1, L2)[k, ] = L1[k, ] %*% L2[, , k]` and
#' `slice_trace(L2, A)[k] = sum(t(A) * L2[, , k])`, without copying the slices.
#'
#' @param L1 matrix (T0 x D)
#' @param L2 array (D x D x T0)
#' @param A matrix (D x D)
#'
#' @keywords internal
#' @noRd
slice_rowprod <- function(L1, L2){
  L1 <- as.matrix(L1)
  storage.mode(L1) <- "double"
  return(slice_rowprod_cpp(L1, as.vector(L2), vmx_threads()))
}

#' @rdname slice_rowprod
#' @noRd
slice_trace <- function(L2, A){
  At <- t(A)
  storage.mode(At) <- "double"
  return(c(slice_dot_cpp(as.vector(L2), At, vmx_threads())))
}


#' Slices of a D x D x T0 array in a new order
#'
#' @param A array (D x D x T0)
#' @param ord new order of the slices
#'
#' @return `A[, , ord, drop = FALSE]`
#'
#' @keywords internal
#' @noRd
permute_slices <- function(A, ord){
  if (length(dim(A)) != 3) {
    return(A[, , ord, drop = FALSE])
  }
  return(permute_slices_cpp(A, as.integer(ord)))
}


#' G G' for a lower triangular G
#'
#' @param G lower triangular matrix
#'
#' @return `tcrossprod(G)`, from blocks of the triangle
#'
#' @keywords internal
#' @noRd
lower_tcrossprod <- function(G){
  return(lower_tcrossprod_cpp(G, vmx_threads(), vmx_blas()))
}


#' Inverses of the slices of an array of symmetric positive definite matrices
#'
#' @param A D x D x T0 array
#'
#' @return the array of the `chol2inv(chol(A[, , k]))`
#'
#' @keywords internal
#' @noRd
spd_inverse_all <- function(A){
  if (length(dim(A)) != 3) {
    return(array(apply(A, 3, function(x){spd_inv(x)}), dim = dim(A)))
  }
  return(spd_inverse_all_cpp(A, vmx_threads(), vmx_blas()))
}
