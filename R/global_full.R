#' Centred cross-product of the data
#'
#' `X - xbar` crossed with itself, with `xbar` the column means of `X`; taken
#' from `inverts` when already computed (it does not change between
#' iterations).
#'
#' @param X the data matrix
#' @param inverts a list of inverses, possibly holding `Xbar` and `XtXc`
#'
#' @return a list with `Xbar` and `XtXc`
#'
#' @keywords internal
#' @noRd
global_crossprod <- function(X, inverts){
  if (!is.null(inverts[["XtXc"]])) {
    return(list("Xbar" = inverts[["Xbar"]], "XtXc" = inverts[["XtXc"]]))
  }
  xbar <- colMeans(X)
  return(list("Xbar" = xbar,
              "XtXc" = crossprod_cpp(sweep(X, 2, xbar), vmx_threads(), vmx_blas())))
}


#' Scatter of the samples around the means of their clusters
#'
#' `sum_k sum_n P[n, k] (x_n - m_k)(x_n - m_k)'` when the rows of `P` sum to
#' 1, from the cross-product of the centred data: O(T0 N D + T0 D^2) once that
#' cross-product is known.
#'
#' @param X the data matrix
#' @param P allocation probability matrix (N x T0)
#' @param means cluster means (T0 x D)
#' @param inverts a list of inverses, see [global_crossprod()]
#'
#' @return a D x D matrix
#'
#' @keywords internal
#' @noRd
global_scatter <- function(X, P, means, inverts){
  g <- global_crossprod(X, inverts)
  RP <- Rfast::colsums(P)
  SXc <- t_prod(P, X) - outer(RP, g$Xbar)
  Mc <- sweep(means, 2, g$Xbar)
  A <- crossprod(SXc, Mc)
  return(g$XtXc - A - t(A) + crossprod(Mc*sqrt(RP)))
}


#' Update of the cluster means of the global covariance models
#'
#' @param SX `t(P) %*% X` (T0 x D)
#' @param RP cluster sizes (length T0)
#' @param inv_C0 expected precision of the data (D x D)
#' @param inv_C00 prior precision of the cluster means (D x D)
#' @param Mu00 prior mean times prior precision (1 x D)
#'
#' @return a list with `L1` (precision times mean), `L2` (covariances, D x D x
#' T0), `L21` (means) and `logdet` (log-determinants of the covariances)
#'
#' @keywords internal
#' @noRd
global_eta_update <- function(SX, RP, inv_C0, inv_C00, Mu00){
  T0 <- nrow(SX)
  D <- ncol(SX)
  L1 <- matrix(c(Mu00), T0, D, byrow = TRUE) + SX %*% inv_C0
  L2 <- array(0, c(D, D, T0))
  L21 <- matrix(0, T0, D)
  logdet <- numeric(T0)
  for (i in 1:T0){
    sp <- spd_inverse(inv_C00 + RP[i]*inv_C0)
    L2[,,i] <- sp$inv
    logdet[i] <- -sp$logdet
    L21[i,] <- sp$inv %*% L1[i,]
  }
  return(list("L1" = L1, "L2" = L2, "L21" = L21, "logdet" = logdet))
}


#' Log-determinants of the covariances of the cluster means
#'
#' @param L2 covariances (D x D x T0)
#'
#' @return a vector of length T0
#'
#' @keywords internal
#' @noRd
eta_cov_logdet <- function(L2){
  return(apply(L2, 3, function(x){
    2*sum(log(diag(chol(x))))
  }))
}


#' Quadratic forms of the samples under a precision matrix
#'
#' @param X the data matrix
#' @param A precision matrix (D x D)
#'
#' @return `diag(X A X')`
#'
#' @keywords internal
#' @noRd
global_quad <- function(X, A){
  G <- tryCatch(lower_factor(A), error = function(e) NULL)
  if (is.null(G)) {
    return(quad_dense(X, numeric(ncol(X)), A))
  }
  return(c(quad_forms(X, matrix(0, 1, ncol(X)), G)))
}


#' Kernel quantities of the global Cholesky Normal-Gamma model
#'
#' @param X the data matrix
#' @param params a list of required arguments
#' @param moments `NULL`, or the moments of the precision when they are
#' already computed
#'
#' @return a list with `model`, the expected precision `inv_C0`, its expected
#' log-determinant `E_logdet`, the quadratic forms `quad` of the samples and
#' the prior and entropy terms of the precision
#'
#' @keywords internal
#' @noRd
decomposed_kernel_stats <- function(X, params, moments = NULL){
  D <- params$D
  a1 <- c(params$post_shape_diag_decomp)
  b1 <- c(params$post_rate_diag_decomp)
  M <- params$post_scale_offdiag_decomp
  c0 <- params$prior_var_offdiag_decomp
  mo <- if (is.null(moments)) {
    chol_ng_moments(M, a1, b1, mu0 = params$prior_mean_offdiag_decomp,
                    c0 = c0)
  } else moments
  te <- chol_ng_terms(params$prior_shape_diag_decomp,
                      params$prior_rate_diag_decomp, c0, a1, b1, M, mo)
  z <- matrix(0, 1, D)
  quad <- c(quad_forms(X, z, mo$factor))
  if (!is.null(mo$factor2)) {
    quad <- quad + c(quad_forms(X, z, mo$factor2))
  }
  return(list("model" = "decomposed", "inv_C0" = mo$E_Lambda,
              "E_logdet" = mo$E_logdet, "quad" = quad,
              "e_prior" = te[["e_prior"]], "entropy" = te[["entropy"]]))
}


#' Kernel quantities saved by the last update, if they are still valid
#'
#' The update functions save the quantities of the kernels they computed (the
#' quadratic forms of the samples, log-determinants, ...) in `params$.cache`,
#' with the data and the parameters they were computed from. They are used
#' only if the data and every parameter except the allocations and the
#' concentration parameter are still the same R objects (or equal to them),
#' so a change to the parameters made between an update and the ELBO is
#' always taken into account.
#'
#' @param params a list of required arguments
#' @param model name of the model in the saved quantities
#' @param X the data matrix
#'
#' @return the saved list, or `NULL`
#'
#' @keywords internal
#' @noRd
kernel_cache <- function(params, model, X){
  st <- params$.cache
  if (is.null(st) || !identical(st$model, model) ||
      !identical(st$.key, cache_key(params, X))) {
    return(NULL)
  }
  return(st)
}


#' Data and parameters that the saved kernel quantities depend on
#'
#' @param params a list of required arguments
#' @param X the data matrix
#'
#' @return a list
#'
#' @keywords internal
#' @noRd
cache_key <- function(params, X){
  fields <- setdiff(names(params),
                    c("P", "log_prob_matrix", "post_shape_alpha",
                      "post_rate_alpha", ".cache", "laplace_kernel_steps",
                      "laplace_variance_steps"))
  return(c(list(".X" = X), params[fields]))
}


#' Saves kernel quantities with the data and parameters they belong to
#'
#' @param params a list of required arguments, holding the quantities in
#' `params$.cache`
#' @param X the data matrix
#'
#' @return `params`
#'
#' @keywords internal
#' @noRd
seal_cache <- function(params, X){
  if (!is.null(params$.cache)) {
    st <- params$.cache
    params$.cache <- NULL
    st$.key <- cache_key(params, X)
    params$.cache <- st
  }
  return(params)
}


#' Log-determinant of a fixed matrix, saved in `inverts` when available
#'
#' @param inverts a list of inverses
#' @param name name of the saved value
#' @param A the matrix
#'
#' @return the log-determinant of `A`
#'
#' @keywords internal
#' @noRd
saved_logdet <- function(inverts, name, A){
  if (!is.null(inverts[[name]])) {
    return(inverts[[name]])
  }
  return(c(determinant(A, logarithm = TRUE)$modulus))
}
