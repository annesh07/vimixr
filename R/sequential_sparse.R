#' Variational parameters of the Sparse DPMM kernel given the allocations
#'
#' @param X the data matrix
#' @param P allocation probability matrix (N x T0)
#' @param params a list of required arguments
#'
#' @return a list with `a1`, `B1`, `C1` and `L1`
#'
#' @keywords internal
#' @noRd
sparse_kernel_update <- function(X, P, params){
  T0 <- ncol(P)
  Mu0 <- params$prior_mean_eta
  a0 <- params$prior_shape_d_cs_cov
  b0 <- params$prior_rate_d_cs_cov
  c0 <- params$prior_var_offd_cs_cov
  k0 <- params$scaling_cov_eta
  B1 <- params$post_rate_d_cs_cov
  C1 <- params$post_var_offd_cs_cov
  L1 <- params$post_mean_eta
  
  RP <- Rfast::colsums(P)
  a1 <- matrix(a0 + 0.5*RP, nrow = 1, ncol = T0)
  L1_constant <- crossprod(X, P)
  B1_constant <- crossprod(X^2, P)
  for (i in 1:T0){
    L1[i,] <- (Mu0*k0 + L1_constant[,i])/(k0 + RP[i])
    B1[i,] <- b0[i,] + 0.5*B1_constant[,i] + (0.5*k0*Mu0^2) -
      0.5*(k0 + RP[i])*L1[i,]^2
  }
  C1[] <- sparse_offdiag_stats(X, P, c(Mu0), k0, c0)
  return(list("a1" = a1, "B1" = B1, "C1" = C1, "L1" = L1))
}


#' One sequential sweep of the allocation update for the Sparse DPMM
#'
#' @param X the data matrix
#' @param params a list of required arguments
#' @param order order in which the samples are visited
#'
#' @return the updated allocation probability matrix
#'
#' @keywords internal
#' @noRd
sparse_sequential_sweep <- function(X, params, order){
  am <- alpha_moments(params)
  P <- sparse_sequential_sweep_cpp(X, params$P, c(params$prior_mean_eta),
                                   c(params$prior_shape_d_cs_cov),
                                   params$prior_rate_d_cs_cov,
                                   params$scaling_cov_eta,
                                   am$mean, am$var, order - 1L)
  P <- pmax(P, 1e-300)
  return(P/Rfast::rowsums(P))
}


#' One iteration of the Sparse DPMM with sequential allocation updates
#'
#' @param X the data matrix
#' @param params a list of required arguments
#'
#' @return Updated parameters
#'
#' @keywords internal
#' @noRd
sparse_sequential_update <- function(X, params){
  P <- sparse_sequential_sweep(X, params, sample.int(nrow(X)))
  kernel <- sparse_kernel_update(X, P, params)
  ord <- order(Rfast::colsums(P), decreasing = TRUE)
  params$P <- P[, ord]
  params$log_prob_matrix <- log(params$P)
  params$post_shape_d_cs_cov <- kernel$a1[1, ord, drop = FALSE]
  params$post_rate_d_cs_cov <- kernel$B1[ord, ]
  params$post_var_offd_cs_cov <- kernel$C1[ord, ]
  params$post_mean_eta <- kernel$L1[ord, ]
  
  #update for concentration parameter alpha, unless it is fixed
  if (!isTRUE(params$fixed_alpha)) {
    alpha_post <- update_alpha(params$P, nrow(X), params$prior_shape_alpha,
                               params$prior_rate_alpha)
    params$post_shape_alpha <- alpha_post[["post_shape_alpha"]]
    params$post_rate_alpha <- alpha_post[["post_rate_alpha"]]
  }
  return(params)
}