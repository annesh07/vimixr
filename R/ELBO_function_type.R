#' ELBO calculating functions depending on type of model for covariance matrix
#'
#' @param X the data matrix
#' @param inverts a list of inverses
#' @param params a list of required arguments
#' 
#' @return No return value, called for side effects.
#' 
#' @importFrom Rfast rowsums colsums spdinv eachrow eachcol.apply Diag.fill Diag.matrix
#'
#' @export
#'
elbo_fixed_diagonal <- function(X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  Mu0 <- params$prior_mean_eta
  P <- params$P
  RP <- Rfast::colsums(P)
  L1 <- params[["post_mean_eta"]]
  L2 <- params[["post_precision_scalar_eta"]]
  L20 <- params[["prior_precision_scalar_eta"]]
  inv_C0 <- inverts[["inv_C0"]]
  inv_C00 <- inverts[["inv_C00"]]

  #the eta's
  L21 <- L1/c(L2) #sweep
  e20 <- -0.5*quadratic_form_diag(L21, inv_C00)
  e21 <- -0.5 * (D * L20)/L2
  e22 <- mat_mult_t(Mu0, inv_C00, L21)
  e2 <-  T0 * (-D/2 * log(2 * pi) + D * 0.5 * log(L20) -
                 0.5 * mat_mult_t(Mu0, inv_C00, Mu0)) +
    sum(e20) + sum(e21) + sum(e22)

  #the X's
  st <- kernel_cache(params, "fixed diagonal", X)
  e30 <- P * c(-0.5 * (if (is.null(st)) global_quad(X, inv_C0) else st$quad))
  e31 <- P * x_prod(X, inv_C0 %*% t(L21))
  e32 <- Rfast::eachrow(P, -0.5 * quadratic_form_diag(L21, inv_C0),
                              oper = "*")
  e33 <- Rfast::eachrow(P, -0.5 * sum(diag(inv_C0))/L2, oper = "*")
  e3 <- sum(P * (-0.5 * D * log(2 * pi) + 0.5 * saved_logdet(inverts, "logdet_inv_C0", inv_C0))) +
        sum(e30) + sum(e31) + sum(e32) + sum(e33)

  #the variational distribution
  e4 <- sum(D * log(L2)/2) - 0.5 * D * T0 * (log(2 * pi) + 1)

  return(c("e_mean"=e2, "e_data"=e3, "me_var"=-e4))
}

elbo_varied_diagonal <- function(X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  Mu0 <- params$prior_mean_eta
  P <- params$P
  RP <- Rfast::colsums(P)
  L1 <- params$post_mean_eta
  b1 <- params$prior_shape_scalar_cov
  b2 <- params$prior_rate_scalar_cov
  G1 <- params$post_shape_scalar_cov
  G2 <- params$post_rate_scalar_cov
  L2 <- params$post_precision_scalar_eta
  L20 <- params$prior_precision_scalar_eta
  inv_C00 <- inverts[["inv_C00"]]    #inverse of C00

  #the eta's
  L21 <- L1/c(L2)
  e20 <- -0.5 * quadratic_form_diag(L21, inv_C00)
  e21 <- - 0.5*(D*L20)/L2
  e22 <- mat_mult_t(Mu0, inv_C00, L21)
  e2 <-  T0*(-D/2*log(2*pi) + D*0.5*log(L20) -
               0.5*mat_mult_t(Mu0, inv_C00, Mu0)) +
    sum(e20) + sum(e21) + sum(e22)

  #the X's
  x2 <- if (is.null(inverts[["x2"]])) Rfast::rowsums(X^2) else inverts[["x2"]]
  e30 <- P * c(-0.5*(G1/G2)*x2)
  e31 <- P*(G1/G2)*x_prod(X, t(L21))
  e32 <- Rfast::eachrow(P, -0.5*(G1/G2)*Rfast::rowsums(L21^2), oper = "*")
  e33 <- Rfast::eachrow(P, -0.5*(G1/G2)*D/L2, oper = "*")
  e3 <- sum(P*(-0.5*D*log(2*pi) + 0.5*D*(digamma(G1) - log(G2)))) + 
        sum(e30) + sum(e31) + sum(e32) + sum(e33)

  #the sigma^2
  e4 <- b1*log(b2) - lgamma(b1) + (b1 - 1)*(digamma(G1) - log(G2)) - b2*G1/G2

  #the variational distributions
  e52 <- sum(D*log(L2)/2) - 0.5*D*T0*(log(2*pi)+1)
  e53 <- G1*log(G2) - lgamma(G1) + (G1-1)*(digamma(G1) - log(G2)) - G1
  e5 <- e52 + e53

  return(c("e_mean"=e2, "e_data"=e3, "e_cov"=e4, "me_var"=-e5))
}

elbo_fixed_full <- function(X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  Mu0 <- params$prior_mean_eta
  P <- params$P
  RP <- Rfast::colsums(P)
  L1 <- params$post_mean_eta
  C0 <- params$cov_data
  L2 <- params$post_cov_eta
  C00 <- params$prior_cov_eta
  inv_C0 <- inverts[["inv_C0"]]      #inverse of C00
  inv_C00 <- inverts[["inv_C00"]]    #inverse of C0

  st <- kernel_cache(params, "fixed full", X)
  quadX <- if (is.null(st)) global_quad(X, inv_C0) else st$quad
  eta_logdet <- if (is.null(st)) eta_cov_logdet(L2) else st$eta_logdet

  #the eta's
  L21 <- slice_rowprod(L1, L2)
  e20 <- -0.5 * quadratic_form_diag(L21, inv_C00)
  e21 <- -0.5*slice_trace(L2, inv_C00)
  e22 <- mat_mult_t(Mu0, inv_C00, L21)
  e2 <-  T0*(-D/2*log(2*pi) - 0.5*saved_logdet(inverts, "logdet_C00", C00) -
               0.5*mat_mult_t(Mu0, inv_C00, Mu0)) +
    sum(e20) + sum(e21) + sum(e22)

  #the X's
  e30 <- P * c(-0.5 * quadX)
  e31 <- P*x_prod(X, inv_C0 %*% t(L21))
  e32 <- Rfast::eachrow(P, -0.5 * quadratic_form_diag(L21, inv_C0),
                              oper = "*")
  e33 <- -0.5*slice_trace(L2, inv_C0)
  e34 <- P*matrix(e33, nrow = N, ncol = T0, byrow=TRUE)
  e3 <- N*(-0.5*D*log(2*pi) + 0.5*saved_logdet(inverts, "logdet_inv_C0", inv_C0)) +
    sum(e30) + sum(e31) + sum(e32) + sum(e34)

  #the variational distribution
  e42 <- -0.5*eta_logdet
  e4 <- sum(e42) - 0.5*D*T0*(log(2*pi)+1)

  return(c("e_mean"=e2, "e_data"=e3, "me_var"=-e4))
}

elbo_varied_IW_full <- function(X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  Mu0 <- params$prior_mean_eta
  P <- params$P
  RP <- Rfast::colsums(P)
  L1 <- params$post_mean_eta
  nu0 <- params$prior_df_cov
  V0 <- params$prior_scale_cov
  nu <- params$post_df_cov
  V <- params$post_scale_cov
  L2 <- params$post_cov_eta
  C00 <- params$prior_cov_eta
  inv_C00 <- inverts[["inv_C00"]]    #inverse of C00
  inv_V0 <- inverts[["inv_V0"]]      #inverse of V0

  inv_C0 <- nu*V           #expected inverse of C0; covariance matrix of data
  st <- kernel_cache(params, "IW global", X)
  quadX <- if (is.null(st)) global_quad(X, inv_C0) else st$quad
  eta_logdet <- if (is.null(st)) eta_cov_logdet(L2) else st$eta_logdet
  logdet_V <- if (is.null(st)) {
    c(determinant(V, logarithm = TRUE)$modulus)
  } else st$logdet_V

  #the eta's
  L21 <- slice_rowprod(L1, L2)
  e20 <- -0.5 * quadratic_form_diag(L21, inv_C00)
  e21 <- -0.5*slice_trace(L2, inv_C00)
  e22 <- mat_mult_t(Mu0, inv_C00, L21)
  e2 <-  T0*(-D/2*log(2*pi) - 0.5*saved_logdet(inverts, "logdet_C00", C00) -
               0.5*mat_mult_t(Mu0, inv_C00, Mu0)) +
    sum(e20) + sum(e21) + sum(e22)

  #the X's
  e30 <- P*c(-0.5 * quadX)
  e31 <- P*x_prod(X, inv_C0 %*% t(L21))
  e32 <- Rfast::eachrow(P, -0.5 * quadratic_form_diag(L21, inv_C0),
                              oper = "*")
  e33 <- -0.5*slice_trace(L2, inv_C0)
  e34 <- Rfast::eachrow(P, e33, oper = "*")
  e3 <- sum(P*(-0.5*D*log(2*pi) + 0.5*(sum(digamma(0.5*(nu + 1 - c(1:D)))) +
                                         D*log(2) +
                                         logdet_V))) +
   sum(e30) + sum(e31) + sum(e32) + sum(e34)

  #the C0
  e4 <- -0.5*nu0*D*log(2) - 0.25*D*(D-1)*log(pi) -
    sum(lgamma(0.5*(nu0 + 1 - c(1:D)))) +
    0.5*nu0*saved_logdet(inverts, "logdet_inv_V0", inv_V0) +
    0.5*(nu0 + D + 1)*(sum(digamma(0.5*(nu + 1 - c(1:D)))) +
                         D*log(2) + logdet_V) -
    0.5*sum(t(inv_V0) * inv_C0)

  #the variationa distributions
  e52 <- sum(-0.5*eta_logdet) -
   0.5*D*T0*(log(2*pi)+1)
  e53 <- -0.5*nu*D*log(2) - 0.25*D*(D-1)*log(pi) -
    sum(lgamma(0.5*(nu + 1 - c(1:D)))) -
    0.5*nu*logdet_V +
    0.5*(nu + D + 1)*(sum(digamma(0.5*(nu + 1 - c(1:D)))) +
                        D*log(2) + logdet_V) -
    0.5*nu*D
  e5 <- e52 + e53

  return(c("e_mean"=e2, "e_data"=e3, "e_cov"=e4, "me_var"=-e5))
}

elbo_varied_decomposed_full <- function(X, inverts, params){
  D <- params$D
  T0 <- params$T0
  Mu0 <- params$prior_mean_eta
  P <- params$P
  L1 <- params$post_mean_eta
  a1 <- c(params$post_shape_diag_decomp)
  b1 <- c(params$post_rate_diag_decomp)
  M <- params$post_scale_offdiag_decomp
  L2 <- params$post_cov_eta
  C00 <- params$prior_cov_eta
  inv_C00 <- inverts[["inv_C00"]]    #inverse of C00

  st <- kernel_cache(params, "decomposed", X)
  if (is.null(st)) {
    st <- decomposed_kernel_stats(X, params)
  }
  eta_logdet <- if (is.null(st$eta_logdet)) eta_cov_logdet(L2) else
    st$eta_logdet
  #expected inverse of C0; covariance matrix of data
  inv_C0 <- st$inv_C0

  #the eta's
  L21 <- slice_rowprod(L1, L2)
  e20 <- -0.5 * quadratic_form_diag(L21, inv_C00)
  e21 <- -0.5*slice_trace(L2, inv_C00)
  e22 <- mat_mult_t(Mu0, inv_C00, L21)
  e2 <-  T0*(-D/2*log(2*pi) - 0.5*saved_logdet(inverts, "logdet_C00", C00) -
               0.5*mat_mult_t(Mu0, inv_C00, Mu0)) +
    sum(e20) + sum(e21) + sum(e22)

  #the X's
  e30 <- P * c(-0.5 * st$quad)
  e31 <- P*x_prod(X, inv_C0 %*% t(L21))
  e32 <- Rfast::eachrow(P, -0.5 * quadratic_form_diag(L21, inv_C0),
                              oper = "*")
  e33 <- -0.5*slice_trace(L2, inv_C0)
  e34 <- Rfast::eachrow(P, e33, oper = "*")
  e3 <- sum(P*(-0.5*D*log(2*pi) + 0.5*st$E_logdet)) + sum(e30) +
    sum(e31) + sum(e32) + sum(e34)

  #the variational distributions
  e52 <- sum(-0.5*eta_logdet) -
    0.5*D*T0*(log(2*pi)+1)

  return(c("e_mean"=e2, "e_data"=e3, "e_cov"=st$e_prior,
           "me_var"=st$entropy - e52))
}

elbo_cs_IW <- function(X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  P <- params$P
  RP <- Rfast::colsums(P)
  nu0 <- params$prior_df_cs_cov
  V0 <- params$prior_scale_cs_cov
  nu1 <- params$post_df_cs_cov
  k0 <- params$scaling_cov_eta

  st <- kernel_cache(params, "IW cluster-specific", X)
  if (is.null(st)) {
    st <- iw_cs_kernel_stats(X, params)
  }
  #expectation of log-determinant of inverse of data covariance matrix
  E_log_C0 <- matrix(st$E_log_C0, nrow = 1, ncol = T0)

  #the eta_i's and C0_i's
  e20 <- -(k0/2)*st$mLm
  e21 <- k0*st$mLmu
  e22 <- -(k0/2)*st$muLmu
  e23 <- -0.5*st$trV0L
  e2 <- -0.5*D*T0*(log(2*pi)-log(k0)) + 0.5*(nu0 + D + 2)*sum(E_log_C0) + sum(e20) -
    (k0/2)*D*sum(1/(k0 + RP)) + sum(e21) + sum(e22) - 0.5*T0*nu0*D*log(2) -
    T0*(0.25*D*(D-1)*log(pi) + sum(lgamma(0.5*(nu0 + 1 - c(1:D))))) +
    0.5*T0*nu0*saved_logdet(inverts, "logdet_V0", V0) + sum(e23)

  #the data x_n's: -(x - m)' E[C0^{-1}] (x - m)/2 for each cluster
  e3 <- -N*0.5*D*log(2*pi) + sum(RP*0.5*E_log_C0) - 0.5*sum(P*st$quad) -
    0.5*D*sum(RP/(k0 + RP))

  #the variationa distributions
  e420 <- 0.5*D*log(k0 + RP) + 0.5*c(E_log_C0)
  e421 <- apply(nu1, 2, function(x){-0.25*D*(D-1)*log(pi) -
      sum(lgamma(0.5*(x + 1 - c(1:D))))})
  e422 <- st$logdet_V1
  e4 <- -0.5*D*T0*log(2*pi) + sum(e420) - 0.5*D*T0 - 0.5*D*log(2)*sum(nu1) +
    sum(e421) + 0.5*sum(nu1*e422) + 0.5*sum((nu1 + D + 1)*E_log_C0) -
    0.5*D*sum(nu1)

  return(c("e_mean_cov"=e2, "e_data"=e3, "me_var"=-e4))
}


#' Kernel quantities of the cluster-specific Inverse-Wishart model
#'
#' @param X the data matrix
#' @param params a list of required arguments
#' @param P `NULL`, or the allocation probability matrix from which the scale
#' matrices were formed in the update: with a diagonal prior scale, the
#' quantities of the clusters with few samples (fewer than a third of the
#' dimension) are then computed exactly from the small matrix of the
#' Woodbury identity instead of the Cholesky factor of the scale matrix
#'
#' @return a list with `model`, the quadratic forms `quad` (N x T0) of the
#' samples around the cluster means under the expected precisions, and by
#' cluster `E_log_C0`, `logdet_V1`, `mLm`, `mLmu`, `muLmu` (quadratic forms of
#' the means and of the prior mean) and `trV0L` (trace of the prior scale
#' times the expected precision)
#'
#' @keywords internal
#' @noRd
iw_cs_kernel_stats <- function(X, params, P = NULL){
  D <- params$D
  T0 <- params$T0
  Mu0 <- c(params$prior_mean_eta)
  V0 <- matrix(as.double(params$prior_scale_cs_cov), D, D)
  V0_diag <- is_diagonal_cpp(V0)
  nu1 <- c(params$post_df_cs_cov)
  #E[C0^{-1}] = nu1 V1^{-1}, from the Cholesky factor V1 = R'R (in C++)
  cs <- iw_stats_cpp(X, if (is.null(P)) matrix(0, 0, 0) else P,
                     params$post_mean_eta, Mu0, params$scaling_cov_eta,
                     params$post_scale_cs_cov, V0, V0_diag, as.double(nu1),
                     vmx_threads(), vmx_blas())
  E_log_C0 <- numeric(T0)
  for (i in 1:T0){
    E_log_C0[i] <- sum(digamma(0.5*(nu1[i] + 1 - c(1:D)))) + D*log(2) -
      cs$logdet_V1[i]
  }
  return(list("model" = "IW cluster-specific",
              "quad" = cs$quad, "E_log_C0" = E_log_C0,
              "logdet_V1" = cs$logdet_V1, "mLm" = cs$mLm, "mLmu" = cs$mLmu,
              "muLmu" = cs$muLmu, "trV0L" = cs$trV0L, "lowrank" = cs$W))
}


#' Inverses of the scale matrices of the cluster-specific Inverse-Wishart
#' model
#'
#' From the small matrices of the Woodbury identity saved with the kernel
#' quantities of the last update when they are still those of `params` (see
#' [iw_cs_kernel_stats()]), from the Cholesky factors otherwise.
#'
#' @param X the data matrix
#' @param params a list of required arguments
#'
#' @return the D x D x T0 array of the inverses of `params$post_scale_cs_cov`
#'
#' @keywords internal
#' @noRd
iw_inverse_all <- function(X, params){
  V1 <- params$post_scale_cs_cov
  if (length(dim(V1)) != 3) {
    return(spd_inverse_all(V1))
  }
  st <- kernel_cache(params, "IW cluster-specific", X)
  W <- if (is.null(st$lowrank)) list() else st$lowrank
  D <- params$D
  V0 <- matrix(as.double(params$prior_scale_cs_cov), D, D)
  return(iw_inverse_all_cpp(V1, W, diag(V0) + 1e-6, vmx_threads(), vmx_blas()))
}
