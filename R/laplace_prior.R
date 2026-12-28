#' Kernel update of a cluster precision with Laplace Cholesky prior
#'
#' Precision `Lambda = L L'`, with `L` lower triangular, `L[d, d]^2 ~
#' Gamma(a0[d], b0[d])` and `L[j, d] ~ Laplace(0, c0)` for `j > d`, i.e. with
#' rate `lambda = 1/c0`, written as `L[j, d] | tau ~ N(0, tau)`,
#' `tau ~ Exp(lambda^2/2)`. With
#' `u_d = L[(d + 1):D, d] / L[d, d]`, the variational posterior is
#' `L[d, d]^2 ~ Gamma(a1[d], b1[d])` and, given `L[d, d]`, independent
#' `u[j, d] ~ N(U[j, d], 1/(L[d, d]^2 H[j, d]))`.
#'
#' @param Z matrix whose cross-product is the scatter matrix (n x D)
#' @param R number of observations
#' @param a0,b0 prior shapes and rates of the diagonal (length 1 or D)
#' @param E expected inverse variances `E[1/tau]` (D x D, strictly lower
#' triangular)
#'
#' @return a list with `a1`, `b1`, `U` and `H`
#'
#' @keywords internal
#' @noRd
laplace_kernel_update <- function(Z, R, a0, b0, E){
  D <- ncol(Z)
  sol <- laplace_column_solve(Z, E)
  H <- matrix(Rfast::colsums(Z^2), D, D) + E
  H[upper.tri(H, diag = TRUE)] <- 0
  return(list("a1" = rep_len(a0 + 0.5*R, D),
              "b1" = rep_len(b0, D) + 0.5*sol$q,
              "U" = sol$U, "H" = H))
}


#' Regressions of the Laplace Cholesky model
#'
#' For each column `d`, solves `A u = -s` with `S = Z'Z`,
#' `s = S[(d + 1):D, d]` and `A = S[(d + 1):D, (d + 1):D] +
#' diag(E[(d + 1):D, d])`, by a Cholesky factorization of `A` or, when `A`
#' has more rows than `Z`, by the Woodbury identity.
#'
#' @param Z matrix whose cross-product is the scatter matrix (n x D)
#' @param E expected inverse variances (D x D, strictly lower triangular)
#'
#' @return a list with `U` (D x D, strictly lower triangular) and `q`
#' (`S[d, d] - s' A^{-1} s` for each column)
#'
#' @keywords internal
#' @noRd
laplace_column_solve <- function(Z, E){
  return(laplace_column_solve_cpp(Z, E, vmx_threads(), vmx_blas()))
}


#' Moments of the Laplace Cholesky variational posterior
#'
#' @param U,H off-diagonal means and precisions, see [laplace_kernel_update()]
#' @param a1,b1 shapes and rates of the squared diagonal of `L`
#'
#' @return a list with the expected precision `E_Lambda`, the expected
#' log-determinant `E_logdet`, `E_psi` and `E_logpsi` (moments of
#' `L[d, d]^2`) and `E_L2` (second moments of the off-diagonal elements of
#' `L`, strictly lower triangular)
#'
#' @keywords internal
#' @noRd
laplace_moments <- function(U, H, a1, b1){
  D <- nrow(U)
  lower <- lower.tri(U)
  E_psi <- a1/b1
  inv_H <- matrix(0, D, D)
  inv_H[lower] <- 1/H[lower]
  B <- U
  diag(B) <- 1
  E_Lambda <- tcrossprod(B*rep(sqrt(E_psi), each = D))
  diag(E_Lambda) <- diag(E_Lambda) + rowSums(inv_H)
  E_logpsi <- digamma(a1) - log(b1)
  return(list("E_Lambda" = E_Lambda, "E_logdet" = sum(E_logpsi),
              "E_psi" = E_psi, "E_logpsi" = E_logpsi,
              "E_L2" = laplace_E_L2(U, H, a1, b1)))
}


#' Second moments of the off-diagonal elements of the Laplace Cholesky
#' factor
#'
#' @param U,H off-diagonal means and precisions, see [laplace_kernel_update()]
#' @param a1,b1 shapes and rates of the squared diagonal of `L`
#'
#' @return a D x D matrix, strictly lower triangular
#'
#' @keywords internal
#' @noRd
laplace_E_L2 <- function(U, H, a1, b1){
  D <- nrow(U)
  lower <- lower.tri(U)
  E_L2 <- matrix(0, D, D)
  E_L2[lower] <- (U^2*rep(a1/b1, each = D))[lower] + 1/H[lower]
  return(E_L2)
}


#' Moments of the optimal variational posterior of the Laplace mixing
#' variances
#'
#' Given `E[L^2] = b` and `E[lambda^2] = a`, `q(tau)` is generalized
#' inverse-Gaussian with index 1/2.
#'
#' @param E_L2 second moments of the off-diagonal elements
#' @param E_lambda2 expectation of `lambda^2`
#'
#' @return a list with `E_inv_tau` and `E_tau`
#'
#' @keywords internal
#' @noRd
laplace_tau_moments <- function(E_L2, E_lambda2){
  return(list("E_inv_tau" = sqrt(E_lambda2/E_L2),
              "E_tau" = sqrt(E_L2/E_lambda2) + 1/E_lambda2))
}


#' Off-diagonal terms of the ELBO of the Laplace Cholesky model
#'
#' Expected log-prior of the off-diagonal elements with `q(tau)` at its
#' optimum, plus their entropy. The `E[log L[d, d]^2]/2` terms of the
#' prior and of the entropy cancel and are left out.
#'
#' @param E_L2 second moments of the off-diagonal elements (vector)
#' @param H precisions of the off-diagonal elements (vector)
#' @param E_lambda2,E_loglambda2 moments of `lambda^2`
#'
#' @return a vector with `e_prior` and `entropy`
#'
#' @keywords internal
#' @noRd
laplace_offdiag_terms <- function(E_L2, H, E_lambda2, E_loglambda2){
  n <- length(E_L2)
  e_prior <- n*(E_loglambda2 - log(2) - 0.5*log(E_lambda2)) -
    sum(sqrt(E_lambda2*E_L2))
  entropy <- 0.5*n*log(2*pi*exp(1)) - 0.5*sum(log(H))
  return(c("e_prior" = e_prior, "entropy" = entropy))
}


#' Expected log-prior and entropy of a Gamma distribution
#'
#' @param r0,d0 prior shape and rate
#' @param r1,d1 variational shape and rate
#'
#' @return a vector with `e_prior` and `entropy`
#'
#' @keywords internal
#' @noRd
gamma_terms <- function(r0, d0, r1, d1){
  El <- digamma(r1) - log(d1)
  return(c("e_prior" = sum(r0*log(d0) - lgamma(r0) + (r0 - 1)*El - d0*r1/d1),
           "entropy" = sum(r1 - log(d1) + lgamma(r1) + (1 - r1)*digamma(r1))))
}


#' Squared rate of the Laplace priors of the off-diagonal elements
#'
#' The prior of the off-diagonal elements of the Cholesky factors is
#' `Laplace(0, c0)`, with `c0 = prior_var_offd_cs_cov` its scale (one value, or
#' one per cluster), so `lambda^2 = 1/c0^2` is fixed.
#'
#' @param params a list of required arguments
#'
#' @return a vector of length T0
#'
#' @keywords internal
#' @noRd
laplace_lambda2 <- function(params){
  return(rep_len(1/params$prior_var_offd_cs_cov^2, params$T0))
}


#' Kernel step of the cluster-specific Laplace Cholesky model
#'
#' Updates the means of the clusters and the posteriors of their
#' precisions given the allocation probabilities, with `E[1/tau]` from the
#' current posterior.
#'
#' @param X the data matrix
#' @param P allocation probability matrix (N x T0)
#' @param params a list of required arguments
#'
#' @return `params` updated
#'
#' @keywords internal
#' @noRd
laplace_kernel_step <- function(X, P, params){
  D <- ncol(X)
  T0 <- params$T0
  Mu0 <- c(params$prior_mean_eta)
  k0 <- params$scaling_cov_eta
  a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  B1 <- params$post_rate_d_cs_cov
  U1 <- params$post_offd_mean_cs_cov
  H1 <- params$post_offd_prec_cs_cov
  E_lambda2 <- laplace_lambda2(params)
  RP <- Rfast::colsums(P)
  SX <- t_prod(P, X)
  L1 <- matrix(0, T0, D)
  Q1 <- matrix(0, T0, D)
  S1 <- matrix(0, T0, D)
  lower <- lower.tri(diag(D))
  for (i in 1:T0){
    E_L2 <- laplace_E_L2(U1[,,i], H1[,,i], a1[i,], B1[i,])
    E <- matrix(0, D, D)
    E[lower] <- laplace_tau_moments(E_L2[lower], E_lambda2[i])$E_inv_tau
    L1[i,] <- (Mu0*k0 + SX[i,])/(k0 + RP[i])
    Xc <- sweep(X, 2, L1[i,])
    #samples with weights below 1e-12 are left out of the scatter matrix
    keep <- P[,i] > 1e-12
    Z <- rbind(Xc[keep, , drop = FALSE]*sqrt(P[keep, i]),
               sqrt(k0)*(L1[i,] - Mu0))
    kernel <- laplace_kernel_update(Z, RP[i], a0[i,], b0[i,], E)
    a1[i,] <- kernel$a1
    B1[i,] <- kernel$b1
    U1[,,i] <- kernel$U
    H1[,,i] <- kernel$H
    Q1[i,] <- 2*(kernel$b1 - rep_len(b0[i,], D)) - colSums(E*kernel$U^2)
    S1[i,] <- Rfast::colsums(Z^2)
  }
  params$post_shape_d_cs_cov <- a1
  params$post_rate_d_cs_cov <- B1
  params$post_offd_mean_cs_cov <- U1
  params$post_offd_prec_cs_cov <- H1
  params$post_mean_eta <- L1
  params$post_quad_cs_cov <- Q1
  params$post_scatter_diag_cs_cov <- S1
  params$.cache <- NULL
  return(params)
}


#' Off-diagonal elements of the Laplace Cholesky factors
#'
#' @param D,T0 dimensions
#'
#' @return a list with the positions `pos` of the strictly lower triangular
#' elements in a D x D x T0 array, their cluster `cl`, and the linear
#' indices `cc` and `cr` of (cluster, column) and (cluster, row) in a T0 x D
#' matrix
#'
#' @keywords internal
#' @noRd
laplace_index <- function(D, T0){
  pos <- which(rep(lower.tri(diag(D)), T0))
  row <- (pos - 1L) %% D + 1L
  col <- ((pos - 1L) %/% D) %% D + 1L
  cl <- (pos - 1L) %/% (D*D) + 1L
  return(list("pos" = pos, "cl" = cl, "cc" = cl + (col - 1L)*T0,
              "cr" = cl + (row - 1L)*T0, "D" = D, "T0" = T0))
}


#' Sums of off-diagonal values by cluster and column, or by cluster and row
#'
#' @param x values of the off-diagonal elements, in the order of `ix$pos`
#' @param ix output of [laplace_index()]
#' @param by `"col"` or `"row"`
#'
#' @return a T0 x D matrix
#'
#' @keywords internal
#' @noRd
laplace_group_sums <- function(x, ix, by = c("col", "row")){
  by <- match.arg(by)
  D <- ix$D
  T0 <- ix$T0
  A <- numeric(D*D*T0)
  A[ix$pos] <- x
  if (by == "col") {
    return(t(matrix(colSums(matrix(A, D)), D, T0)))
  }
  return(t(vapply(1:T0, FUN = function(i) {
    return(rowSums(matrix(A[(i - 1)*D*D + seq_len(D*D)], D)))
  }, FUN.VALUE = numeric(D))))
}


#' Variance step of the Laplace Cholesky model
#'
#' With the off-diagonal means fixed, updates `E[1/tau]`, the off-diagonal
#' precisions and the rates of the squared diagonal, each to its optimum
#' given the others.
#'
#' @param params a list of required arguments, after [laplace_kernel_step()]
#' @param ix output of [laplace_index()]
#'
#' @return `params` updated
#'
#' @keywords internal
#' @noRd
laplace_variance_step <- function(params,
                                  ix = laplace_index(params$D, params$T0)){
  D <- params$D
  T0 <- params$T0
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  lam <- laplace_lambda2(params)[ix$cl]
  U2 <- params$post_offd_mean_cs_cov[ix$pos]^2
  E_L2 <- (a1/params$post_rate_d_cs_cov)[ix$cc]*U2 +
    1/params$post_offd_prec_cs_cov[ix$pos]
  E <- sqrt(lam/E_L2)
  H <- params$post_scatter_diag_cs_cov[ix$cr] + E
  B1 <- b0 + 0.5*(params$post_quad_cs_cov + laplace_group_sums(E*U2, ix, "col"))
  params$post_offd_prec_cs_cov[ix$pos] <- H
  params$post_rate_d_cs_cov <- B1
  params$.cache <- NULL
  return(params)
}


#' Terms of the ELBO that change in the variance step
#'
#' @param params a list of required arguments, after [laplace_kernel_step()]
#' @param ix output of [laplace_index()]
#'
#' @return the sum of the terms of the ELBO that depend on the off-diagonal
#' precisions and on the rates of the squared diagonal
#'
#' @keywords internal
#' @noRd
laplace_variance_elbo <- function(params,
                                  ix = laplace_index(params$D, params$T0)){
  D <- params$D
  T0 <- params$T0
  RP <- Rfast::colsums(params$P)
  a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  B1 <- params$post_rate_d_cs_cov
  E_lambda2 <- laplace_lambda2(params)[ix$cl]
  E_loglambda2 <- log(E_lambda2)
  H <- params$post_offd_prec_cs_cov[ix$pos]
  E_L2 <- (a1/B1)[ix$cc]*params$post_offd_mean_cs_cov[ix$pos]^2 + 1/H
  v <- laplace_group_sums(1/H, ix, "row")
  out <- sum(0.5*RP*(digamma(a1) - log(B1))) -
    0.5*sum((a1/B1)*params$post_quad_cs_cov + v*params$post_scatter_diag_cs_cov) +
    sum(gamma_terms(a0, b0, a1, B1)) +
    sum(E_loglambda2 - log(2) - 0.5*log(E_lambda2) - sqrt(E_lambda2*E_L2)) +
    0.5*length(H)*log(2*pi*exp(1)) - 0.5*sum(log(H))
  return(out)
}


#' Expected log-likelihood of the samples under the Laplace Cholesky kernels
#'
#' @param X the data matrix
#' @param P allocation probability matrix (N x T0)
#' @param params a list of required arguments
#'
#' @return a N x T0 matrix
#'
#' @keywords internal
#' @noRd
laplace_loglik <- function(X, P, params, st = laplace_kernel_stats(X, params)){
  D <- ncol(X)
  RP <- Rfast::colsums(P)
  return(-0.5*st$quad + rep(-0.5*D*log(2*pi) + 0.5*st$logdet -
                              0.5*D/(params$scaling_cov_eta + RP),
                            each = nrow(X)))
}


#' Kernel quantities of the cluster-specific Laplace Cholesky model
#'
#' The expected precision of cluster `k` is `G_k G_k' + diag(v_k)` with
#' `G_k = B_k diag(sqrt(E[psi_k]))` lower triangular (`B_k` unit lower
#' triangular with the off-diagonal means) and `v_k` the row sums of the
#' variances of the off-diagonal elements, so the quadratic forms of the
#' samples need no D x D product.
#'
#' @param X the data matrix
#' @param params a list of required arguments
#'
#' @return a list with `model`, `quad` (N x T0), and by cluster `logdet`
#' (expected log-determinant), `dLd` (quadratic form of the mean around the
#' prior mean), and the prior and entropy terms `e_prior` and `entropy` of
#' the precision
#'
#' @keywords internal
#' @noRd
laplace_kernel_stats <- function(X, params){
  D <- params$D
  T0 <- params$T0
  Mu0 <- c(params$prior_mean_eta)
  a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  B1 <- params$post_rate_d_cs_cov
  L1 <- params$post_mean_eta
  E_lambda2 <- laplace_lambda2(params)
  lower <- lower.tri(diag(D))
  quad <- matrix(0, nrow(X), T0)
  logdet <- dLd <- e_prior <- entropy <- numeric(T0)
  for (i in 1:T0){
    U <- params$post_offd_mean_cs_cov[,,i]
    H <- params$post_offd_prec_cs_cov[,,i]
    E_psi <- a1[i,]/B1[i,]
    Bm <- U
    Bm[!lower] <- 0
    diag(Bm) <- 1
    Gi <- Bm*rep(sqrt(E_psi), each = D)
    inv_H <- matrix(0, D, D)
    inv_H[lower] <- 1/H[lower]
    v <- Rfast::rowsums(inv_H)
    d0 <- L1[i,] - Mu0
    quad[, i] <- quad_forms(X, L1[i, , drop = FALSE], Gi, matrix(v, 1))
    dLd[i] <- sum(crossprod(Gi, d0)^2) + sum(v*d0^2)
    logdet[i] <- sum(digamma(a1[i,]) - log(B1[i,]))
    E_L2 <- (U^2*rep(E_psi, each = D))[lower] + inv_H[lower]
    tg <- gamma_terms(a0[i,], b0[i,], a1[i,], B1[i,])
    to <- laplace_offdiag_terms(E_L2, H[lower], E_lambda2[i],
                                log(E_lambda2[i]))
    e_prior[i] <- tg[["e_prior"]] + to[["e_prior"]]
    entropy[i] <- tg[["entropy"]] + to[["entropy"]]
  }
  return(list("model" = "sparse", "quad" = quad,
              "logdet" = logdet, "dLd" = dLd, "e_prior" = e_prior,
              "entropy" = entropy))
}


#' Kernels of the Laplace Cholesky model for fixed allocations
#'
#' One kernel step, then variance steps with SQUAREM extrapolation of the
#' log-precisions and log-rates, until a cycle increases the ELBO by less than
#' `tol` in relative terms. An extrapolated state is kept only if it does not
#' decrease the ELBO.
#'
#' @param X the data matrix
#' @param P allocation probability matrix (N x T0)
#' @param params a list of required arguments
#' @param tol relative tolerance on the ELBO
#' @param max_cycles maximum number of SQUAREM cycles
#'
#' @return `params` updated, with the counters `laplace_kernel_steps` and
#' `laplace_variance_steps` incremented
#'
#' @keywords internal
#' @noRd
laplace_inner_update <- function(X, P, params, tol = 1e-6, max_cycles = 50){
  D <- ncol(X)
  T0 <- params$T0
  params$P <- P
  cur <- laplace_kernel_step(X, P, params)
  #the variance steps, the SQUAREM cycles and the stopping rule run in C++:
  #the same algorithm as laplace_variance_step() and laplace_variance_elbo()
  a0 <- chol_ng_expand(cur$prior_shape_d_cs_cov, T0, D)
  b0 <- chol_ng_expand(cur$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(cur$post_shape_d_cs_cov, T0, D)
  RP <- Rfast::colsums(P)
  lam <- laplace_lambda2(cur)
  n_off <- D*(D - 1)/2
  psi1 <- digamma(a1)
  elbo_const <- sum(0.5*RP*psi1) +
    sum(a0*log(b0) - lgamma(a0) + (a0 - 1)*psi1 + a1 + lgamma(a1) +
          (1 - a1)*psi1) +
    sum(n_off*(log(lam) - log(2) - 0.5*log(lam))) +
    0.5*n_off*T0*log(2*pi*exp(1))
  res <- laplace_variance_loop_cpp(cur$post_offd_mean_cs_cov,
                                   cur$post_offd_prec_cs_cov,
                                   cur$post_rate_d_cs_cov, a1, b0, a0,
                                   cur$post_quad_cs_cov,
                                   cur$post_scatter_diag_cs_cov, lam, RP,
                                   elbo_const, tol, max_cycles, vmx_threads())
  cur$post_offd_prec_cs_cov <- res$H
  cur$post_rate_d_cs_cov <- res$B1
  cur$.cache <- NULL
  cur$laplace_kernel_steps <- params$laplace_kernel_steps + 1
  cur$laplace_variance_steps <- params$laplace_variance_steps + res$steps
  return(cur)
}


#' Reorders the clusters of the Laplace Cholesky model
#'
#' @param params a list of required arguments
#' @param ord new order of the clusters
#'
#' @return `params` with its clusters reordered
#'
#' @keywords internal
#' @noRd
laplace_reorder <- function(params, ord){
  params$P <- params$P[, ord, drop = FALSE]
  params$log_prob_matrix <- params$log_prob_matrix[, ord, drop = FALSE]
  params$post_shape_d_cs_cov <- params$post_shape_d_cs_cov[ord, , drop = FALSE]
  params$post_rate_d_cs_cov <- params$post_rate_d_cs_cov[ord, , drop = FALSE]
  params$post_offd_mean_cs_cov <- params$post_offd_mean_cs_cov[, , ord, drop = FALSE]
  params$post_offd_prec_cs_cov <- params$post_offd_prec_cs_cov[, , ord, drop = FALSE]
  params$post_mean_eta <- params$post_mean_eta[ord, , drop = FALSE]
  if (!is.null(params$.cache)) {
    params$.cache <- reorder_kernel_stats(params$.cache, ord)
  }
  return(params)
}


#' One sequential sweep of the allocation update for the Laplace Cholesky
#' model
#'
#' The regressions and `E[1/tau]` are held fixed; the means, the posteriors
#' of the squared diagonal and the off-diagonal precisions are leave-one-out.
#'
#' @param X the data matrix
#' @param params a list of required arguments
#' @param order order in which the samples are visited
#'
#' @return the updated allocation probability matrix
#'
#' @keywords internal
#' @noRd
laplace_sequential_sweep <- function(X, params, order){
  D <- ncol(X)
  T0 <- params$T0
  ix <- laplace_index(D, T0)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  B1 <- chol_ng_expand(params$post_rate_d_cs_cov, T0, D)
  U <- params$post_offd_mean_cs_cov
  E_lambda2 <- laplace_lambda2(params)
  E_L2 <- (a1/B1)[ix$cc]*U[ix$pos]^2 + 1/params$post_offd_prec_cs_cov[ix$pos]
  E <- array(0, c(D, D, T0))
  E[ix$pos] <- sqrt(E_lambda2[ix$cl]/E_L2)
  am <- alpha_moments(params)
  P <- laplace_sequential_sweep_cpp(X, params$P, c(params$prior_mean_eta),
                                    chol_ng_expand(params$prior_shape_d_cs_cov, T0, D),
                                    chol_ng_expand(params$prior_rate_d_cs_cov, T0, D),
                                    U, E, params$scaling_cov_eta,
                                    am$mean, am$var, order - 1L,
                                    vmx_threads(), vmx_blas())
  P <- pmax(P, 1e-300)
  return(P/Rfast::rowsums(P))
}


#' One iteration of the Laplace Cholesky model with sequential allocation
#' updates
#'
#' @param X the data matrix
#' @param params a list of required arguments
#'
#' @return Updated parameters
#'
#' @keywords internal
#' @noRd
laplace_sequential_update <- function(X, params){
  P <- laplace_sequential_sweep(X, params, sample.int(nrow(X)))
  params <- laplace_inner_update(X, P, params, tol = params$laplace_tol)
  params$log_prob_matrix <- log(P)
  params <- laplace_reorder(params, order(Rfast::colsums(P), decreasing = TRUE))

  #update for concentration parameter alpha, unless it is fixed
  if (!isTRUE(params$fixed_alpha)) {
    alpha_post <- update_alpha(params$P, nrow(X), params$prior_shape_alpha,
                               params$prior_rate_alpha)
    params$post_shape_alpha <- alpha_post[["post_shape_alpha"]]
    params$post_rate_alpha <- alpha_post[["post_rate_alpha"]]
  }
  return(params)
}


#' ELBO terms of the cluster-specific model with Laplace Cholesky precisions
#'
#' @param X the data matrix
#' @param inverts a list of inverses
#' @param params a list of required arguments
#'
#' @return a vector with `e_mean_cov`, `e_data` and `me_var`
#'
#' @keywords internal
#' @noRd
elbo_cs_laplace <- function(X, inverts, params){
  D <- params$D
  P <- params$P
  RP <- Rfast::colsums(P)
  k0 <- params$scaling_cov_eta
  st <- kernel_cache(params, "sparse", X)
  if (is.null(st)) {
    st <- laplace_kernel_stats(X, params)
  }
  kr <- k0 + RP

  e3 <- sum(RP*(-0.5*D*log(2*pi) + 0.5*st$logdet - 0.5*D/kr)) -
    0.5*sum(P*st$quad)
  e2 <- sum(-0.5*D*log(2*pi) + 0.5*D*log(k0) + 0.5*st$logdet -
              0.5*k0*(st$dLd + D/kr) + st$e_prior)
  e4 <- sum(0.5*D*log(2*pi*exp(1)) - 0.5*D*log(kr) - 0.5*st$logdet +
              st$entropy)

  return(c("e_mean_cov" = e2, "e_data" = e3, "me_var" = e4))
}
