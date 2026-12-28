#' Posterior of a precision matrix with Cholesky Normal-Gamma prior
#'
#' Precision `Lambda = L L'`, with `L` lower triangular, `L[d, d]^2 ~
#' Gamma(a0[d], b0[d])` and `L[j, d] ~ N(0, c0)` for `j > d`, all independent.
#' Given the scatter matrix `S` of `R` weighted observations, the posterior
#' of `L[d, d]^2` is `Gamma(a1[d], b1[d])` and, given `L[d, d]`, the column
#' `L[(d + 1):D, d] / L[d, d]` is Normal with precision `L[d, d]^2` times the
#' trailing block of `M = S + I / c0` after `d`.
#'
#' @param S scatter matrix (D x D)
#' @param R number of observations
#' @param a0,b0 prior shapes and rates of the diagonal (length 1 or D)
#' @param c0 prior variance of the off-diagonal elements
#'
#' @return a list with `a1`, `b1`, `M` and the `moments` of the posterior
#'
#' @keywords internal
#' @noRd
chol_ng_update <- function(S, R, a0, b0, c0){
  D <- nrow(S)
  M <- S
  diag(M) <- diag(M) + 1/c0
  fac <- chol_ng_factor(M)
  a1 <- rep_len(a0 + 0.5*R, D)
  b1 <- rep_len(b0, D) + 0.5*(fac$r2[D:1] - 1/c0)
  return(list("a1" = a1, "b1" = b1, "M" = M,
              "moments" = chol_ng_moments(M, a1, b1, fac)))
}


#' Cholesky factor of a scale matrix in reverse order
#'
#' In reverse order, the trailing blocks of `M` are leading blocks: with
#' `M[D:1, D:1] = R'R`, `Tr = diag(r) R'^{-1}` is unit lower triangular and
#' its row `e` holds minus the regression coefficients of variable `e` on
#' `1:(e - 1)`, with residual variance `r[e]^2`.
#'
#' @param M scale matrix (D x D)
#'
#' @return a list with `r2` and `Tr`
#'
#' @keywords internal
#' @noRd
chol_ng_factor <- function(M){
  D <- nrow(M)
  Rc <- chol(M[D:1, D:1])
  return(list("r2" = diag(Rc)^2,
              "Tr" = t(backsolve(Rc, diag(diag(Rc), D)))))
}


#' Moments of the Cholesky Normal-Gamma distribution
#'
#' @param M scale matrix (D x D), see [chol_ng_update()]
#' @param a1,b1 shapes and rates of the squared diagonal of `L`
#' @param fac output of [chol_ng_factor()]
#'
#' @return a list with the expected precision `E_Lambda`, the expected
#' log-determinant `E_logdet` and, by column `d` of `L`: `schur` (Schur
#' complement of the trailing block in `M`), `p` (number of off-diagonal
#' elements), `logdet_A` (log-determinant of the trailing block), `tr_Ainv`
#' (trace of its inverse) and `beta2` (squared norm of the mean of
#' `L[(d + 1):D, d] / L[d, d]`)
#'
#' @keywords internal
#' @noRd
chol_ng_moments <- function(M, a1, b1, fac = chol_ng_factor(M)){
  D <- nrow(M)
  rev <- D:1
  r2 <- fac$r2
  Tr <- fac$Tr
  t2 <- Rfast::rowsums(Tr^2)
  E_psi <- a1[rev]/b1[rev]
  w <- E_psi + (D - seq_len(D))/r2
  E_Lambda <- crossprod(sqrt(w)*Tr)[rev, rev]
  out <- list("E_Lambda" = E_Lambda,
              "E_logdet" = sum(digamma(a1) - log(b1)),
              "schur" = r2[rev],
              "p" = (seq_len(D) - 1)[rev],
              "logdet_A" = c(0, cumsum(log(r2)))[seq_len(D)][rev],
              "tr_Ainv" = c(0, cumsum(t2/r2))[seq_len(D)][rev],
              "beta2" = (t2 - 1)[rev])
  return(out)
}


#' Prior and entropy terms of the Cholesky Normal-Gamma distribution
#'
#' Expectations under `q`, with the off-diagonal elements parameterized as
#' `L[j, d] / L[d, d]`.
#'
#' @param a0,b0,c0 prior parameters, see [chol_ng_update()]
#' @param a1,b1,M variational parameters
#' @param mo output of [chol_ng_moments()] for `a1`, `b1` and `M`
#'
#' @return a vector with `e_prior` (expected log-prior) and `entropy`
#'
#' @keywords internal
#' @noRd
chol_ng_terms <- function(a0, b0, c0, a1, b1, M,
                          mo = chol_ng_moments(M, a1, b1)){
  D <- nrow(M)
  a0 <- rep_len(a0, D)
  b0 <- rep_len(b0, D)
  El <- digamma(a1) - log(b1)
  E_psi <- a1/b1
  e_prior <- sum(a0*log(b0) - lgamma(a0) + (a0 - 1)*El - b0*E_psi) +
    sum(-0.5*mo$p*log(2*pi*c0) + 0.5*mo$p*El -
          (E_psi*mo$beta2 + mo$tr_Ainv)/(2*c0))
  entropy <- sum(a1 - log(b1) + lgamma(a1) + (1 - a1)*digamma(a1)) +
    sum(0.5*mo$p*log(2*pi*exp(1)) - 0.5*mo$p*El - 0.5*mo$logdet_A)
  return(c("e_prior" = e_prior, "entropy" = entropy))
}


#' Prior parameters of the Cholesky Normal-Gamma kernels as a T0 x D matrix
#'
#' @param x a scalar, a vector of length T0 (one value per cluster) or a
#' T0 x D matrix
#' @param T0,D dimensions
#'
#' @return a T0 x D matrix
#'
#' @keywords internal
#' @noRd
chol_ng_expand <- function(x, T0, D){
  if (length(x) == T0*D) {
    return(matrix(x, T0, D))
  }
  if (length(x) == 1 || length(x) == T0) {
    return(matrix(c(x), T0, D))
  }
  stop("prior parameters must be scalars, vectors with one value per ",
       "cluster or T0 x D matrices")
}


#' ELBO terms of the cluster-specific model with Cholesky Normal-Gamma
#' precisions
#'
#' @param X the data matrix
#' @param inverts a list of inverses
#' @param params a list of required arguments
#'
#' @return a vector with `e_mean_cov`, `e_data` and `me_var`
#'
#' @keywords internal
#' @noRd
elbo_cs_offd_normal <- function(X, inverts, params){
  D <- params$D
  T0 <- params$T0
  Mu0 <- c(params$prior_mean_eta)
  P <- params$P
  RP <- Rfast::colsums(P)
  k0 <- params$scaling_cov_eta
  c0 <- params$prior_var_offd_cs_cov
  a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)
  B1 <- params$post_rate_d_cs_cov
  M1 <- params$post_scale_offd_cs_cov
  L1 <- params$post_mean_eta

  e2 <- 0
  e3 <- 0
  e4 <- 0
  for (i in 1:T0){
    kr <- k0 + RP[i]
    mo <- chol_ng_moments(M1[,,i], a1[i,], B1[i,])
    te <- chol_ng_terms(a0[i,], b0[i,], c0, a1[i,], B1[i,], M1[,,i], mo)
    Xc <- sweep(X, 2, L1[i,])
    d0 <- L1[i,] - Mu0
    quad <- Rfast::rowsums((Xc %*% mo$E_Lambda)*Xc)
    e3 <- e3 + sum(P[,i]*(-0.5*D*log(2*pi) + 0.5*mo$E_logdet - 0.5*quad -
                            0.5*D/kr))
    e2 <- e2 - 0.5*D*log(2*pi) + 0.5*D*log(k0) + 0.5*mo$E_logdet -
      0.5*k0*(sum(d0*(mo$E_Lambda %*% d0)) + D/kr) + te[["e_prior"]]
    e4 <- e4 + 0.5*D*log(2*pi*exp(1)) - 0.5*D*log(kr) - 0.5*mo$E_logdet +
      te[["entropy"]]
  }

  return(c("e_mean_cov"=e2, "e_data"=e3, "me_var"=e4))
}
