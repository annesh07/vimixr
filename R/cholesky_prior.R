#' Posterior of a precision matrix with Cholesky Normal-Gamma prior
#'
#' Precision `Lambda = L L'`, with `L` lower triangular, `L[d, d]^2 ~
#' Gamma(a0[d], b0[d])` and, given `L[d, d]`, `L[j, d] ~ N(L[d, d] mu0[j, d],
#' c0)` for `j > d`, all independent: the ratios `L[j, d] / L[d, d]` have
#' prior mean `mu0[j, d]` (0 when `mu0` is `NULL`). Given the scatter matrix
#' `S` of `R` weighted observations, the posterior of `L[d, d]^2` is
#' `Gamma(a1[d], b1[d])` and, given `L[d, d]`, the column
#' `L[(d + 1):D, d] / L[d, d]` is Normal with precision `L[d, d]^2` times the
#' trailing block of `M = S + I / c0` after `d`.
#'
#' @param S scatter matrix (D x D)
#' @param R number of observations
#' @param a0,b0 prior shapes and rates of the diagonal (length 1 or D)
#' @param c0 prior variance of the off-diagonal elements
#' @param mu0 `NULL` or a D x D matrix whose strictly lower triangle holds
#' the prior means of `L[j, d] / L[d, d]`, see [chol_ng_mean()]
#'
#' @return a list with `a1`, `b1`, `M` and the `moments` of the posterior
#'
#' @keywords internal
#' @noRd
chol_ng_update <- function(S, R, a0, b0, c0, mu0 = NULL){
  D <- nrow(S)
  M <- S
  diag(M) <- diag(M) + 1/c0
  a1 <- rep_len(a0 + 0.5*R, D)
  if (is.null(mu0)) {
    fac <- chol_ng_factor(M)
    b1 <- rep_len(b0, D) + 0.5*(fac$r2[D:1] - 1/c0)
    mo <- chol_ng_moments(M, a1, b1, fac)
  } else {
    cols <- chol_ng_columns(M, mu0, c0)
    b1 <- rep_len(b0, D) + 0.5*(cols$schur - 1/c0)
    mo <- chol_ng_moments(M, a1, b1, mu0 = mu0, c0 = c0, cols = cols)
  }
  return(list("a1" = a1, "b1" = b1, "M" = M, "moments" = mo))
}


#' Prior means of the off-diagonal ratios of the Cholesky factor
#'
#' @param mu0 `NULL`, a scalar (the same mean for all), a vector of length
#' `D(D - 1)/2` (the strictly lower triangle, column by column) or a D x D
#' matrix (its strictly lower triangle is used)
#' @param D dimension
#'
#' @return `NULL` when all the means are 0, otherwise a D x D matrix with the
#' means in its strictly lower triangle and 0 elsewhere
#'
#' @keywords internal
#' @noRd
chol_ng_mean <- function(mu0, D){
  if (is.null(mu0) || D < 2 || all(mu0 == 0)) {
    return(NULL)
  }
  B <- matrix(0, D, D)
  if (is.matrix(mu0) && all(dim(mu0) == c(D, D))) {
    B[lower.tri(B)] <- mu0[lower.tri(mu0)]
  } else if (length(mu0) == 1 || length(mu0) == D*(D - 1)/2) {
    B[lower.tri(B)] <- c(mu0)
  } else {
    stop("the prior mean of the off-diagonal elements must be a scalar, a ",
         "vector of length D(D - 1)/2 or a D x D matrix")
  }
  return(B)
}


#' Column-by-column quantities of the Cholesky Normal-Gamma posterior
#'
#' For column `d`, with `A` the trailing block of `M` after `d` and
#' `m = M[(d + 1):D, d] - mu0[(d + 1):D, d] / c0`: the mean of
#' `L[(d + 1):D, d] / L[d, d]` is `-A^{-1} m` and `schur` is
#' `M[d, d] + |mu0[, d]|^2 / c0 - m' A^{-1} m`.
#'
#' @param M scale matrix (D x D), see [chol_ng_update()]
#' @param mu0 D x D matrix of prior means, see [chol_ng_mean()]
#' @param c0 prior variance of the off-diagonal elements
#'
#' @return a list with, by column, `schur`, `p`, `logdet_A`, `tr_Ainv`,
#' `beta2`, `dev2` (squared distance of the mean to `mu0`), `beta` (means)
#' and `Ainv` (inverses of the trailing blocks)
#'
#' @keywords internal
#' @noRd
chol_ng_columns <- function(M, mu0, c0){
  D <- nrow(M)
  out <- list("schur" = diag(M), "p" = D - seq_len(D),
              "logdet_A" = numeric(D), "tr_Ainv" = numeric(D),
              "beta2" = numeric(D), "dev2" = numeric(D),
              "beta" = vector("list", D), "Ainv" = vector("list", D))
  for (d in seq_len(D - 1)) {
    idx <- (d + 1):D
    U <- chol(M[idx, idx, drop = FALSE])
    Ainv <- chol2inv(U)
    m <- M[idx, d] - mu0[idx, d]/c0
    beta <- -c(Ainv %*% m)
    out$schur[d] <- M[d, d] + sum(mu0[idx, d]^2)/c0 + sum(m*beta)
    out$logdet_A[d] <- 2*sum(log(diag(U)))
    out$tr_Ainv[d] <- sum(diag(Ainv))
    out$beta2[d] <- sum(beta^2)
    out$dev2[d] <- sum((beta - mu0[idx, d])^2)
    out$beta[[d]] <- beta
    out$Ainv[[d]] <- Ainv
  }
  return(out)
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
#' @param mu0 `NULL` (prior means 0) or a D x D matrix of prior means of the
#' off-diagonal ratios, see [chol_ng_mean()]
#' @param c0 prior variance of the off-diagonal elements, needed with `mu0`
#' @param cols output of [chol_ng_columns()], used with `mu0`
#'
#' @return a list with the expected precision `E_Lambda`, the expected
#' log-determinant `E_logdet` and, by column `d` of `L`: `schur` (Schur
#' complement of the trailing block in `M`), `p` (number of off-diagonal
#' elements), `logdet_A` (log-determinant of the trailing block), `tr_Ainv`
#' (trace of its inverse) and `beta2` (squared norm of the mean of
#' `L[(d + 1):D, d] / L[d, d]`) and `dev2` (squared distance of that mean to
#' its prior mean)
#'
#' @keywords internal
#' @noRd
chol_ng_moments <- function(M, a1, b1, fac = chol_ng_factor(M),
                            mu0 = NULL, c0 = NULL,
                            cols = chol_ng_columns(M, mu0, c0)){
  D <- nrow(M)
  if (!is.null(mu0)) {
    #nonzero prior means: column by column
    E_psi <- a1/b1
    E_Lambda <- matrix(0, D, D)
    for (d in seq_len(D)) {
      v <- numeric(D)
      v[d] <- 1
      if (d < D) {
        idx <- (d + 1):D
        v[idx] <- cols$beta[[d]]
        E_Lambda[idx, idx] <- E_Lambda[idx, idx] + cols$Ainv[[d]]
      }
      E_Lambda <- E_Lambda + E_psi[d]*tcrossprod(v)
    }
    return(list("E_Lambda" = E_Lambda,
                "E_logdet" = sum(digamma(a1) - log(b1)),
                "schur" = cols$schur, "p" = cols$p,
                "logdet_A" = cols$logdet_A, "tr_Ainv" = cols$tr_Ainv,
                "beta2" = cols$beta2, "dev2" = cols$dev2))
  }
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
              "beta2" = (t2 - 1)[rev],
              "dev2" = (t2 - 1)[rev])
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
#' @param mu0 `NULL` or the D x D matrix of prior means, see [chol_ng_mean()]
#'
#' @return a vector with `e_prior` (expected log-prior) and `entropy`
#'
#' @keywords internal
#' @noRd
chol_ng_terms <- function(a0, b0, c0, a1, b1, M,
                          mo = chol_ng_moments(M, a1, b1, mu0 = mu0, c0 = c0),
                          mu0 = NULL){
  D <- nrow(M)
  a0 <- rep_len(a0, D)
  b0 <- rep_len(b0, D)
  El <- digamma(a1) - log(b1)
  E_psi <- a1/b1
  e_prior <- sum(a0*log(b0) - lgamma(a0) + (a0 - 1)*El - b0*E_psi) +
    sum(-0.5*mo$p*log(2*pi*c0) + 0.5*mo$p*El -
          (E_psi*mo$dev2 + mo$tr_Ainv)/(2*c0))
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
  mu0 <- params$prior_mean_offd_cs_cov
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
    mo <- chol_ng_moments(M1[,,i], a1[i,], B1[i,], mu0 = mu0, c0 = c0)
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
