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
#' @param lambda if `FALSE`, the expected precision is not formed, see
#' [chol_ng_moments()]
#' @param M `NULL`, or `S + I/c0` when it is already formed (`S` is then not
#' used)
#'
#' @return a list with `a1`, `b1`, `M` and the `moments` of the posterior
#'
#' @keywords internal
#' @noRd
chol_ng_update <- function(S, R, a0, b0, c0, mu0 = NULL, lambda = TRUE,
                           M = NULL){
  if (is.null(M)) {
    M <- S
    diag(M) <- diag(M) + 1/c0
  }
  D <- nrow(M)
  a1 <- rep_len(a0 + 0.5*R, D)
  if (is.null(mu0)) {
    fac <- chol_ng_factor(M)
    b1 <- rep_len(b0, D) + 0.5*(fac$r2[D:1] - 1/c0)
    mo <- chol_ng_moments(M, a1, b1, fac, lambda = lambda)
  } else {
    cols <- chol_ng_columns(M, mu0, c0)
    b1 <- rep_len(b0, D) + 0.5*(cols$schur - 1/c0)
    mo <- chol_ng_moments(M, a1, b1, mu0 = mu0, c0 = c0, cols = cols,
                          lambda = lambda)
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
#' All columns at once from one Cholesky factor of `M` in reverse order (see
#' [chol_ng_factor()]): the trailing blocks of `M` are its leading blocks, and
#' the inverse of the leading block of size `p` is `sum_{e <= p} t_e t_e' / r_e^2`
#' with `t_e` the rows of `Tr`. The cost is O(D^3) instead of O(D^4).
#'
#' @param M scale matrix (D x D), see [chol_ng_update()]
#' @param mu0 D x D matrix of prior means, see [chol_ng_mean()]
#' @param c0 prior variance of the off-diagonal elements
#' @param fac output of [chol_ng_factor()]
#'
#' @return a list with, by column, `schur`, `p`, `logdet_A`, `tr_Ainv`,
#' `beta2`, `dev2` (squared distance of the mean to `mu0`), the means `B`
#' (D x D, column `d` holds the mean of `L[(d + 1):D, d] / L[d, d]` below the
#' diagonal) and `fac`
#'
#' @keywords internal
#' @noRd
chol_ng_columns <- function(M, mu0, c0, fac = chol_ng_factor(M)){
  D <- nrow(M)
  rev <- D:1
  r2 <- fac$r2
  Tr <- t(fac$TrT)
  lower <- lower.tri(M)
  #means for mu0 = 0: minus the regression coefficients, rows of Tr
  B <- t(Tr)[rev, rev]
  diag(B) <- 0
  #plus A^{-1} mu0 / c0, for all columns at once in reverse order
  Mu_r <- mu0[rev, rev]
  C <- Tr %*% Mu_r
  C[lower.tri(C, diag = TRUE)] <- 0
  B <- B + (crossprod(Tr, C/r2))[rev, rev]/c0
  B[!lower] <- 0
  Mm <- M
  Mm[!lower] <- 0
  Mm <- Mm - mu0/c0
  t2 <- Rfast::rowsums(Tr^2)
  return(list("schur" = diag(M) + Rfast::colsums(mu0^2)/c0 +
                Rfast::colsums(Mm*B),
              "p" = D - seq_len(D),
              "logdet_A" = c(0, cumsum(log(r2)))[seq_len(D)][rev],
              "tr_Ainv" = c(0, cumsum(t2/r2))[seq_len(D)][rev],
              "beta2" = Rfast::colsums(B^2),
              "dev2" = Rfast::colsums((B - mu0)^2),
              "B" = B, "fac" = fac))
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
#' @return a list with `r2` and `TrT`, the transpose of `Tr`
#'
#' @keywords internal
#' @noRd
chol_ng_factor <- function(M){
  #in C++: the Cholesky factor of M[D:1, D:1] by LAPACK (as chol()) and
  #t(Tr) = R^{-1} diag(diag(R)) from the triangular inverse, the same matrix
  #as backsolve(R, diag(diag(R), D)) at a third of the cost
  f <- chol_ng_factor_cpp(M, vmx_blas(), vmx_threads())
  return(list("r2" = f$r2, "TrT" = f$TrT))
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
#' @param lambda if `FALSE`, `E_Lambda` is not formed (it is `NULL`)
#'
#' @return a list with the expected precision `E_Lambda`, lower triangular
#' `factor` and `factor2` (`NULL` without prior means) such that
#' `E_Lambda = factor factor' + factor2 factor2'`, the expected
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
                            cols = chol_ng_columns(M, mu0, c0, fac),
                            lambda = TRUE){
  D <- nrow(M)
  if (!is.null(mu0)) {
    #nonzero prior means: E[L L'] = V diag(E_psi) V' plus the covariances of
    #the off-diagonal ratios, sum_d A_d^{-1} = sum_e (D - e) t_e t_e' / r_e^2
    #in reverse order, which does not depend on the means
    E_psi <- a1/b1
    V <- cols$B
    diag(V) <- 1
    rv <- D:1
    G <- V*rep(sqrt(E_psi), each = D)
    G2 <- chol_ng_lower_cpp(cols$fac$TrT, (D - seq_len(D))/cols$fac$r2)$G
    E_Lambda <- if (lambda) lower_tcrossprod(G) + lower_tcrossprod(G2) else NULL
    return(list("E_Lambda" = E_Lambda, "factor" = G, "factor2" = G2,
                "E_logdet" = sum(digamma(a1) - log(b1)),
                "schur" = cols$schur, "p" = cols$p,
                "logdet_A" = cols$logdet_A, "tr_Ainv" = cols$tr_Ainv,
                "beta2" = cols$beta2, "dev2" = cols$dev2))
  }
  rev <- D:1
  r2 <- fac$r2
  E_psi <- a1[rev]/b1[rev]
  w <- E_psi + (D - seq_len(D))/r2
  #E_Lambda = G G' with G = t(sqrt(w)*Tr)[rev, rev] lower triangular, and
  #t2 = rowSums(Tr^2)
  lf <- chol_ng_lower_cpp(fac$TrT, w)
  G <- lf$G
  t2 <- lf$t2
  E_Lambda <- if (lambda) lower_tcrossprod(G) else NULL
  out <- list("E_Lambda" = E_Lambda, "factor" = G, "factor2" = NULL,
              "E_logdet" = sum(digamma(a1) - log(b1)),
              "schur" = r2[rev],
              "p" = (seq_len(D) - 1)[rev],
              "logdet_A" = c(0, cumsum(log(r2)))[seq_len(D)][rev],
              "tr_Ainv" = c(0, cumsum(t2/r2))[seq_len(D)][rev],
              "beta2" = (t2 - 1)[rev],
              "dev2" = (t2 - 1)[rev])
  return(out)
}


#' Moments of the Cholesky Normal-Gamma distribution of a cluster with few
#' samples
#'
#' The quantities of [chol_ng_moments()] (prior means 0, `E_Lambda` not
#' formed) from the output of `chol_ng_lowrank_cpp()`: the factor is not
#' formed, the quadratic forms are computed by `chol_ng_lowrank_quad_cpp()`
#' from `lowrank`.
#'
#' @param a1,b1 shapes and rates of the squared diagonal of `L`
#' @param lr output of `chol_ng_lowrank_cpp()`
#'
#' @return a list as [chol_ng_moments()], with `factor` `NULL` and
#' `lowrank` (`Z`, `g` and the weights `w` of the quadratic forms)
#'
#' @keywords internal
#' @noRd
chol_ng_moments_lowrank <- function(a1, b1, lr){
  D <- length(a1)
  rev <- D:1
  r2 <- lr$r2
  t2 <- lr$t2
  E_psi <- a1[rev]/b1[rev]
  w <- E_psi + (D - seq_len(D))/r2
  return(list("E_Lambda" = NULL, "factor" = NULL, "factor2" = NULL,
              "lowrank" = list("Z" = lr$Z, "g" = lr$g, "w" = w),
              "E_logdet" = sum(digamma(a1) - log(b1)),
              "schur" = r2[rev],
              "p" = (seq_len(D) - 1)[rev],
              "logdet_A" = c(0, cumsum(log(r2)))[seq_len(D)][rev],
              "tr_Ainv" = c(0, cumsum(t2/r2))[seq_len(D)][rev],
              "beta2" = (t2 - 1)[rev],
              "dev2" = (t2 - 1)[rev]))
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
  D <- length(mo$p)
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
  P <- params$P
  RP <- Rfast::colsums(P)
  k0 <- params$scaling_cov_eta
  st <- kernel_cache(params, "off-diagonal normal", X)
  if (is.null(st)) {
    st <- offd_kernel_stats(X, params)
  }
  kr <- k0 + RP

  e3 <- sum(RP*(-0.5*D*log(2*pi) + 0.5*st$logdet - 0.5*D/kr)) -
    0.5*sum(P*st$quad)
  e2 <- sum(-0.5*D*log(2*pi) + 0.5*D*log(k0) + 0.5*st$logdet -
              0.5*k0*(st$dLd + D/kr) + st$e_prior)
  e4 <- sum(0.5*D*log(2*pi*exp(1)) - 0.5*D*log(kr) - 0.5*st$logdet +
              st$entropy)

  return(c("e_mean_cov"=e2, "e_data"=e3, "me_var"=e4))
}


#' Kernel quantities of the cluster-specific Cholesky Normal-Gamma model
#'
#' From the current posteriors of the cluster precisions and means: the
#' quadratic forms of the samples, the expected log-determinants, the
#' quadratic forms of the means around the prior mean, and the prior and
#' entropy terms of the precisions.
#'
#' @param X the data matrix
#' @param params a list of required arguments
#' @param moments `NULL`, or a list of the moments of each cluster when they
#' are already computed
#'
#' @return a list with `model`, `quad` (N x T0), `logdet`, `dLd`, `e_prior`
#' and `entropy` (length T0), and `lowrank` (a list of length T0: the factors
#' of the clusters computed by [chol_ng_moments_lowrank()], `NULL` for the
#' others)
#'
#' @keywords internal
#' @noRd
offd_kernel_stats <- function(X, params, moments = NULL){
  D <- params$D
  T0 <- params$T0
  mu0 <- params$prior_mean_offd_cs_cov
  st <- offd_stats_init(nrow(X), T0)
  for (i in 1:T0){
    mo <- if (is.null(moments)) {
      chol_ng_moments(params$post_scale_offd_cs_cov[,,i],
                      chol_ng_expand(params$post_shape_d_cs_cov, T0, D)[i,],
                      params$post_rate_d_cs_cov[i,], mu0 = mu0,
                      c0 = params$prior_var_offd_cs_cov, lambda = FALSE)
    } else moments[[i]]
    st <- offd_stats_add(st, i, mo, params, X)
  }
  return(st)
}


#' Kernel quantities of the Cholesky Normal-Gamma model, one cluster at a time
#'
#' `offd_stats_init()` allocates them and `offd_stats_add()` fills cluster `i`
#' from its moments, which can then be dropped: the quadratic forms of the
#' samples are computed at once, so no D x D x T0 array of factors is kept.
#'
#' @param N,T0 dimensions
#' @param st the quantities
#' @param i cluster
#' @param mo moments of cluster `i`, see [chol_ng_moments()]
#' @param params a list of required arguments
#' @param X the data matrix
#'
#' @keywords internal
#' @noRd
offd_stats_init <- function(N, T0){
  return(list("model" = "off-diagonal normal", "quad" = matrix(0, N, T0),
              "logdet" = numeric(T0), "dLd" = numeric(T0),
              "e_prior" = numeric(T0), "entropy" = numeric(T0),
              "lowrank" = vector("list", T0)))
}

#' @rdname offd_stats_init
#' @noRd
offd_stats_add <- function(st, i, mo, params, X){
  D <- params$D
  T0 <- params$T0
  a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)[i,]
  b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)[i,]
  a1 <- chol_ng_expand(params$post_shape_d_cs_cov, T0, D)[i,]
  B1 <- params$post_rate_d_cs_cov[i,]
  c0 <- params$prior_var_offd_cs_cov
  te <- chol_ng_terms(a0, b0, c0, a1, B1, NULL, mo)
  m <- params$post_mean_eta[i, , drop = FALSE]
  d0 <- c(m) - c(params$prior_mean_eta)
  if (!is.null(mo$lowrank)) {
    lq <- chol_ng_lowrank_quad_cpp(X, c(m), c(params$prior_mean_eta),
                                   mo$lowrank$Z, mo$lowrank$g, mo$lowrank$w,
                                   c0, vmx_threads())
    st$dLd[i] <- lq$dLd
    q <- lq$quad
    st$lowrank[i] <- list(mo$lowrank)
  } else {
    st$dLd[i] <- sum(crossprod(mo$factor, d0)^2)
    q <- quad_forms(X, m, mo$factor)
    if (!is.null(mo$factor2)) {
      st$dLd[i] <- st$dLd[i] + sum(crossprod(mo$factor2, d0)^2)
      q <- q + quad_forms(X, m, mo$factor2)
    }
  }
  st$quad[, i] <- q
  st$logdet[i] <- mo$E_logdet
  st$e_prior[i] <- te[["e_prior"]]
  st$entropy[i] <- te[["entropy"]]
  return(st)
}


#' Reorders the clusters in the kernel quantities of [offd_kernel_stats()]
#'
#' @param st output of [offd_kernel_stats()]
#' @param ord new order of the clusters
#'
#' @return `st` reordered
#'
#' @keywords internal
#' @noRd
reorder_kernel_stats <- function(st, ord){
  for (f in names(st)) {
    x <- st[[f]]
    if (is.matrix(x)) {
      st[[f]] <- x[, ord, drop = FALSE]
    } else if ((is.numeric(x) || is.list(x)) && length(x) == length(ord)) {
      st[[f]] <- x[ord]
    }
  }
  return(st)
}
