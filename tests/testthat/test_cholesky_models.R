sim_chol <- function(seed, D = 3) {
  set.seed(seed)
  Q <- diag(D)
  Q[cbind(1:(D - 1), 2:D)] <- Q[cbind(2:D, 1:(D - 1))] <- -0.4
  Z <- matrix(stats::rnorm(60*D), 60) %*% solve(chol(Q))
  X <- rbind(Z[1:30, ], Z[31:60, ] + 3)
  logP <- generate_log_prob(nrow(X), 4, 2)
  params <- list("N" = nrow(X), "D" = D, "T0" = 4,
                 "prior_mean_eta" = matrix(colMeans(X), 1, D),
                 "prior_shape_alpha" = 1, "prior_rate_alpha" = 1,
                 "post_shape_alpha" = 1, "post_rate_alpha" = 1,
                 "post_mean_eta" = matrix(0.001, 4, D),
                 "log_prob_matrix" = logP, "P" = exp(logP))
  return(list("X" = X, "params" = params))
}

# log marginal likelihood of R weighted observations with scatter S under
# the Cholesky Normal-Gamma prior, one column of L at a time
chol_ng_log_ml <- function(S, R, a0, b0, c0) {
  D <- nrow(S)
  return(sum(vapply(seq_len(D), FUN = function(d) {
    p <- D - d
    b1 <- b0[d] + 0.5*S[d, d]
    ldA <- 0
    if (p > 0) {
      idx <- (d + 1):D
      A <- S[idx, idx, drop = FALSE] + diag(1/c0, p)
      b1 <- b1 - 0.5*sum(S[idx, d]*solve(A, S[idx, d]))
      ldA <- determinant(A)$modulus[1]
    }
    a1 <- a0[d] + 0.5*R
    return(lgamma(a1) - lgamma(a0[d]) + a0[d]*log(b0[d]) - a1*log(b1) -
             0.5*p*log(c0) - 0.5*ldA - 0.5*R*log(2*pi))
  }, FUN.VALUE = numeric(1))))
}

test_that("the moments of the Cholesky Normal-Gamma distribution match Monte Carlo", {
  set.seed(1)
  D <- 4
  S <- crossprod(matrix(stats::rnorm(30*D), 30) %*% chol(matrix(0.5, D, D) + diag(0.5, D)))
  a0 <- c(1.5, 2, 2.5, 3)
  b0 <- c(1, 2, 0.5, 1)
  up <- vimixr:::chol_ng_update(S, 30, a0, b0, 0.7)
  M <- up$M
  E_L <- matrix(0, D, D)
  n_draws <- 20000
  for (b in seq_len(n_draws)) {
    L <- diag(sqrt(stats::rgamma(D, up$a1, up$b1)))
    for (d in seq_len(D - 1)) {
      idx <- (d + 1):D
      A <- M[idx, idx, drop = FALSE]
      u <- -solve(A, M[idx, d]) +
        backsolve(chol(L[d, d]^2*A), stats::rnorm(D - d))
      L[idx, d] <- u*L[d, d]
    }
    E_L <- E_L + tcrossprod(L)/n_draws
  }
  expect_lt(max(abs(E_L - up$moments$E_Lambda))/max(abs(E_L)), 0.01)
})

test_that("the Cholesky Normal-Gamma ELBO at its optimum is the log marginal likelihood", {
  set.seed(2)
  D <- 4
  S <- crossprod(matrix(stats::rnorm(25*D), 25))
  a0 <- c(1.5, 2, 2.5, 3)
  b0 <- c(1, 2, 0.5, 1)
  up <- vimixr:::chol_ng_update(S, 25, a0, b0, 0.3)
  te <- vimixr:::chol_ng_terms(a0, b0, 0.3, up$a1, up$b1, up$M, up$moments)
  ell <- -0.5*25*D*log(2*pi) + 0.5*25*up$moments$E_logdet -
    0.5*sum(up$moments$E_Lambda*S)
  expect_equal(ell + te[["e_prior"]] + te[["entropy"]],
               chol_ng_log_ml(S, 25, a0, b0, 0.3), tolerance = 1e-10)
})

test_that("with Bartlett shapes the Cholesky model is the cluster-specific IW model", {
  sim <- sim_chol(3)
  X <- sim$X
  D <- ncol(X)
  T0 <- 4
  nu0 <- D + 3
  omega <- 0.6
  common <- c(sim$params, list("scaling_cov_eta" = 0.4))
  iw <- c(common, list("prior_df_cs_cov" = nu0,
                       "prior_scale_cs_cov" = diag(D)/omega,
                       "post_df_cs_cov" = matrix(nu0, 1, T0),
                       "post_scale_cs_cov" = array(diag(D), c(D, D, T0))))
  chol_params <- c(common, list(
    "prior_shape_d_cs_cov" = matrix((nu0 - seq_len(D) + 1)/2, T0, D,
                                    byrow = TRUE),
    "prior_rate_d_cs_cov" = 1/(2*omega), "prior_var_offd_cs_cov" = omega,
    "post_shape_d_cs_cov" = matrix(1, T0, D),
    "post_rate_d_cs_cov" = matrix(1, T0, D)))
  for (it in 1:3) {
    iw <- CVI_update_function(FALSE, "full", TRUE, "IW", X, list(), iw)
    chol_params <- CVI_update_function(FALSE, "full", TRUE,
                                       "off-diagonal normal", X, list(),
                                       chol_params)
    # the IW scale update adds 1e-6 to the diagonal
    expect_equal(chol_params$P, iw$P, tolerance = 1e-6)
    elbo_iw <- ELBO_function(FALSE, "full", TRUE, "IW", X, list(), iw)
    elbo_chol <- ELBO_function(FALSE, "full", TRUE, "off-diagonal normal", X,
                               list(), chol_params)
    expect_equal(elbo_chol[["e_data"]], elbo_iw[["e_data"]], tolerance = 1e-7)
    expect_equal(sum(elbo_chol), sum(elbo_iw), tolerance = 1e-7)
  }
})

test_that("the kernel update of the Cholesky model maximizes the ELBO", {
  sim <- sim_chol(4)
  X <- sim$X
  D <- ncol(X)
  T0 <- 4
  params <- c(sim$params, list("prior_shape_d_cs_cov" = matrix(2, 1, T0),
                               "prior_rate_d_cs_cov" = 1.5,
                               "prior_var_offd_cs_cov" = 0.5,
                               "post_shape_d_cs_cov" = matrix(1, T0, D),
                               "post_rate_d_cs_cov" = matrix(1, T0, D),
                               "scaling_cov_eta" = 0.7))
  elbo_odn <- function(p) {
    return(sum(ELBO_function(FALSE, "full", TRUE, "off-diagonal normal", X,
                             list(), p)))
  }
  for (it in 1:3) {
    params <- CVI_update_function(FALSE, "full", TRUE, "off-diagonal normal",
                                  X, list(), params)
  }
  # kernel at the optimum for the current allocations
  P0 <- params$P
  ref <- params
  RP <- colSums(P0)
  for (k in seq_len(T0)) {
    m <- (0.7*c(params$prior_mean_eta) + colSums(X*P0[, k]))/(0.7 + RP[k])
    S <- crossprod(sweep(X, 2, m)*sqrt(P0[, k])) +
      0.7*tcrossprod(m - c(params$prior_mean_eta))
    up <- vimixr:::chol_ng_update(S, RP[k], 2, 1.5, 0.5)
    ref$post_mean_eta[k, ] <- m
    ref$post_shape_d_cs_cov[k, ] <- up$a1
    ref$post_rate_d_cs_cov[k, ] <- up$b1
    ref$post_scale_offd_cs_cov[, , k] <- up$M
  }
  elbo <- elbo_odn(ref)
  set.seed(5)
  for (j in 1:5) {
    pert <- ref
    pert$post_mean_eta <- ref$post_mean_eta + stats::rnorm(T0*D, sd = 1e-3)
    pert$post_shape_d_cs_cov <- ref$post_shape_d_cs_cov*
      exp(stats::rnorm(T0*D, sd = 1e-3))
    pert$post_rate_d_cs_cov <- ref$post_rate_d_cs_cov*
      exp(stats::rnorm(T0*D, sd = 1e-3))
    for (k in seq_len(T0)) {
      E <- matrix(stats::rnorm(D*D, sd = 1e-3), D)
      pert$post_scale_offd_cs_cov[, , k] <- ref$post_scale_offd_cs_cov[, , k] +
        E + t(E)
    }
    expect_lt(elbo_odn(pert), elbo)
  }
})

test_that("the Cholesky model returns positive-definite precisions", {
  sim <- sim_chol(6, D = 5)
  X <- sim$X
  D <- ncol(X)
  T0 <- 4
  res <- suppressMessages(cvi_npmm(
    X, variational_params = T0, prior_shape_alpha = 0.001,
    prior_rate_alpha = 0.001, post_shape_alpha = 0.001,
    post_rate_alpha = 0.001, prior_mean_eta = matrix(colMeans(X), 1, D),
    post_mean_eta = matrix(0.001, T0, D), maxit = 30,
    log_prob_matrix = generate_log_prob(nrow(X), T0, 1),
    covariance_type = "full", fixed_variance = FALSE,
    cluster_specific_covariance = TRUE,
    variance_prior_type = "off-diagonal normal",
    prior_shape_d_cs_cov = matrix(2, 1, T0), prior_rate_d_cs_cov = 2,
    prior_var_offd_cs_cov = 1, post_shape_d_cs_cov = matrix(1, 1, T0),
    post_rate_d_cs_cov = matrix(1, T0, D), scaling_cov_eta = 1))
  for (k in seq_len(T0)) {
    ev <- eigen(res$posterior$Precision_cs[, , k], symmetric = TRUE,
                only.values = TRUE)$values
    expect_gt(min(ev), 0)
  }
  elbo <- vapply(res$optimisation$ELBO[-1], FUN = sum, FUN.VALUE = numeric(1))
  expect_true(all(is.finite(elbo)))
})
