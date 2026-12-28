# adjusted Rand index of two partitions (no dependency on mclust)
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  c2 <- function(x) sum(x*(x - 1)/2)
  expected <- c2(rowSums(tab))*c2(colSums(tab))/c2(length(a))
  return((c2(tab) - expected)/
           ((c2(rowSums(tab)) + c2(colSums(tab)))/2 - expected))
}

sim_laplace <- function(seed, D = 4, T0 = 4) {
  set.seed(seed)
  Q <- diag(D)
  Q[cbind(1:(D - 1), 2:D)] <- Q[cbind(2:D, 1:(D - 1))] <- -0.4
  Z <- matrix(stats::rnorm(60*D), 60) %*% solve(chol(Q))
  X <- rbind(Z[1:30, ], Z[31:60, ] + 3)
  logP <- generate_log_prob(nrow(X), T0, 2)
  params <- list("N" = nrow(X), "D" = D, "T0" = T0,
                 "prior_mean_eta" = matrix(colMeans(X), 1, D),
                 "prior_shape_alpha" = 1, "prior_rate_alpha" = 1,
                 "post_shape_alpha" = 1, "post_rate_alpha" = 1,
                 "post_mean_eta" = matrix(0.001, T0, D),
                 "log_prob_matrix" = logP, "P" = exp(logP),
                 "prior_shape_d_cs_cov" = 3, "prior_rate_d_cs_cov" = 1.5,
                 "post_shape_d_cs_cov" = matrix(1, T0, D),
                 "post_rate_d_cs_cov" = matrix(1, T0, D),
                 "scaling_cov_eta" = 0.1,
                 "prior_shape_lambda2" = 2, "prior_rate_lambda2" = 0.1,
                 "post_shape_lambda2" = 2, "post_rate_lambda2" = 0.1,
                 "laplace_lambda" = "shared")
  H0 <- matrix(20, D, D)
  H0[upper.tri(H0, diag = TRUE)] <- 0
  params$post_offd_mean_cs_cov <- array(0, c(D, D, T0))
  params$post_offd_prec_cs_cov <- array(H0, c(D, D, T0))
  return(list("X" = X, "params" = params))
}

laplace_elbo <- function(X, params) {
  return(sum(ELBO_function(FALSE, "full", TRUE, "sparse", X, list(), params)))
}

test_that("the column solver gives the exact regressions, directly and by the Woodbury identity", {
  set.seed(2)
  for (n in c(40, 3)) {
    D <- 8
    Z <- matrix(stats::rnorm(n*D), n) %*%
      chol(matrix(0.4, D, D) + diag(0.6, D))
    S <- crossprod(Z)
    E <- matrix(0, D, D)
    E[lower.tri(E)] <- stats::runif(D*(D - 1)/2, 0.5, 3)
    sol <- vimixr:::laplace_column_solve(Z, E)
    for (d in seq_len(D - 1)) {
      idx <- (d + 1):D
      A <- S[idx, idx, drop = FALSE] + diag(E[idx, d], D - d)
      u <- -solve(A, S[idx, d])
      expect_equal(sol$U[idx, d], u, tolerance = 1e-10)
      expect_equal(sol$q[d], S[d, d] - sum(S[idx, d]*solve(A, S[idx, d])),
                   tolerance = 1e-10)
    }
    expect_equal(sol$q[D], S[D, D])
    expect_true(all(sol$U[upper.tri(sol$U, diag = TRUE)] == 0))
  }
})

test_that("with fixed inverse variances 1/c0, the kernel gives the rates of the Normal Cholesky model", {
  set.seed(3)
  D <- 5
  Z <- matrix(stats::rnorm(30*D), 30) %*%
    chol(matrix(0.5, D, D) + diag(0.5, D))
  S <- crossprod(Z)
  a0 <- c(1.5, 2, 2.5, 3, 1)
  b0 <- c(1, 2, 0.5, 1, 1.5)
  E <- matrix(0, D, D)
  E[lower.tri(E)] <- 1/0.7
  up <- vimixr:::laplace_kernel_update(Z, 30, a0, b0, E)
  ref <- vimixr:::chol_ng_update(S, 30, a0, b0, 0.7)
  expect_equal(up$a1, ref$a1)
  expect_equal(up$b1, ref$b1, tolerance = 1e-10)
})

test_that("the moments of the Laplace Cholesky posterior match Monte Carlo", {
  set.seed(4)
  D <- 4
  U <- matrix(0, D, D)
  H <- matrix(0, D, D)
  U[lower.tri(U)] <- stats::rnorm(D*(D - 1)/2, sd = 0.5)
  H[lower.tri(H)] <- stats::runif(D*(D - 1)/2, 2, 6)
  a1 <- c(5, 6, 7, 8)
  b1 <- c(4, 5, 3, 6)
  mo <- vimixr:::laplace_moments(U, H, a1, b1)
  n_draws <- 40000
  E_L <- matrix(0, D, D)
  E_ld <- 0
  E_L2 <- matrix(0, D, D)
  for (b in seq_len(n_draws)) {
    psi <- stats::rgamma(D, a1, b1)
    u <- U + matrix(stats::rnorm(D*D), D)/sqrt(sweep(H, 2, psi, "*"))
    u[!lower.tri(u)] <- 0
    L <- sweep(u + diag(D), 2, sqrt(psi), "*")
    E_L <- E_L + tcrossprod(L)/n_draws
    E_ld <- E_ld + sum(log(psi))/n_draws
    E_L2 <- E_L2 + L^2/n_draws
  }
  expect_lt(max(abs(E_L - mo$E_Lambda))/max(abs(E_L)), 0.01)
  expect_equal(mo$E_logdet, E_ld, tolerance = 0.01)
  expect_lt(max(abs((E_L2 - mo$E_L2)[lower.tri(U)]))/max(mo$E_L2), 0.01)
})

test_that("the off-diagonal term is the optimum over q(tau)", {
  for (v in list(c(0.3, 4), c(0.01, 50), c(2, 0.5))) {
    b <- v[1]
    a <- v[2]
    f <- function(tau) {
      return(exp(-0.5*log(2*pi) - 0.5*log(tau) - b/(2*tau) + log(a) - log(2) -
                   a*tau/2))
    }
    num <- log(stats::integrate(f, 0, Inf, rel.tol = 1e-12)$value)
    te <- vimixr:::laplace_offdiag_terms(b, 1, a, log(a))
    expect_equal(te[["e_prior"]], num, tolerance = 1e-8)
    g <- function(tau) {
      return(f(tau)/exp(num))
    }
    mt <- vimixr:::laplace_tau_moments(b, a)
    expect_equal(mt$E_tau, stats::integrate(function(t) {
      return(t*g(t))
    }, 0, Inf, rel.tol = 1e-12)$value, tolerance = 1e-8)
    expect_equal(mt$E_inv_tau, stats::integrate(function(t) {
      return(g(t)/t)
    }, 0, Inf, rel.tol = 1e-12)$value, tolerance = 1e-8)
  }
})

test_that("the kernel and lambda updates do not decrease the ELBO", {
  for (lambda in c("shared", "cluster")) {
    sim <- sim_laplace(5)
    X <- sim$X
    params <- sim$params
    params$laplace_lambda <- lambda
    if (lambda == "cluster") {
      params$post_shape_lambda2 <- rep(2, params$T0)
      params$post_rate_lambda2 <- rep(0.1, params$T0)
    }
    el <- laplace_elbo(X, params)
    for (it in 1:15) {
      params <- vimixr:::laplace_kernel_step(X, params$P, params)
      params$loglik <- NULL
      el <- c(el, laplace_elbo(X, params))
      params <- vimixr:::laplace_lambda2_step(params)
      el <- c(el, laplace_elbo(X, params))
    }
    expect_true(all(diff(el) > -1e-8*abs(utils::tail(el, 1))))
  }
})

test_that("with a very large lambda, the model is the diagonal model", {
  sim <- sim_laplace(6)
  X <- sim$X
  params <- sim$params
  D <- params$D
  T0 <- params$T0
  params$prior_shape_lambda2 <- params$post_shape_lambda2 <- 1e9
  params$prior_rate_lambda2 <- params$post_rate_lambda2 <- 1e9/1e7
  H0 <- matrix(1e7, D, D)
  H0[upper.tri(H0, diag = TRUE)] <- 0
  params$post_offd_prec_cs_cov <- array(H0, c(D, D, T0))
  for (it in 1:5) {
    params <- vimixr:::laplace_kernel_step(X, params$P, params)
    params$loglik <- NULL
  }
  sp <- params
  sp$prior_shape_d_cs_cov <- matrix(3, 1, T0)
  sp$prior_rate_d_cs_cov <- matrix(1.5, T0, D)
  ref <- vimixr:::sparse_kernel_update(X, params$P, sp)
  expect_equal(params$post_rate_d_cs_cov, ref$B1, tolerance = 1e-5)
  expect_equal(params$post_mean_eta, ref$L1, tolerance = 1e-10)
  sp$post_shape_d_cs_cov <- ref$a1
  sp$post_rate_d_cs_cov <- ref$B1
  sp$post_mean_eta <- ref$L1
  el_sparse <- sum(ELBO_function(FALSE, "full", TRUE, "sparse_diagonal", X,
                                 list(), sp))
  gap <- T0*D*(D - 1)/2*(0.5*log(pi/2) - 0.5)
  expect_equal(laplace_elbo(X, params) - gap, el_sparse, tolerance = 1e-4)
})

test_that("cvi_npmm fits the Laplace Cholesky model", {
  set.seed(7)
  D <- 5
  Q <- diag(D)
  Q[cbind(1:(D - 1), 2:D)] <- Q[cbind(2:D, 1:(D - 1))] <- -0.45
  X <- rbind(matrix(stats::rnorm(150*D), 150) %*% solve(chol(Q)),
             matrix(stats::rnorm(100*D), 100) + 4)
  for (lambda in c("shared", "cluster")) {
    res <- suppressMessages(cvi_npmm(X, variational_params = 6,
      prior_shape_alpha = 1, prior_rate_alpha = 1,
      post_shape_alpha = 0.001, post_rate_alpha = 0.001,
      prior_mean_eta = matrix(colMeans(X), 1, D),
      post_mean_eta = matrix(0.001, 6, D), n_inits = 3, Seed = 1:3,
      maxit = 200, covariance_type = "full", fixed_variance = FALSE,
      cluster_specific_covariance = TRUE, variance_prior_type = "sparse",
      prior_shape_d_cs_cov = 3, prior_rate_d_cs_cov = 1.5,
      post_shape_d_cs_cov = 1, post_rate_d_cs_cov = 1,
      scaling_cov_eta = 0.1, laplace_lambda = lambda,
      warm_start = "both"))
    z <- apply(res$posterior$`log Probability matrix`, 1, which.max)
    expect_gt(adjusted_rand_index(z, rep(1:2, c(150, 100))), 0.85)
    k <- as.integer(names(which.max(table(z[1:150]))))
    Lk <- res$posterior$Precision_cs[,,k]
    expect_gt(min(eigen(Lk, symmetric = TRUE, only.values = TRUE)$values), 0)
    pc_fit <- stats::cov2cor(Lk)
    pc_emp <- stats::cov2cor(solve(stats::cov(X[z == k, ])))
    expect_lt(max(abs(pc_fit - pc_emp)), 0.1)
    expect_equal(nrow(res$posterior$Lambda2), if (lambda == "shared") 1 else 6)
  }
})

variance_ready <- function(seed, lambda = "shared") {
  sim <- sim_laplace(seed, D = 5)
  params <- sim$params
  params$laplace_lambda <- lambda
  if (lambda == "cluster") {
    params$post_shape_lambda2 <- rep(2, params$T0)
    params$post_rate_lambda2 <- rep(0.1, params$T0)
  }
  params <- vimixr:::laplace_kernel_step(sim$X, params$P, params)
  return(list("X" = sim$X, "params" = params))
}

test_that("the variance step matches its element-wise definition", {
  for (lambda in c("shared", "cluster")) {
    st <- variance_ready(8, lambda)
    p <- st$params
    D <- p$D
    T0 <- p$T0
    out <- vimixr:::laplace_variance_step(p)
    E_lambda2 <- rep_len(p$post_shape_lambda2/p$post_rate_lambda2, T0)
    sum_tau <- numeric(T0)
    for (i in 1:T0) {
      E_psi <- 3 + 0.5*sum(p$P[, i])
      for (d in seq_len(D - 1)) {
        e_sum <- 0
        for (j in (d + 1):D) {
          u <- p$post_offd_mean_cs_cov[j, d, i]
          el2 <- E_psi/p$post_rate_d_cs_cov[i, d]*u^2 + 1/p$post_offd_prec_cs_cov[j, d, i]
          e <- sqrt(E_lambda2[i]/el2)
          expect_equal(out$post_offd_prec_cs_cov[j, d, i],
                       p$post_scatter_diag_cs_cov[i, j] + e, tolerance = 1e-12)
          e_sum <- e_sum + e*u^2
        }
        expect_equal(out$post_rate_d_cs_cov[i, d],
                     1.5 + 0.5*(p$post_quad_cs_cov[i, d] + e_sum), tolerance = 1e-12)
      }
      E_L2 <- vimixr:::laplace_E_L2(out$post_offd_mean_cs_cov[,,i],
                                    out$post_offd_prec_cs_cov[,,i],
                                    rep(E_psi, D), out$post_rate_d_cs_cov[i,])
      sum_tau[i] <- sum(vimixr:::laplace_tau_moments(
        E_L2[lower.tri(E_L2)], E_lambda2[i])$E_tau)
    }
    if (lambda == "shared") {
      expect_equal(out$post_rate_lambda2, 0.1 + 0.5*sum(sum_tau), tolerance = 1e-12)
    } else {
      expect_equal(out$post_rate_lambda2, 0.1 + 0.5*sum_tau, tolerance = 1e-12)
    }
  }
})

test_that("the variance terms of the ELBO change as the ELBO, and the variance step does not decrease it", {
  for (lambda in c("shared", "cluster")) {
    st <- variance_ready(9, lambda)
    states <- list(st$params)
    for (k in 1:8) {
      states[[k + 1]] <- vimixr:::laplace_variance_step(states[[k]])
    }
    full <- vapply(states, FUN = function(p) {
      return(sum(vimixr:::elbo_cs_laplace(st$X, list(), p)))
    }, FUN.VALUE = numeric(1))
    block <- vapply(states, FUN = vimixr:::laplace_variance_elbo,
                    FUN.VALUE = numeric(1))
    expect_equal(diff(block), diff(full), tolerance = 1e-10)
    expect_true(all(diff(full) > -1e-10*abs(utils::tail(full, 1))))
  }
})

test_that("the accelerated update reaches the fixed point of the plain variance steps", {
  for (lambda in c("shared", "cluster")) {
    st <- variance_ready(10, lambda)
    p <- st$params
    p$laplace_kernel_steps <- 0
    p$laplace_variance_steps <- 0
    fast <- vimixr:::laplace_inner_update(st$X, p$P, p, tol = 0, tol_lambda = 1e-12,
                                          max_cycles = 500)
    slow <- vimixr:::laplace_kernel_step(st$X, p$P, p)
    for (k in 1:5000) {
      slow <- vimixr:::laplace_variance_step(slow)
    }
    expect_equal(fast$post_rate_lambda2, slow$post_rate_lambda2, tolerance = 1e-8)
    expect_equal(fast$post_offd_prec_cs_cov, slow$post_offd_prec_cs_cov, tolerance = 1e-8)
    expect_equal(fast$post_rate_d_cs_cov, slow$post_rate_d_cs_cov, tolerance = 1e-8)
    expect_lt(fast$laplace_variance_steps, 1000)
    el_fast <- sum(vimixr:::elbo_cs_laplace(st$X, list(), fast))
    el_kernel <- sum(vimixr:::elbo_cs_laplace(st$X, list(),
      vimixr:::laplace_variance_step(vimixr:::laplace_kernel_step(st$X, p$P, p))))
    expect_gte(el_fast, el_kernel)
  }
})

test_that("the Laplace model starts from the diagonal optimum by default", {
  set.seed(11)
  D <- 4
  X <- rbind(matrix(stats::rnorm(80*D), 80), matrix(stats::rnorm(60*D), 60) + 3)
  args <- list(X, variational_params = 5, prior_shape_alpha = 1, prior_rate_alpha = 1,
    post_shape_alpha = 0.001, post_rate_alpha = 0.001,
    prior_mean_eta = matrix(colMeans(X), 1, D), post_mean_eta = matrix(0.001, 5, D),
    n_inits = 2, Seed = 1:2, maxit = 100, covariance_type = "full",
    fixed_variance = FALSE, cluster_specific_covariance = TRUE,
    variance_prior_type = "sparse", prior_shape_d_cs_cov = 3,
    prior_rate_d_cs_cov = 1.5, post_shape_d_cs_cov = 1, post_rate_d_cs_cov = 1,
    scaling_cov_eta = 0.1)
  res <- suppressMessages(do.call(cvi_npmm, args))
  expect_equal(res$Model_selection$start, rep("diagonal optimum", 2))
  diag_fit <- suppressMessages(cvi_npmm(X, variational_params = 5,
    prior_shape_alpha = 1, prior_rate_alpha = 1, post_shape_alpha = 0.001,
    post_rate_alpha = 0.001, prior_mean_eta = matrix(colMeans(X), 1, D),
    post_mean_eta = matrix(0.001, 5, D),
    log_prob_matrix = generate_log_prob(nrow(X), 5, res$index), maxit = 100,
    covariance_type = "full", fixed_variance = FALSE,
    cluster_specific_covariance = TRUE, variance_prior_type = "sparse_diagonal",
    prior_shape_d_cs_cov = matrix(3, 1, 5), prior_rate_d_cs_cov = matrix(1.5, 5, D),
    post_shape_d_cs_cov = matrix(1, 1, 5), post_rate_d_cs_cov = matrix(1, 5, D),
    scaling_cov_eta = 0.1, update = "sequential"))
  args_warm <- args
  args_warm$n_inits <- 1
  args_warm$Seed <- NULL
  args_warm$log_prob_matrix <- diag_fit$posterior$`log Probability matrix`
  args_warm$warm_start <- FALSE
  manual <- suppressMessages(do.call(cvi_npmm, args_warm))
  expect_equal(sum(utils::tail(res$optimisation$ELBO, 1)[[1]]),
               sum(utils::tail(manual$optimisation$ELBO, 1)[[1]]))
  args$warm_start <- "both"
  both <- suppressMessages(do.call(cvi_npmm, args))
  expect_equal(both$Model_selection$start,
               rep(c("diagonal optimum", "initialisation"), each = 2))
  expect_equal(sum(utils::tail(both$optimisation$ELBO, 1)[[1]]),
               max(both$Model_selection$ELBO))
  args$warm_start <- FALSE
  expect_null(suppressMessages(do.call(cvi_npmm, args))$Model_selection)
  args$warm_start <- TRUE
  args$prior_shape_d_cs_cov <- matrix(rep(c(2, 3, 3, 3), each = 5), 5, D)
  expect_message(cold <- do.call(cvi_npmm, args), "differs between the variables")
  expect_null(cold$Model_selection)
})

test_that("the arguments of the old off-diagonal Laplace factors are not used", {
  set.seed(3)
  D <- 2
  X <- rbind(matrix(stats::rnorm(40*D), 40), matrix(stats::rnorm(40*D), 40) + 3)
  args <- list(X, variational_params = 4, prior_shape_alpha = 1,
    prior_rate_alpha = 1, post_shape_alpha = 1, post_rate_alpha = 1,
    prior_mean_eta = matrix(colMeans(X), 1, D), post_mean_eta = matrix(0.001, 4, D),
    log_prob_matrix = generate_log_prob(nrow(X), 4, 1), maxit = 20,
    covariance_type = "full", fixed_variance = FALSE,
    cluster_specific_covariance = TRUE, variance_prior_type = "sparse",
    prior_shape_d_cs_cov = 2, prior_rate_d_cs_cov = 1, post_shape_d_cs_cov = 1,
    post_rate_d_cs_cov = 1, scaling_cov_eta = 1)
  ref <- suppressMessages(do.call(cvi_npmm, args))
  args$prior_var_offd_cs_cov <- 1000
  args$post_var_offd_cs_cov <- matrix(0.001, 4, 3)
  expect_message(old <- do.call(cvi_npmm, args), "are not used by the sparse model")
  set.seed(3)
  expect_true(is.finite(sum(utils::tail(old$optimisation$ELBO, 1)[[1]])))
  expect_equal(dim(ref$posterior$Precision_cs), c(D, D, 4))
})

test_that("the ELBO of the sparse model does not collapse when one cluster is left", {
  set.seed(1)
  X <- rbind(matrix(stats::rnorm(100, m = 0, sd = 0.25), ncol = 2),
             matrix(stats::rnorm(100, m = 3, sd = 1.5), ncol = 2))
  res <- suppressMessages(cvi_npmm(X, variational_params = 20,
    prior_shape_alpha = 0.001, prior_rate_alpha = 0.001,
    post_shape_alpha = 0.001, post_rate_alpha = 0.001,
    prior_mean_eta = matrix(0, 1, 2), post_mean_eta = matrix(0.001, 20, 2),
    log_prob_matrix = matrix(stats::runif(2000, -1, -0.001), 100, 20),
    maxit = 1000, covariance_type = "full", fixed_variance = FALSE,
    cluster_specific_covariance = TRUE, variance_prior_type = "sparse",
    prior_shape_d_cs_cov = matrix(100, 1, 20),
    prior_rate_d_cs_cov = matrix(100, 20, 2),
    post_shape_d_cs_cov = matrix(0.001, 1, 20),
    post_rate_d_cs_cov = matrix(0.001, 20, 2), scaling_cov_eta = nrow(X)))
  elbo <- vapply(res$optimisation$ELBO[-1], FUN = sum, FUN.VALUE = numeric(1))
  # with the vignette's priors the fit ends with one cluster; log(alpha) is
  # counted as in the update of alpha, so the ELBO does not drop by ~1e4
  expect_gt(min(diff(elbo)), -0.01*abs(utils::tail(elbo, 1)))
})

test_that("the Laplace sweep matches the leave-one-out update of one sample", {
  st <- variance_ready(3, "cluster")
  params <- vimixr:::laplace_variance_step(st$params)
  X <- st$X
  P <- params$P
  D <- params$D
  T0 <- params$T0
  k0 <- params$scaling_cov_eta
  Mu0 <- c(params$prior_mean_eta)
  U <- params$post_offd_mean_cs_cov
  lower <- lower.tri(diag(D))
  E_lambda2 <- params$post_shape_lambda2/params$post_rate_lambda2
  n <- 7
  Pm <- P[-n, ]
  Xm <- X[-n, ]
  loo <- params
  for (k in 1:T0) {
    E_L2 <- vimixr:::laplace_E_L2(U[,,k], params$post_offd_prec_cs_cov[,,k],
                                  params$post_shape_d_cs_cov[k, ],
                                  params$post_rate_d_cs_cov[k, ])
    E <- matrix(0, D, D)
    E[lower] <- sqrt(E_lambda2[k]/E_L2[lower])
    kr <- k0 + sum(Pm[, k])
    m <- (k0*Mu0 + colSums(Xm*Pm[, k]))/kr
    S <- crossprod(rbind(sweep(Xm, 2, m)*sqrt(Pm[, k]), sqrt(k0)*(m - Mu0)))
    B <- U[,,k]
    diag(B) <- 1
    H <- matrix(diag(S), D, D) + E
    H[upper.tri(H, diag = TRUE)] <- 0
    loo$post_mean_eta[k, ] <- m
    loo$post_shape_d_cs_cov[k, ] <- 3 + 0.5*sum(Pm[, k])
    loo$post_rate_d_cs_cov[k, ] <- 1.5 + 0.5*(diag(t(B) %*% S %*% B) + colSums(E*U[,,k]^2))
    loo$post_offd_prec_cs_cov[,,k] <- H
  }
  am <- vimixr:::alpha_moments(params)
  lp <- vimixr:::stick_breaking_term(P, am$mean, am$var)[n, ] +
    c(vimixr:::laplace_loglik(X[n, , drop = FALSE], Pm, loo))
  expected <- exp(lp - max(lp))/sum(exp(lp - max(lp)))
  res <- vimixr:::laplace_sequential_sweep(X, params, n)
  expect_equal(res[n, ], expected, tolerance = 1e-10)
  expect_equal(res[-n, ], P[-n, ])
})

test_that("with zero regressions and a large lambda, the Laplace sweep is the diagonal sweep", {
  st <- variance_ready(4)
  params <- st$params
  params$post_offd_mean_cs_cov[] <- 0
  params$post_shape_lambda2 <- 1e20
  params$post_rate_lambda2 <- 1
  diag_params <- params
  diag_params$prior_shape_d_cs_cov <- matrix(3, 1, params$T0)
  diag_params$prior_rate_d_cs_cov <- matrix(1.5, params$T0, params$D)
  order <- sample.int(nrow(st$X))
  expect_equal(vimixr:::laplace_sequential_sweep(st$X, params, order),
               vimixr:::sparse_sequential_sweep(st$X, diag_params, order),
               tolerance = 1e-8)
})

test_that("sequential updates are the default for the Laplace model", {
  set.seed(7)
  D <- 5
  Q <- diag(D)
  Q[cbind(1:(D - 1), 2:D)] <- Q[cbind(2:D, 1:(D - 1))] <- -0.45
  X <- rbind(matrix(stats::rnorm(150*D), 150) %*% solve(chol(Q)),
             matrix(stats::rnorm(100*D), 100) + 4)
  args <- list(X, variational_params = 6, prior_shape_alpha = 1, prior_rate_alpha = 1,
    post_shape_alpha = 0.001, post_rate_alpha = 0.001,
    prior_mean_eta = matrix(colMeans(X), 1, D), post_mean_eta = matrix(0.001, 6, D),
    n_inits = 2, Seed = 1:2, maxit = 200, covariance_type = "full",
    fixed_variance = FALSE, cluster_specific_covariance = TRUE,
    variance_prior_type = "sparse", prior_shape_d_cs_cov = 3,
    prior_rate_d_cs_cov = 1.5, post_shape_d_cs_cov = 1, post_rate_d_cs_cov = 1,
    scaling_cov_eta = 0.1, warm_start = FALSE)
  elbo <- function(res) {
    return(sum(utils::tail(res$optimisation$ELBO, 1)[[1]]))
  }
  default <- suppressMessages(do.call(cvi_npmm, args))
  args$update <- "sequential"
  sequential <- suppressMessages(do.call(cvi_npmm, args))
  expect_equal(elbo(default), elbo(sequential))
  z <- apply(sequential$posterior$`log Probability matrix`, 1, which.max)
  expect_equal(adjusted_rand_index(z, rep(1:2, c(150, 100))), 1)
  args$update <- "parallel"
  expect_gt(elbo(sequential), elbo(suppressMessages(do.call(cvi_npmm, args))))
  args$variance_prior_type <- "off-diagonal normal"
  args$update <- "sequential"
  expect_error(suppressMessages(do.call(cvi_npmm, args)), "sparse cluster-specific")
})
