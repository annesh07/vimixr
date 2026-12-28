#' Update of the variational parameters
#'
#' @param fixed_variance whether the covariance is fixed or estimated.
#' Default is \code{FALSE} which means it is estimated.
#' @param covariance_type The assumed type of the covariance matrix.
#' Can be either \code{"diagonal"} if it is the identify multiplied by a scalar,
#' or \code{"full"} for a fully unspecified covariance matrix.
#' @param cluster_specific_covariance whether the the covariance is shared across
#' estimated clusters or is cluster specific. Default is \code{TRUE} which means it is cluster specific.
#' @param variance_prior_type character string specifying the type of prior distribution
#' for the covariance when cluster_specific_covariance is \code{TRUE}.
#' Can be either \code{"IW"} or \code{"decomposed"} if \code{cluster_specific_covariance} is \code{FALSE},
#' and can be either \code{"IW"}, \code{"sparse"} or
#' \code{"off-diagonal normal"} otherwise.
#' @param X the data matrix
#' @param inverts a list of inverses
#' @param params a list of required arguments
#'
#' @return Updated parameters
#'
#' @importFrom Rfast rowsums colsums spdinv eachrow eachcol.apply Diag.fill Diag.matrix Crossprod
#'
#' @export
#'
CVI_update_function <- function(fixed_variance = FALSE,
                                covariance_type = "diagonal",
                                cluster_specific_covariance = TRUE,
                                variance_prior_type = c("IW", "decomposed",
                                                        "sparse",
                                                        "off-diagonal normal"),
                                X, inverts, params){
  N <- params$N
  D <- params$D
  T0 <- params$T0
  s1 <- params$prior_shape_alpha #shape parameter for alpha prior
  s2 <- params$prior_rate_alpha  #rate parameter for alpha prior
  W1 <- params$post_shape_alpha  #shape parameter for alpha posterior
  W2 <- params$post_rate_alpha   #rate parameter for alpha posterior
  Mu0 <- params$prior_mean_eta   #prior mean for DP mean parameters; vector
  L1 <- params$post_mean_eta     #posterior mean for DP mean parameters; matrix
  P <- params$P                  #allocation probability matrix
  #kernel quantities saved by the last update, if still valid
  cache <- params$.cache
  if (!is.null(cache) && !identical(cache$.key, cache_key(params, X))) {
    cache <- NULL
  }
  params$.cache <- NULL
  
  RP <- Rfast::colsums(P)
  #probability matrix update based on latent allocations
  am <- alpha_moments(params)
  P2 <- stick_breaking_term(P, am$mean, am$var)

  if(covariance_type == "diagonal") {

    if(fixed_variance) {
      L20 <- params$prior_precision_scalar_eta
      L2 <- params$post_precision_scalar_eta

      inv_C0 <- inverts[["inv_C0"]] #inverse of C0
      inv_C00 <- inverts[["inv_C00"]] #inverse of covariance of DP mean parameters
      Mu00 <- mat_mult(Mu0, inv_C00)

      L21 <- L1/c(L2)
      #quadratic forms of the samples under the fixed precision
      quadX <- if (identical(cache$model, "fixed diagonal")) cache$quad else
        global_quad(X, inv_C0)
      P230 <- x_prod(X, inv_C0 %*% t(L21))
      P231 <- - 0.5*quadratic_form_diag(L21, inv_C0)
      P232 <- - 0.5*sum(diag(inv_C0))/L2
      P233 <- - 0.5*quadX
      P_const <- -0.5*(D*log(2*pi) - saved_logdet(inverts, "logdet_inv_C0", inv_C0))
      #log probability matrix update
      Plog <- P2 + P230 + matrix((P_const + P231 + P232), nrow = N, ncol = T0,
                                 byrow = TRUE) + P233
      #log-sum-exp trick
      Plog <- log_sum_exp(Plog)
      P <- exp(Plog)
      RP <- Rfast::colsums(P)
      ord <- order(RP, decreasing = TRUE)
      Plog <- Plog[,ord]
      P <- P[,ord]
      RP <- Rfast::colsums(P)
      dC0 <- diag(inv_C0)
      #updated parameters of eta's
      SXC <- t_prod(P, X) %*% inv_C0
      for (i in 1:T0){
        A <- L20 + sum(P[, i])*dC0
        L2[i, 1] <- mean(A)
        L1[i,] <- L2[i, 1]*(Mu00 + SXC[i,])/A
      }

      params$post_precision_scalar_eta <- L2
      params$post_mean_eta <- L1
      params$log_prob_matrix <- Plog
      params$P <- P
      params$.cache <- list("model" = "fixed diagonal", "quad" = quadX)
      out <- params

    } else {

      b1 <- params$prior_shape_scalar_cov
      b2 <- params$prior_rate_scalar_cov
      G1 <- params$post_shape_scalar_cov
      G2 <- params$post_rate_scalar_cov
      L2 <- params$post_precision_scalar_eta
      L20 <- params$prior_precision_scalar_eta

      inv_C00 <- inverts[["inv_C00"]] #inverse of covariance of DP mean parameters
      Mu00 <- mat_mult(Mu0, inv_C00)

      L21 <- L1/c(L2)
      P230 <- (G1/G2)*x_prod(X, t(L21))
      P231 <- -0.5*(G1/G2)*Rfast::rowsums(L21^2)
      P232 <- - 0.5*D*(G1/G2)/L2
      x2 <- if (is.null(inverts[["x2"]])) Rfast::rowsums(X^2) else inverts[["x2"]]
      P233 <- -0.5*(G1/G2)*x2
      P_const <- - 0.5*(D*log(2*pi) - D*(digamma(G1) - log(G2)))
      #log probability matrix update
      Plog <- P2 + P230 + matrix((P_const + P231 + P232), nrow = N, ncol = T0,
                                 byrow = TRUE) + P233
      #log-sum-exp trick
      Plog <- log_sum_exp(Plog)
      P <- exp(Plog)
      RP <- Rfast::colsums(P)
      ord <- order(RP, decreasing = TRUE)
      Plog <- Plog[,ord]
      P <- P[,ord]
      RP <- Rfast::colsums(P)

      #update of parameters of eta's
      SX <- t_prod(P, X)
      for (i in 1:T0){
        L1[i,] <- Mu00 + (G1/G2)*SX[i,]
        L2[i, 1] <- L20 + (G1/G2)*sum(P[, i])
      }
      L21 <- L1/c(L2)

      #updated parameters of the scalar multiple of the data covariance matrix
      G1 <- b1 + 0.5*D*sum(P)
      G20 <- P * c(0.5*x2)
      G21 <- P*(-x_prod(X, t(L21)))
      G22 <- Rfast::eachrow(P, 0.5*Rfast::rowsums(L21^2), oper = "*")
      G23 <- Rfast::eachrow(P, 0.5*D/L2, oper = "*")
      G2 <- b2 + sum(G20) + sum(G21) + sum(G22) + sum(G23)

      params$post_precision_scalar_eta <- L2
      params$post_shape_scalar_cov <- G1
      params$post_rate_scalar_cov <- G2
      params$post_mean_eta <- L1
      params$log_prob_matrix <- Plog
      params$P <- P
      out <- params

    }

  } else if(covariance_type == "full") {

    if(fixed_variance) {
      L2 <- params$post_cov_eta

      inv_C0 <- inverts[["inv_C0"]]      #inverse of C0
      inv_C00 <- inverts[["inv_C00"]] #inverse of covariance of DP mean parameters
      Mu00 <- mat_mult(Mu0, inv_C00)
      #quadratic forms of the samples under the fixed precision
      quadX <- if (identical(cache$model, "fixed full")) cache$quad else
        global_quad(X, inv_C0)

      L21 <- slice_rowprod(L1, L2)

      P230 <- x_prod(X, inv_C0 %*% t(L21))
      P231 <- - 0.5*quadratic_form_diag(L21, inv_C0)
      P232 <- -0.5*slice_trace(L2, inv_C0)
      P233 <- - 0.5*quadX
      P_const <- -0.5*(D*log(2*pi) - saved_logdet(inverts, "logdet_inv_C0", inv_C0))
      #log probability matrix update
      Plog <- P2 + P230 + matrix((P_const + P231 + P232), nrow = N, ncol = T0,
                                 byrow = TRUE) + P233
      #log-sum-exp trick
      Plog <- log_sum_exp(Plog)
      P <- exp(Plog)
      RP <- Rfast::colsums(P)
      ord <- order(RP, decreasing = TRUE)
      Plog <- Plog[,ord]
      P <- P[,ord]
      RP <- Rfast::colsums(P)

      #updated parameters of eta's
      eta <- global_eta_update(t_prod(P, X), RP, inv_C0, inv_C00, Mu00)

      params$post_cov_eta <- eta$L2
      params$post_mean_eta <- eta$L1
      params$log_prob_matrix <- Plog
      params$P <- P
      params$.cache <- list("model" = "fixed full", "quad" = quadX,
                            "eta_logdet" = eta$logdet)
      out <- params

    } else {
      if(!cluster_specific_covariance) {
        if(variance_prior_type == "IW"){

          nu0 <- params$prior_df_cov
          V0 <- params$prior_scale_cov
          nu <- params$post_df_cov
          V <- params$post_scale_cov
          L2 <- params$post_cov_eta

          inv_V0 <- inverts[["inv_V0"]] #inverse of prior scale matrix of C0_1
          inv_C00 <- inverts[["inv_C00"]] #inverse of covariance of DP mean parameters
          Mu00 <- mat_mult(Mu0, inv_C00)
          if (identical(cache$model, "IW global")) {
            inv_C0 <- cache$inv_C0
            quadX <- cache$quad
            logdet_V <- cache$logdet_V
          } else {
            inv_C0 <- nu*V           #expected inverse of C0; covariance matrix of data
            quadX <- global_quad(X, inv_C0)
            logdet_V <- determinant(V, logarithm = TRUE)$modulus
          }

          L21 <- slice_rowprod(L1, L2)
          P230 <- x_prod(X, inv_C0 %*% t(L21))
          P231 <- - 0.5*quadratic_form_diag(L21, inv_C0)
          P232 <- -0.5*slice_trace(L2, inv_C0)
          P233 <- - 0.5*quadX
          P_const <- -0.5*(D*log(2*pi) - (sum(digamma(0.5*(nu + 1 - c(1:D)))) +
                                            D*log(2) + logdet_V))
          #log probability matrix update
          Plog <- P2 + P230 + matrix((P_const + P231 + P232), nrow = N, ncol = T0,
                                     byrow = TRUE) + P233
          #log-sum-exp trick
          Plog <- log_sum_exp(Plog)
          P <- exp(Plog)
          RP <- Rfast::colsums(P)
          ord <- order(RP, decreasing = TRUE)
          Plog <- Plog[,ord]
          P <- P[,ord]
          RP <- Rfast::colsums(P)

          #updated parameters of eta's
          eta <- global_eta_update(t_prod(P, X), RP, inv_C0, inv_C00, Mu00)
          L2 <- eta$L2

          #updated parameters of C0: scatter around the means plus the
          #covariances of the means
          nu <- nu0 + sum(P)
          V1 <- inv_V0 + global_scatter(X, P, eta$L21, inverts) +
            matrix(matrix(L2, D*D, T0) %*% RP, D, D)
          sp <- spd_inverse(V1)
          V <- sp$inv
          inv_C0 <- nu*V

          params$post_df_cov <- nu
          params$post_scale_cov <- V
          params$post_cov_eta <- L2
          params$post_mean_eta <- eta$L1
          params$log_prob_matrix <- Plog
          params$P <- P
          params$.cache <- list("model" = "IW global", "inv_C0" = inv_C0,
                                "quad" = global_quad(X, inv_C0),
                                "logdet_V" = -sp$logdet,
                                "eta_logdet" = eta$logdet)
          out <- params

        } else if (variance_prior_type == "decomposed"){

          a0 <- params$prior_shape_diag_decomp
          b0 <- params$prior_rate_diag_decomp
          c0 <- params$prior_var_offdiag_decomp
          mu0 <- params$prior_mean_offdiag_decomp #prior means of L[j,d]/L[d,d]
          L2 <- params$post_cov_eta

          inv_C00 <- inverts[["inv_C00"]] #inverse of covariance of DP mean parameters
          Mu00 <- mat_mult(Mu0, inv_C00)

          #expected precision matrix of the data
          st <- if (identical(cache$model, "decomposed")) cache else
            decomposed_kernel_stats(X, params)
          inv_C0 <- st$inv_C0

          L21 <- slice_rowprod(L1, L2)
          P230 <- x_prod(X, inv_C0 %*% t(L21))
          P231 <- - 0.5*quadratic_form_diag(L21, inv_C0)
          P232 <- -0.5*slice_trace(L2, inv_C0)
          P233 <- - 0.5*st$quad
          P_const <- -0.5*(D*log(2*pi) - st$E_logdet)
          #log probability matrix update
          Plog <- P2 + P230 + matrix((P_const + P231 + P232), nrow = N, ncol = T0,
                                     byrow = TRUE) + P233
          #log-sum-exp trick
          Plog <- log_sum_exp(Plog)
          P <- exp(Plog)
          RP <- Rfast::colsums(P)
          ord <- order(RP, decreasing = TRUE)
          Plog <- Plog[,ord]
          P <- P[,ord]
          RP <- Rfast::colsums(P)

          #update for eta_i's
          eta <- global_eta_update(t_prod(P, X), RP, inv_C0, inv_C00, Mu00)
          L2 <- eta$L2

          #update of the precision matrix of the data: scatter around the
          #means plus the covariances of the means
          S <- global_scatter(X, P, eta$L21, inverts) +
            matrix(matrix(L2, D*D, T0) %*% RP, D, D)
          kernel <- chol_ng_update(S, sum(P), a0, b0, c0, mu0)

          params$post_cov_eta <- L2
          params$post_shape_diag_decomp <- matrix(kernel$a1, nrow = 1)
          params$post_rate_diag_decomp <- matrix(kernel$b1, nrow = 1)
          params$post_scale_offdiag_decomp <- kernel$M
          params$post_mean_eta <- eta$L1
          params$log_prob_matrix <- Plog
          params$P <- P
          st <- decomposed_kernel_stats(X, params, kernel$moments)
          st$eta_logdet <- eta$logdet
          params$.cache <- st
          out <- params

        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is FALSE")
        }

      }else{
        if(variance_prior_type == "IW"){

          nu0 <- params$prior_df_cs_cov
          V0 <- params$prior_scale_cs_cov
          nu1 <- params$post_df_cs_cov
          V1 <- params$post_scale_cs_cov
          k0 <- params$scaling_cov_eta
          
          RP <- Rfast::colsums(P)
          SX <- t_prod(P, X)
          
          nu1 <- nu0 + matrix(RP, nrow=1)
          for (i in 1:T0){
            L1[i,] <- (Mu0*k0 + SX[i,])/(k0 + RP[i])
          }
          #V0 + scatter around the mean + k0 (mean - Mu0)(mean - Mu0)' +
          #diag(1e-6, D) for each cluster (in C++)
          V1 <- iw_scale_cpp(X, P, L1, c(Mu0), k0,
                             matrix(as.double(V0), D, D), vmx_threads(),
                             vmx_blas())
          params$post_df_cs_cov <- nu1
          params$post_scale_cs_cov <- V1
          params$post_mean_eta <- L1
          #the scale matrices are V0 + diag(1e-6) + Z'Z with Z the weighted
          #samples: the kernel quantities of the clusters with few samples
          #follow from small matrices
          st <- iw_cs_kernel_stats(X, params, P = P)
          #expectation of log-determinant of inverse of data covariance matrix
          E_log_C0 <- st$E_log_C0

          #updating the latent probability values
          loglik <- -0.5*st$quad +
            rep(0.5*E_log_C0 - 0.5*D*(log(2*pi) + 1/(k0 + RP)), each = N)
          #log probability matrix update
          Plog <- log_sum_exp(P2 + loglik)
          P <- exp(Plog)
          RP <- Rfast::colsums(P)
          ord <- order(RP, decreasing = TRUE)
          Plog <- Plog[,ord]
          P <- P[,ord]
          L1 <- L1[ord,]
          V1 <- permute_slices(V1, ord)
          nu1 <- nu1[1,ord, drop=FALSE]
          
          params$post_df_cs_cov <- nu1
          params$post_scale_cs_cov <- V1
          params$post_mean_eta <- L1
          params$log_prob_matrix <- Plog
          params$P <- P
          params$.cache <- reorder_kernel_stats(st, ord)
          out <- params

        } else if (variance_prior_type == "off-diagonal normal"){

          a0 <- chol_ng_expand(params$prior_shape_d_cs_cov, T0, D)
          b0 <- chol_ng_expand(params$prior_rate_d_cs_cov, T0, D)
          c0 <- params$prior_var_offd_cs_cov
          mu0 <- params$prior_mean_offd_cs_cov #prior means of L[j,d]/L[d,d]
          k0 <- params$scaling_cov_eta
          a1 <- matrix(0, T0, D)
          B1 <- matrix(0, T0, D)
          RP <- Rfast::colsums(P)
          SX <- t_prod(P, X)
          for (i in 1:T0){
            L1[i,] <- (Mu0*k0 + SX[i,])/(k0 + RP[i])
          }
          params$post_mean_eta <- L1
          #scatter around the mean + k0 (mean - Mu0)(mean - Mu0)' + I/c0 for
          #each cluster (in C++)
          params$post_scale_offd_cs_cov <- offd_scale_cpp(X, P, L1, c(Mu0), k0,
                                                          c0, vmx_threads(),
                                                          vmx_blas())
          st <- offd_stats_init(N, T0)
          for (i in 1:T0){
            if (is.null(mu0) && 3*(sum(P[,i] > vmx_weight_floor) + 1) <= D) {
              #fewer samples than dimensions: the factor from small matrices
              lr <- chol_ng_lowrank_cpp(X, P[,i], L1[i,], c(Mu0), k0, c0)
              a1[i,] <- rep_len(a0[i,] + 0.5*RP[i], D)
              B1[i,] <- rep_len(b0[i,], D) + 0.5*(lr$r2[D:1] - 1/c0)
              mo <- chol_ng_moments_lowrank(a1[i,], B1[i,], lr)
            } else {
              kernel <- chol_ng_update(NULL, RP[i], a0[i,], b0[i,], c0, mu0,
                                       lambda = FALSE,
                                       M = params$post_scale_offd_cs_cov[,,i])
              a1[i,] <- kernel$a1
              B1[i,] <- kernel$b1
              mo <- kernel$moments
              rm(kernel)
            }
            params$post_shape_d_cs_cov <- a1
            params$post_rate_d_cs_cov <- B1
            st <- offd_stats_add(st, i, mo, params, X)
          }
          rm(mo)
          loglik <- -0.5*st$quad +
            rep(-0.5*D*log(2*pi) + 0.5*st$logdet - 0.5*D/(k0 + RP), each = N)

          #log probability matrix update
          Plog <- log_sum_exp(P2 + loglik)
          P <- exp(Plog)
          RP <- Rfast::colsums(P)
          ord <- order(RP, decreasing = TRUE)
          Plog <- Plog[,ord]
          P <- P[,ord]

          params$post_shape_d_cs_cov <- a1[ord, , drop = FALSE]
          params$post_rate_d_cs_cov <- B1[ord, , drop = FALSE]
          params$post_scale_offd_cs_cov <- permute_slices(params$post_scale_offd_cs_cov,
                                                          ord)
          params$post_mean_eta <- L1[ord, , drop = FALSE]
          params$log_prob_matrix <- Plog
          params$P <- P
          #kernel quantities at these parameters, used by the ELBO
          params$.cache <- reorder_kernel_stats(st, ord)
          out <- params

        } else if (variance_prior_type == "sparse"){
          #precisions L L' with Gamma priors on the squared diagonal and
          #Laplace priors on the off-diagonal elements of L
          params <- laplace_inner_update(X, P, params, tol = params$laplace_tol)
          st <- laplace_kernel_stats(X, params)

          #log probability matrix update
          Plog <- log_sum_exp(P2 + laplace_loglik(X, P, params, st))
          params$.cache <- st
          P <- exp(Plog)
          params$log_prob_matrix <- Plog
          params$P <- P
          params <- laplace_reorder(params, order(Rfast::colsums(P),
                                                  decreasing = TRUE))
          P <- params$P
          out <- params

        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is TRUE")
        }
      }
    }
  } else {
    stop("covariance_type can only be either 'diagonal' or 'full'.")
  }
  params$P <- P
  
  #update for concentration parameter alpha, unless it is fixed
  if (!isTRUE(params$fixed_alpha)) {
    alpha_post <- update_alpha(P, N, s1, s2)
    params$post_shape_alpha <- alpha_post[["post_shape_alpha"]]
    params$post_rate_alpha <- alpha_post[["post_rate_alpha"]]
  }

  return(seal_cache(params, X))
}
