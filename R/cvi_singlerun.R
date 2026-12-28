#' CVI implementation for one set of initial parameters
#'
#' @param config List of inputs that are generated if not user-provided
#' @param X the data matrix
#' @param N samples of X
#' @param D dimensions of X
#' @param T0 variational clusters
#' @param prior_shape_alpha shape parameter of Gamma prior for the DP
#' concentration parameter alpha. Default is 0.001
#' @param prior_rate_alpha rate parameter of Gamma prior for the DP
#' concentration parameter alpha. Default is 0.001
#' @param post_shape_alpha initial value for posterior update of shape parameter
#' for alpha. Default is 0.001
#' @param post_rate_alpha initial value for posterior update of ratee parameter
#' for alpha. Default is 0.001
#' @param prior_mean_eta mean vector of MVN prior for the DP mean parameters.
#' Default is zero vector
#' @param post_mean_eta initial value of posterior update for the DP mean
#' parameter
#' @param fixed_variance covariance matrix of the data is considered known (fixed)
#' or unknown.
#' @param covariance_type covariance matrix is considered diagonal or full.
#' @param cluster_specific_covariance covariance matrix is specific to a cluster
#' allocation or it is same over all cluster choices.
#' @param variance_prior_type For unknown and full covariance matrix, choice of
#' matrix prior is either Inverse-Wishart ('IW') or Cholesky-decomposed
#' ('decomposed'). For unknown, full and cluster-specific covariance matrix,
#' choice of matrix prior is either Inverse-Wishart ('IW'), Cholesky factor
#' with element-wise Gamma and Laplace priors ('sparse') or Cholesky factor
#' with element-wise Gamma and Normal priors ('off-diagonal normal')
#' @param maxit Maximum number of iterations for variational updates
#' @param varargs List of case specific parameters
#' @param update allocation update, either `"parallel"` or `"sequential"`
#' @param fixed_alpha if `TRUE`, the DP concentration parameter alpha is fixed
#' at `prior_shape_alpha/prior_rate_alpha` instead of being updated
#'
#' @return a `list` with the following elements:
#'   - `alpha`: posterior DP concentration parameter
#'   - `Cluster number`: number of clusters from posterior probability allocation matrix
#'   - `Cluster Proportion`: cluster proportions from posterior probability allocation matrix
#'   - `log Probability matrix`: log of posterior probability allocation matrix
#'   - `ELBO`: Optimisation of the ELBO function
#'   - `Iterations`: Number of iterations required for convergence
#'   
#' @export
run_single <- function(config, X, N, D, T0, prior_shape_alpha, prior_rate_alpha,
                       post_shape_alpha, post_rate_alpha, 
                       prior_mean_eta, post_mean_eta,
                       fixed_variance, covariance_type, 
                       cluster_specific_covariance,
                       variance_prior_type, maxit, varargs, update = "parallel",
                       fixed_alpha = FALSE){
  params <- list()
  inverts <- list()
  
  params$N <- N 
  params$D <- D
  params$T0 <- T0
  params$prior_mean_eta <- prior_mean_eta
  params$prior_shape_alpha <- prior_shape_alpha
  params$prior_rate_alpha <- prior_rate_alpha
  params$post_shape_alpha <- post_shape_alpha
  params$post_rate_alpha <- post_rate_alpha
  params$fixed_alpha <- fixed_alpha
  if (fixed_alpha) {
    #alpha = prior_shape_alpha/prior_rate_alpha, reported as such
    params$post_shape_alpha <- prior_shape_alpha
    params$post_rate_alpha <- prior_rate_alpha
  }
  params$post_mean_eta <- post_mean_eta
  
  #log-probability matrix based on input
  params$log_prob_matrix <- config$log_prob_matrix
  params$P <- t(apply(exp(params$log_prob_matrix), 1, function(x){x/sum(x)}))
  RP <- Rfast::colsums(params$P)
  
  #updating the parameter list based on the conditions
  if(covariance_type == "diagonal") {
    
    if(fixed_variance) {
      params$prior_precision_scalar_eta <- varargs$prior_precision_scalar_eta
      params$post_precision_scalar_eta <- varargs$post_precision_scalar_eta
      params$cov_data <- varargs$cov_data
      params_check(params, fixed_variance, covariance_type,
                   cluster_specific_covariance,
                   variance_prior_type)
      
      C00 <- diag(D)/varargs$prior_precision_scalar_eta #covariance of DP mean parameters
      inverts[["inv_C0"]] <- spd_inv(varargs$cov_data)
      inverts[["inv_C00"]] <- spd_inv(C00)
      
    } else {
      params$prior_shape_scalar_cov <- varargs$prior_shape_scalar_cov
      params$prior_rate_scalar_cov <- varargs$prior_rate_scalar_cov
      params$post_shape_scalar_cov <- varargs$post_shape_scalar_cov
      params$post_rate_scalar_cov <- varargs$post_rate_scalar_cov
      params$post_precision_scalar_eta <- varargs$post_precision_scalar_eta
      params$prior_precision_scalar_eta <- varargs$prior_precision_scalar_eta
      params_check(params, fixed_variance, covariance_type,
                   cluster_specific_covariance,
                   variance_prior_type)
      
      C00 <- diag(D)/varargs$prior_precision_scalar_eta #covariance of DP mean parameters
      inverts[["inv_C00"]] <- spd_inv(C00)
      
    }
    
  } else if(covariance_type == "full") {
    
    if(fixed_variance) {
      params$post_cov_eta <- varargs$post_cov_eta
      params$cov_data <- varargs$cov_data
      params$prior_cov_eta <- varargs$prior_cov_eta
      params_check(params, fixed_variance, covariance_type,
                   cluster_specific_covariance,
                   variance_prior_type)
      
      inverts[["inv_C0"]] <- spd_inv(varargs$cov_data)
      inverts[["inv_C00"]] <- spd_inv(varargs$prior_cov_eta)
      
      
    } else {
      if(!cluster_specific_covariance) {
        if(variance_prior_type == "IW"){
          params$prior_df_cov <- varargs$prior_df_cov
          params$prior_scale_cov <- varargs$prior_scale_cov
          params$post_df_cov <- varargs$post_df_cov
          params$post_scale_cov <- varargs$post_scale_cov
          params$post_cov_eta <- varargs$post_cov_eta
          params$prior_cov_eta <- varargs$prior_cov_eta
          params_check(params, fixed_variance, covariance_type,
                       cluster_specific_covariance,
                       variance_prior_type)
          
          inverts[["inv_V0"]] <- spd_inv(varargs$prior_scale_cov)
          inverts[["inv_C00"]] <- spd_inv(varargs$prior_cov_eta)
          
          
        } else if (variance_prior_type == "decomposed"){
          params$prior_shape_diag_decomp <- varargs$prior_shape_diag_decomp
          params$prior_rate_diag_decomp <- varargs$prior_rate_diag_decomp
          params$prior_var_offdiag_decomp <- varargs$prior_var_offdiag_decomp
          params$post_shape_diag_decomp <- varargs$post_shape_diag_decomp
          params$post_rate_diag_decomp <- varargs$post_rate_diag_decomp
          params$post_cov_eta <- varargs$post_cov_eta
          params$prior_cov_eta <- varargs$prior_cov_eta
          params_check(params, fixed_variance, covariance_type,
                       cluster_specific_covariance,
                       variance_prior_type)
          #prior means of L[j,d]/L[d,d]; NULL when they are all 0
          params$prior_mean_offdiag_decomp <- chol_ng_mean(
            varargs$prior_mean_offdiag_decomp, D)
          params$post_shape_diag_decomp <- matrix(
            rep_len(c(params$post_shape_diag_decomp), D), nrow = 1)
          params$post_rate_diag_decomp <- matrix(
            rep_len(c(params$post_rate_diag_decomp), D), nrow = 1)
          #off-diagonal elements initialized at their prior
          params$post_scale_offdiag_decomp <- diag(
            1/params$prior_var_offdiag_decomp, D)
          
          inverts[["inv_C00"]] <- spd_inv(varargs$prior_cov_eta)
          
          
        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is FALSE")
        }
        
      }else{
        if(variance_prior_type == "IW"){
          params$prior_df_cs_cov <- varargs$prior_df_cs_cov
          params$prior_scale_cs_cov <- varargs$prior_scale_cs_cov
          params$post_df_cs_cov <- varargs$post_df_cs_cov
          params$post_scale_cs_cov <- varargs$post_scale_cs_cov
          params$scaling_cov_eta <- varargs$scaling_cov_eta
          params_check(params, fixed_variance, covariance_type,
                       cluster_specific_covariance,
                       variance_prior_type)
          
          
        } else if (variance_prior_type == "off-diagonal normal"){
          params$prior_shape_d_cs_cov <- varargs$prior_shape_d_cs_cov
          params$prior_rate_d_cs_cov <- varargs$prior_rate_d_cs_cov
          params$prior_var_offd_cs_cov <- varargs$prior_var_offd_cs_cov
          params$post_shape_d_cs_cov <- varargs$post_shape_d_cs_cov
          params$post_rate_d_cs_cov <- varargs$post_rate_d_cs_cov
          params$scaling_cov_eta <- varargs$scaling_cov_eta
          params_check(params, fixed_variance, covariance_type,
                       cluster_specific_covariance,
                       variance_prior_type)
          #prior means of L[j,d]/L[d,d]; NULL when they are all 0
          params$prior_mean_offd_cs_cov <- chol_ng_mean(
            varargs$prior_mean_offd_cs_cov, D)
          params$post_shape_d_cs_cov <- chol_ng_expand(
            params$post_shape_d_cs_cov, T0, D)
          params$post_rate_d_cs_cov <- chol_ng_expand(
            params$post_rate_d_cs_cov, T0, D)
          #off-diagonal elements initialized at their prior
          params$post_scale_offd_cs_cov <- array(
            diag(1/params$prior_var_offd_cs_cov, D), c(D, D, T0))


        } else if (variance_prior_type == "sparse"){
          #precisions L L' with Gamma priors on the squared diagonal and
          #Laplace priors on the off-diagonal elements of L
          params$prior_shape_d_cs_cov <- config$prior_shape_d_cs_cov
          params$prior_rate_d_cs_cov <- config$prior_rate_d_cs_cov
          params$post_shape_d_cs_cov <- varargs$post_shape_d_cs_cov
          params$post_rate_d_cs_cov <- varargs$post_rate_d_cs_cov
          #scale c0 of the Laplace priors of the off-diagonal elements
          params$prior_var_offd_cs_cov <- varargs$prior_var_offd_cs_cov
          params$scaling_cov_eta <- varargs$scaling_cov_eta
          params_check(params, fixed_variance, covariance_type,
                       cluster_specific_covariance,
                       variance_prior_type)
          params$post_shape_d_cs_cov <- chol_ng_expand(
            params$post_shape_d_cs_cov, T0, D)
          params$post_rate_d_cs_cov <- chol_ng_expand(
            params$post_rate_d_cs_cov, T0, D)
          #off-diagonal elements initialized with zero means and precisions
          #lambda^2 = 1/c0^2
          params$post_offd_mean_cs_cov <- array(0, c(D, D, T0))
          params$post_offd_prec_cs_cov <- laplace_init_prec_cpp(D,
                                                                laplace_lambda2(params))
          #relative tolerance of the inner updates for fixed allocations
          params$laplace_tol <- if (is.null(varargs$laplace_tol)) 1e-6 else
            varargs$laplace_tol
          params$laplace_kernel_steps <- 0
          params$laplace_variance_steps <- 0


        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is TRUE")
        }
      }
      
    }
  } else {
    stop("covariance_type can only be either 'diagonal' or 'full'.")
  }
  
  #store the output of ELBO function for every iteration of updates
  #fixed quantities of the ELBO and of the global scatter matrices, computed
  #once instead of at every iteration
  if (!is.null(inverts[["inv_C0"]])) {
    inverts[["logdet_inv_C0"]] <- c(determinant(inverts[["inv_C0"]],
                                                logarithm = TRUE)$modulus)
  }
  if (covariance_type == "diagonal" && !fixed_variance) {
    inverts[["x2"]] <- Rfast::rowsums(X^2)
  }
  if (!is.null(inverts[["inv_V0"]])) {
    inverts[["logdet_inv_V0"]] <- c(determinant(inverts[["inv_V0"]],
                                                logarithm = TRUE)$modulus)
  }
  if (covariance_type == "full" && !is.null(varargs$prior_cov_eta)) {
    inverts[["logdet_C00"]] <- c(determinant(varargs$prior_cov_eta,
                                             logarithm = TRUE)$modulus)
  }
  if (covariance_type == "full" && !fixed_variance &&
      cluster_specific_covariance && variance_prior_type == "IW") {
    V0 <- as.matrix(params$prior_scale_cs_cov)
    inverts[["logdet_V0"]] <- if (all(diag(V0) > 0) &&
                                  is_diagonal_cpp(matrix(as.double(V0), D, D))) {
      #a diagonal matrix: the sum of the logs of its diagonal, as from its LU
      #factors in determinant()
      s <- 0
      for (v in diag(V0)) s <- s + log(v)
      s
    } else c(determinant(V0, logarithm = TRUE)$modulus)
  }
  if (covariance_type == "full" && !fixed_variance &&
      !cluster_specific_covariance) {
    g <- global_crossprod(X, inverts)
    inverts[["Xbar"]] <- g$Xbar
    inverts[["XtXc"]] <- g$XtXc
  }

  elbo_values <- vector("list", maxit + 1)
  elbo_values[[1]] <- ELBO_function(fixed_variance, covariance_type,
                                    cluster_specific_covariance,
                                    variance_prior_type, X, inverts, params)
  
  for (m in 1:maxit){
    
    if (update == "sequential") {
      updated_params <- laplace_sequential_update(X, params)
    } else {
      updated_params <- CVI_update_function(fixed_variance, covariance_type,
                                            cluster_specific_covariance,
                                            variance_prior_type,
                                            X, inverts, params)
    }
    
    params <- updated_params
    elbo_values[[m+1]] <- ELBO_function(fixed_variance, covariance_type,
                                        cluster_specific_covariance,
                                        variance_prior_type, X, inverts, params)
    e_new <- sum(elbo_values[[m + 1]])
    if (abs(sum(elbo_values[[m]]) - e_new) < 1e-6*abs(e_new)) {
      break
    }
    
    if (m > 3) {
      if (abs(e_new - sum(elbo_values[[m-2]])) < 1e-6*abs(e_new) ||
          abs(e_new - sum(elbo_values[[m-1]])) < 1e-6*abs(e_new)) {
        
        message("Stopping: ELBO oscillating or stuck.")
        break
      }
    }
    message("outer loop: ", m,"\n", elbo_values[[m + 1]], '\n', sep="")
  }
  elbo_values <- elbo_values[seq_len(m + 1)]
  W1 <- params$post_shape_alpha
  W2 <- params$post_rate_alpha
  Plog <- params$log_prob_matrix
  
  alpha0 <- W1/W2 #posterior concentration parameter
  clustering <- apply(Plog, MARGIN = 1, FUN=which.max)
  clust <- table(clustering) #clusters with proportions
  clustnum <- length(unique(clustering)) #number of clusters
  
  post_distribution = list()
  L1 <- params$post_mean_eta
  
  if(covariance_type == "diagonal") {
    
    if(fixed_variance) {
      L2 <- params$post_precision_scalar_eta
      
      post_distribution[["Mean"]] = L1/c(L2)
      
    } else {
      G1 <- params$post_shape_scalar_cov
      G2 <- params$post_rate_scalar_cov
      L2 <- params$post_precision_scalar_eta <- varargs$post_precision_scalar_eta
      
      post_distribution[["Mean"]] = L1/c(L2)
      post_distribution[["Precision"]] = (G1/G2)*diag(D)
      #G2/G1 instead of G1/G2 because prior on the precision diagonal scalar
    }
    
  } else if(covariance_type == "full") {
    
    if(fixed_variance) {
      L2 <- params$post_cov_eta
      L21 <- matrix(0, nrow = T0, ncol = D)
      for (i in 1:T0){
        L21[i,] = mat_mult(L1[i,, drop = FALSE], L2[,,i])
      }
      
      post_distribution[["Mean"]] = L21
      
    } else {
      if(!cluster_specific_covariance) {
        if(variance_prior_type == "IW"){
          nu <- params$post_df_cov
          V <- params$post_scale_cov
          L2 <- params$post_cov_eta
          
          L21 <- matrix(0, nrow = T0, ncol = D)
          for (i in 1:T0){
            L21[i,] = mat_mult(L1[i,, drop = FALSE], L2[,,i])
          }
          
          post_distribution[["Mean"]] = L21
          post_distribution[["Precision"]] = nu*V
          
        } else if (variance_prior_type == "decomposed"){
          L2 <- params$post_cov_eta
          #expected inverse of C0; covariance matrix of data
          inv_C0 <- chol_ng_moments(params$post_scale_offdiag_decomp,
                                    c(params$post_shape_diag_decomp),
                                    c(params$post_rate_diag_decomp),
                                    mu0 = params$prior_mean_offdiag_decomp,
                                    c0 = params$prior_var_offdiag_decomp)$E_Lambda

          L21 <- matrix(0, nrow = T0, ncol = D)
          for (i in 1:T0){
            L21[i,] = mat_mult(L1[i,, drop = FALSE], L2[,,i])
          }

          post_distribution[["Mean"]] = L21
          post_distribution[["Precision"]] = inv_C0
          
        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is FALSE")
        }
        
      }else{
        if(variance_prior_type == "IW"){
          nu1 <- params$post_df_cs_cov
          V1 <- params$post_scale_cs_cov
          
          V1_inv <- iw_inverse_all(X, params)
          #expectation of inverse of data covariance matrix
          inv_C0 <- sweep_3D(V1_inv, nu1, c(D, D, T0))
          
          post_distribution[["Mean"]] = L1
          post_distribution[["Precision_cs"]] = inv_C0
          
        } else if (variance_prior_type == "off-diagonal normal"){
          #expectation of the cluster precision matrices
          inv_C0 <- array(0, c(D, D, T0))
          #from the factors saved with the kernel quantities of the last
          #update for the clusters with few samples, if they are still those
          #of params
          st <- kernel_cache(params, "off-diagonal normal", X)
          for (i in 1:T0){
            lr <- if (is.null(st$lowrank)) NULL else st$lowrank[[i]]
            inv_C0[,,i] <- if (!is.null(lr)) {
              chol_ng_lowrank_lambda_cpp(lr$Z, lr$g, lr$w,
                                         params$prior_var_offd_cs_cov,
                                         vmx_threads(), vmx_blas())
            } else {
              chol_ng_moments(params$post_scale_offd_cs_cov[,,i],
                              params$post_shape_d_cs_cov[i,],
                              params$post_rate_d_cs_cov[i,],
                              mu0 = params$prior_mean_offd_cs_cov,
                              c0 = params$prior_var_offd_cs_cov)$E_Lambda
            }
          }

          post_distribution[["Mean"]] = L1
          post_distribution[["Precision_cs"]] = inv_C0

        } else if (variance_prior_type == "sparse"){
          #expectation of the cluster precision matrices
          #as laplace_moments()$E_Lambda for each cluster, in C++
          inv_C0 <- laplace_precision_all_cpp(params$post_offd_mean_cs_cov,
                                              params$post_offd_prec_cs_cov,
                                              chol_ng_expand(params$post_shape_d_cs_cov, T0, D),
                                              params$post_rate_d_cs_cov,
                                              vmx_threads(), vmx_blas())

          post_distribution[["Mean"]] = L1
          post_distribution[["Precision_cs"]] = inv_C0

        } else {
          stop("'variance_prior_type' can only be either 'IW' or 'decomposed'
               when 'cluster_specific_covariance' is TRUE")
        }
      }
      
    }
  } else {
    stop("covariance_type can only be either 'diagonal' or 'full'.")
  }
  
  
  posterior <- c(list("alpha" = alpha0, "Cluster number" = clustnum,
                      "Cluster Proportion" = clust,
                      "log Probability matrix" = Plog), post_distribution)
  logBayes <- as.list(elbo_values[length(elbo_values)])$e_data - 
    as.list(elbo_values[1])$e_data
  optimisation <- list("ELBO" = elbo_values,
                       "Iterations" = (length(elbo_values)-1),
                       "logBF" = logBayes)
  if (!is.null(params$laplace_kernel_steps)) {
    optimisation$Kernel_steps <- params$laplace_kernel_steps
    optimisation$Variance_steps <- params$laplace_variance_steps
  }
  
  output <-  list("posterior" = posterior, "optimisation" = optimisation)
  class(output) <- "CVIoutput_partial"
  
  return(output)
}
