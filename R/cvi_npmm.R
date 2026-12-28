#' Collapsed variational inference for non-parametric Bayesian mixture models
#'
#' @details The following models are supported in \code{vimixr}, listing their
#' required input arguments in \code{...} when calling \code{cvi_npmm()}: \itemize{
#'  \item \strong{Known covariance} \itemize{
#'        \item \emph{diagonal covariance} We need the following additional
#'        arguments: \describe{
#'            \item{\code{cov_data}: a non-negative diagonal matrix, representing
#'                  the covariance of the data}{}
#'            \item{\code{prior_precision_scalar_eta}: a non-negative scalar,
#'                  representing the precision prior for the DP mean parameters}{}
#'            \item{\code{post_precision_scalar_eta}: initial value for the
#'                  posterior update of precision for the DP mean parameters}{}
#'            }
#'          \item \emph{full covariance} We need the following additional
#'        arguments: \describe{
#'            \item{\code{cov_data}: a positive definite matrix, representing
#'                  the covariance of the data}{}
#'            \item{\code{prior_cov_eta}: a positive definite matrix,
#'                  representing the covariance prior for the DP mean parameters}{}
#'            \item{\code{post_cov_eta}: initial value for the
#'                  posterior update of covariance for the DP mean parameters}{}
#'            }
#'          }
#'  \item \strong{Unknown covariance (Global)} \itemize{
#'    \item \emph{diagonal covariance} We need the following additional
#'    arguments: \describe{
#'      \item{\code{prior_shape_scalar_cov}: a non-negative scalar, representing
#'            the shape parameter of Gamma prior for the precision}{}
#'      \item{\code{prior_rate_scalar_cov}: a non-negative scalar, representing
#'            the rate parameter of Gamma prior for the precision}{}
#'      \item{\code{post_shape_scalar_cov}: initial value for posterior update of
#'            precision shape parameter}{}
#'      \item{\code{post_rate_scalar_cov}: initial value for posterior update of
#'            precision rate parameter}{}
#'      \item{\code{prior_precision_scalar_eta}: a non-negative scalar,
#'            representing the precision prior for the DP mean parameters}{}
#'      \item{\code{post_precision_scalar_eta}: initial value for the
#'            posterior update of precision for the DP mean parameters}{}
#'    }
#'    \item \emph{Inverse-Wishart} We need the following additional
#'    arguments: \describe{
#'      \item{\code{prior_df_cov}: a scalar as the degree of freedom parameter
#'            of the Inverse-Wishart prior, Default value D+2}{}
#'      \item{\code{prior_scale_cov}: positive-definite matrix as the scale
#'            parameter of the Inverse-Wishart prior}{}
#'      \item{\code{post_df_cov}: initial value for the posterior update of
#'            degree of freedom}{}
#'      \item{\code{post_scale_cov}: initial value for the posterior update of
#'            scale matrix}{}
#'      \item{\code{prior_cov_eta}: a positive definite matrix,
#'            representing the covariance prior for the DP mean parameters}{}
#'      \item{\code{post_cov_eta}: initial value for the
#'            posterior update of covariance for the DP mean parameters}{}
#'    }
#'    \item \emph{Cholesky-decomposition} Precision matrix \eqn{L L^T}, with
#'    \eqn{L} lower triangular, independent Gamma priors on the squared
#'    diagonal elements and, given \eqn{L_{dd}}, Normal priors with mean
#'    \eqn{L_{dd} \mu_{0,jd}} on the off-diagonal elements \eqn{L_{jd}},
#'    \eqn{j > d}, so that \eqn{L_{jd}/L_{dd}} has prior mean
#'    \eqn{\mu_{0,jd}}. We need the following additional arguments:
#'    \describe{
#'    \item{\code{prior_shape_diag_decomp}: a non-negative scalar as the shape
#'            parameter of Gamma prior for the squared diagonal elements of
#'            the Cholesky factor}{}
#'    \item{\code{prior_rate_diag_decomp}: a non-negative scalar as the rate
#'            parameter of Gamma prior for the squared diagonal elements of
#'            the Cholesky factor}{}
#'    \item{\code{prior_var_offdiag_decomp}: a non-negative scalar as the
#'            variance parameter of Normal prior for off-diagonal elements of
#'            the Cholesky factor}{}
#'    \item{\code{prior_mean_offdiag_decomp}: optional, the prior means
#'            \eqn{\mu_0} of the ratios \eqn{L_{jd}/L_{dd}}: a scalar, a
#'            vector of length \eqn{D(D-1)/2} (the lower triangle, column by
#'            column) or a \eqn{D \times D} matrix (its lower triangle is
#'            used). Default is 0}{}
#'    \item{\code{post_shape_diag_decomp}: initial value for posterior update
#'            of the shape parameter for diagonal elements}{}
#'    \item{\code{post_rate_diag_decomp}: initial value for posterior update
#'            of the rate parameter for diagonal elements}{}
#'    \item{\code{prior_cov_eta}: a positive definite matrix,
#'            representing the covariance prior for the DP mean parameters}{}
#'    \item{\code{post_cov_eta}: initial value for the
#'            posterior update of covariance for the DP mean parameters}{}}
#'  }
#'  \item \strong{Unknown covariance (cluster-specific)} \itemize{
#'    \item \emph{Inverse Wishart} We need the following additional
#'    arguments: \describe{
#'      \item{\code{prior_df_cs_cov}: a vector representing degree of freedom
#'            parameters for each cluster-specific Inverse-Wishart prior}{}
#'      \item{\code{prior_scale_cs_cov}: an array of positive-definite matrices
#'            representing scale matrix parameters for each cluster-specific
#'            Inverse-Wishart prior}{}
#'      \item{\code{post_df_cs_cov}: initial value for posterior update of the
#'            degree of freedom parameters}{}
#'      \item{\code{post_scale_cs_cov}: initial value for posterior update of
#'            the scale matrix parameters}{}
#'      \item{\code{scaling_cov_eta}: a non-negative scaling factor for
#'            covariance matrix of the DP mean parameters}{}
#'    }
#'    \item \emph{Element-wise Gamma and Laplace prior} We need the following
#'    additional arguments: \describe{
#'      \item{\code{prior_shape_d_cs_cov}: a non-negative vector as shape
#'            parameters for cluster-specific Gamma priors of the diagonal
#'            elements}{}
#'      \item{\code{prior_rate_d_cs_cov}: a non-negative matrix as rate
#'            parameter for cluster-specific Gamma prior of the diagonal
#'            elements}{}
#'      \item{\code{prior_var_offd_cs_cov}: a non-negative vector as variance
#'            parameter for cluster-specific Laplace priors of the off-diagonal
#'            elements}{}
#'      \item{\code{post_shape_d_cs_cov}: initial value for posterior update of
#'            the diagonal shape parameters}{}
#'      \item{\code{post_rate_d_cs_cov}: initial value for posterior update of
#'            the diagonal rate parameters}{}
#'      \item{\code{post_var_offd_cs_cov}: initial value for sum, squared sum and log sum of
#'            the off-diagonal variance parameters for computation purpose, strictly positive}{}
#'      \item{\code{scaling_cov_eta}: a non-negative scaling factor for
#'            covariance matrix of the DP mean parameters}{}
#'    }
#'    \item \emph{Cholesky prior} (\code{"off-diagonal normal"}) Cluster
#'    precision matrices \eqn{L_k L_k^T}, with \eqn{L_k} lower triangular,
#'    independent Gamma priors on the squared diagonal elements and, given
#'    the diagonal, Normal priors on the off-diagonal elements of \eqn{L_k}
#'    such that \eqn{L_{k,jd}/L_{k,dd}} has prior mean \eqn{\mu_{0,jd}}.
#'    We need the following additional arguments: \describe{
#'      \item{\code{prior_shape_d_cs_cov}: a non-negative vector as shape
#'            parameters for cluster-specific Gamma priors of the squared
#'            diagonal elements}{}
#'      \item{\code{prior_rate_d_cs_cov}: a non-negative matrix as rate
#'            parameter for cluster-specific Gamma prior of the squared
#'            diagonal elements}{}
#'      \item{\code{prior_var_offd_cs_cov}: a non-negative scalar as variance
#'            parameter of the Normal priors of the off-diagonal elements}{}
#'      \item{\code{prior_mean_offd_cs_cov}: optional, the prior means
#'            \eqn{\mu_0} of the ratios \eqn{L_{k,jd}/L_{k,dd}}, the same for
#'            all clusters: a scalar, a vector of length \eqn{D(D-1)/2} or a
#'            \eqn{D \times D} matrix. Default is 0}{}
#'      \item{\code{post_shape_d_cs_cov}: initial value for posterior update of
#'            the diagonal shape parameters}{}
#'      \item{\code{post_rate_d_cs_cov}: initial value for posterior update of
#'            the diagonal rate parameters}{}
#'      \item{\code{scaling_cov_eta}: a non-negative scaling factor for
#'            covariance matrix of the DP mean parameters}{}
#'    }
#'    \item \emph{Laplace Cholesky prior} (\code{"laplace"}) Cluster
#'    precision matrices \eqn{L_k L_k^T}, with \eqn{L_k} lower triangular,
#'    independent Gamma priors on the squared diagonal elements and
#'    Laplace priors with rate \eqn{\lambda} on the off-diagonal elements of
#'    \eqn{L_k}, and a Gamma prior on \eqn{\lambda^2}. Same arguments as the
#'    Cholesky prior without \code{prior_var_offd_cs_cov}, and optionally:
#'    \describe{
#'      \item{\code{prior_shape_lambda2}, \code{prior_rate_lambda2}: shape
#'            and rate of the Gamma prior on \eqn{\lambda^2}. Default is 1
#'            and \code{1/(4 D)}, i.e. a prior mean of \eqn{4D}}{}
#'      \item{\code{laplace_lambda}: \code{"shared"} (default) for one
#'            \eqn{\lambda} for all clusters, \code{"cluster"} for one per
#'            cluster}{}
#'      \item{\code{laplace_warm_start}: if \code{TRUE} (default), the Sparse
#'            DPMM is fitted first, with sequential updates, and the Laplace
#'            model is started from its optimum; \code{prior_shape_d_cs_cov}
#'            must then be the same for all variables of a cluster. With
#'            \code{"both"}, the Laplace model is also started from the
#'            initialisations and the fit with the largest ELBO is returned.
#'            With \code{FALSE}, it is started from the initialisations}{}
#'      \item{\code{laplace_tol}: relative tolerance on the ELBO of the
#'            updates for fixed allocations. Default is 1e-6}{}
#'    }
#'    For fixed allocations, the off-diagonal variances and \eqn{\lambda^2}
#'    are updated to convergence, with SQUAREM extrapolation. Sequential
#'    updates hold the regressions of the Cholesky factors and the variances
#'    of their Laplace mixtures fixed during a sweep.
#'  }
#' }
#'
#' @param X input data as a matrix
#' @param variational_params number of clusters in the variational distribution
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
#' @param log_prob_matrix logarithm of cluster allocation probability matrix. 
#' Default is NULL
#' @param maxit maximum number of iterations. Default is 100
#' @param n_inits Number of random initialisations if log_prob_matrix and other 
#' case-specific hyperparameters are NULL. Default is 5
#' @param Seed Seeds for random initialisation; either a vector of n_inits 
#' integers or NULL. Default is NULL.
#' @param parallel Logical input for parallelisation. Default is FALSE
#' @param pca_plot Logical input for pca plot. Default is FALSE
#' @param fixed_variance covariance matrix of the data is considered known (fixed)
#' or unknown. Default is FALSE
#' @param covariance_type covariance matrix is considered diagonal or full.
#' Default is 'full'
#' @param cluster_specific_covariance covariance matrix is specific to a cluster
#' allocation or it is same over all cluster choices. Default is TRUE
#' @param variance_prior_type For unknown and full covariance matrix, choice of
#' matrix prior is either Inverse-Wishart ('IW') or Cholesky-decomposed
#' ('decomposed'). For unknown, full and cluster-specific covariance matrix,
#' choice of matrix prior is either Inverse-Wishart ('IW'), element-wise Gamma
#' and Laplace distributed ('sparse'), Cholesky factor with element-wise
#' Gamma and Normal priors ('off-diagonal normal') or Cholesky factor with
#' element-wise Gamma and Laplace priors ('laplace')
#' @param update allocation update: `"sequential"` updates the samples one at
#' a time from leave-one-out statistics, `"parallel"` updates all samples from
#' the same statistics. Default is `NULL`, i.e. `"sequential"` for the sparse
#' and laplace cluster-specific covariances and `"parallel"` otherwise (the
#' only one implemented for the other models)
#' @param fixed_alpha if `TRUE`, the DP concentration parameter alpha is fixed
#' at `prior_shape_alpha/prior_rate_alpha`; `post_shape_alpha` and
#' `post_rate_alpha` are then not used. Default is `FALSE`: alpha has a
#' Gamma prior and is updated
#' @param ... additional parameters, further details given below
#'
#' @returns `[vimixr()]` returns a `list` with the following elements:
#'   - `alpha`: posterior DP concentration parameter
#'   - `Cluster number`: number of clusters from posterior probability allocation matrix
#'   - `Cluster Proportion`: cluster proportions from posterior probability allocation matrix
#'   - `log Probability matrix`: log of posterior probability allocation matrix
#'   - `ELBO`: Optimisation of the ELBO function
#'   - `Iterations`: Number of iterations required for convergence
#'   - `PCA_viz`: A PCA `[ggplot2]` plot to visualize the clustering of data based on cluster labels
#'   - `ELBO_viz`: A line `[ggplot2]` plot to visualize the ELBO optimisation
#'   - `Model_selection`: for the Laplace model with `laplace_warm_start`, the
#'   start (`"initialisation"` or `"diagonal optimum"`) and final ELBO of each
#'   fit
#'   - `Empirical_Bayes_estimates`: values of the heuristic [eBa0()] for each
#'   initialisation, when the Gamma priors of the Sparse DPMM are not given
#'
#'
#' @importFrom Rfast rowsums colsums spdinv eachrow eachcol.apply Diag.fill  Diag.matrix
#' @importFrom ggplot2 ggplot aes geom_point geom_line labs theme_minimal
#' @importFrom rlang .data
#' @importFrom stats prcomp
#' @importFrom irlba prcomp_irlba
#' @importFrom parallel detectCores makeCluster stopCluster clusterExport
#' @importFrom utils tail
#'
#' @export
#'
#' @examples
#'
#' X <- rbind(matrix(rnorm(100, m=0, sd=0.5), ncol=2),
#'            matrix(rnorm(100, m=3, sd=0.5), ncol=2))
#'
#' #for fixed-diagonal
#' res <- cvi_npmm(X, variational_params = 20, prior_shape_alpha = 0.001,
#'          prior_rate_alpha = 0.001, post_shape_alpha = 0.001,
#'          post_rate_alpha = 0.001, prior_mean_eta = matrix(0, 1, ncol(X)),
#'          post_mean_eta = matrix(0.001, 20, ncol(X)),
#'          log_prob_matrix = t(apply(matrix(-3, nrow(X), 20), 1,
#'                              function(x){x/sum(x)})), maxit = 100,
#'          fixed_variance = TRUE, covariance_type = "diagonal",
#'          prior_precision_scalar_eta = 0.001,
#'          post_precision_scalar_eta = matrix(0.001, 20, 1),
#'          cov_data = diag(ncol(X)))
#'  summary(res)
#'  plot(res)
#'

cvi_npmm <- function(X, variational_params,
                     prior_shape_alpha, prior_rate_alpha,
                     post_shape_alpha, post_rate_alpha,
                     prior_mean_eta, post_mean_eta,
                     log_prob_matrix = NULL,
                     maxit = 100,
                     n_inits = 5,
                     Seed = NULL,
                     parallel = FALSE,
                     pca_plot = FALSE,
                     covariance_type="full", fixed_variance=FALSE,
                     cluster_specific_covariance=TRUE,
                     variance_prior_type=c("IW", "decomposed", "sparse",
                                           "off-diagonal normal",
                                           "laplace"),
                     update = NULL,
                     fixed_alpha = FALSE,
                     ...
                     ){
  N <- nrow(X)
  D <- ncol(X)
  T0 <- variational_params
  varargs <- list(...)
  
  #if multi-initialisation is required
  need_random_logP <- is.null(log_prob_matrix)
  sparse_case <- (covariance_type == "full" && !fixed_variance &&
                    cluster_specific_covariance &&
                    variance_prior_type == "sparse")
  sequential_case <- sparse_case ||
    (covariance_type == "full" && !fixed_variance &&
       cluster_specific_covariance && variance_prior_type[1] == "laplace")
  if (is.null(update)) {
    if (sequential_case) {
      update <- "sequential"
    } else {
      update <- "parallel"
    }
  }
  update <- match.arg(update, c("sequential", "parallel"))
  if (update == "sequential" && !sequential_case) {
    stop("sequential updates are only implemented for the sparse ",
         "and laplace cluster-specific covariances")
  }
  if (variance_prior_type[1] == "laplace") {
    if (is.null(varargs$prior_shape_lambda2)) {
      varargs$prior_shape_lambda2 <- 1
    }
    if (is.null(varargs$prior_rate_lambda2)) {
      varargs$prior_rate_lambda2 <- 1/(4*D)
    }
    varargs$laplace_lambda <- match.arg(varargs$laplace_lambda,
                                        c("shared", "cluster"))
  }
  laplace_warm_start <- covariance_type == "full" && !fixed_variance &&
    cluster_specific_covariance && variance_prior_type[1] == "laplace" &&
    !isFALSE(varargs$laplace_warm_start) &&
    !is.null(varargs$prior_shape_d_cs_cov) &&
    !is.null(varargs$prior_rate_d_cs_cov) &&
    !is.null(varargs$post_shape_d_cs_cov) &&
    !is.null(varargs$post_rate_d_cs_cov)
  laplace_both_starts <- laplace_warm_start &&
    identical(varargs$laplace_warm_start, "both")
  if (laplace_warm_start) {
    a0_cs <- chol_ng_expand(varargs$prior_shape_d_cs_cov, T0, D)
    if (any(a0_cs != a0_cs[, 1])) {
      stop("'laplace_warm_start' requires 'prior_shape_d_cs_cov' to be the ",
           "same for all variables of a cluster")
    }
    diag_priors <- list(
      "prior_shape_d_cs_cov" = matrix(a0_cs[, 1], 1, T0),
      "prior_rate_d_cs_cov" = chol_ng_expand(varargs$prior_rate_d_cs_cov, T0, D))
    diag_varargs <- varargs
    diag_varargs$post_shape_d_cs_cov <- matrix(
      chol_ng_expand(varargs$post_shape_d_cs_cov, T0, D)[, 1], 1, T0)
    diag_varargs$post_rate_d_cs_cov <- chol_ng_expand(
      varargs$post_rate_d_cs_cov, T0, D)
    #off-diagonal Laplace arguments of the sparse model, if not given
    if (is.null(diag_varargs$prior_var_offd_cs_cov)) {
      diag_varargs$prior_var_offd_cs_cov <- 1000
    }
    if (is.null(diag_varargs$post_var_offd_cs_cov)) {
      diag_varargs$post_var_offd_cs_cov <- matrix(0.001, T0, 3)
    }
  }
  if (variance_prior_type[1] == "decomposed" &&
      (!is.null(varargs$post_mean_offdiag_decomp) ||
       !is.null(varargs$post_var_offdiag_decomp))) {
    message("'post_mean_offdiag_decomp' and 'post_var_offdiag_decomp' are ",
            "not used: the off-diagonal elements are initialized at their prior")
  }
  if (variance_prior_type[1] == "off-diagonal normal" &&
      !is.null(varargs$post_mean_offd_cs_cov)) {
    message("'post_mean_offd_cs_cov' is not used: the off-diagonal elements ",
            "are initialized at their prior")
  }
  need_random_priors <- sparse_case && (is.null(varargs$prior_shape_d_cs_cov) || is.null(varargs$prior_rate_d_cs_cov))
  effective_n_inits <- if (need_random_logP || need_random_priors) n_inits else 1L
  
  #vector of seeds if random generalisation required
  if (need_random_logP || need_random_priors){
    if (length(Seed)==0) Seed <- sample.int(1e+7, n_inits, replace = FALSE)
  } else {
    Seed = "No random initialisation used"
  }
  
  # Unified list of inputs as configs
  empBayes_values <- rep(0, effective_n_inits)
  configs <- vector("list", effective_n_inits)
  for (i in 1:effective_n_inits){
    seed0 <- Seed[i]
    config_i <- list()
    if (need_random_logP) {
      logP <- generate_log_prob(N, T0, seed0)
    } else {
      logP <- log_prob_matrix
    }
    config_i$log_prob_matrix <- logP
    if (need_random_priors) {
      cs_priors <- eBa0(logP, X)
      empBayes_values[i] <- cs_priors
      config_i$prior_shape_d_cs_cov <- matrix(cs_priors, 1, T0)
      config_i$prior_rate_d_cs_cov <- matrix(cs_priors, T0, D)
    } else {
      config_i$prior_shape_d_cs_cov <- varargs$prior_shape_d_cs_cov
      config_i$prior_rate_d_cs_cov <- varargs$prior_rate_d_cs_cov
    }
    
    configs[[i]] <- config_i
  }
  
  #wrapping the cvi function
  fit_one <- function(config, prior_type, update_type = update,
                      va = varargs) {
    return(run_single(config,
                      X = X, N = N, D = D, T0 = T0,
                      prior_shape_alpha = prior_shape_alpha,
                      prior_rate_alpha = prior_rate_alpha,
                      post_shape_alpha = post_shape_alpha,
                      post_rate_alpha = post_rate_alpha,
                      prior_mean_eta = prior_mean_eta,
                      post_mean_eta = post_mean_eta,
                      fixed_variance = fixed_variance,
                      covariance_type = covariance_type,
                      cluster_specific_covariance = cluster_specific_covariance,
                      variance_prior_type = prior_type,
                      maxit = maxit,
                      varargs = va,
                      update = update_type,
                      fixed_alpha = fixed_alpha))
  }
  #Laplace model: diagonal model first, then Laplace model from its optimum
  cvi_wrapper <- function(config) {
    if (laplace_warm_start) {
      diag_config <- config
      diag_config[names(diag_priors)] <- diag_priors
      diag_fit <- fit_one(diag_config, "sparse", "sequential", diag_varargs)
      config$log_prob_matrix <- diag_fit$posterior[["log Probability matrix"]]
      out <- fit_one(config, "laplace")
      out$model <- "laplace"
      out$start <- "diagonal optimum"
      return(out)
    }
    return(fit_one(config, variance_prior_type))
  }
  laplace_cold_wrapper <- function(config) {
    out <- fit_one(config, "laplace")
    out$model <- "laplace"
    out$start <- "initialisation"
    return(out)
  }
  apply_fits <- function(inputs, FUN) {
    if (length(inputs) > 1 && parallel &&
        requireNamespace("pbapply", quietly = TRUE)) {
      n_cores <- parallel::detectCores()
      if (.Platform$OS.type == "unix") {
        return(pbapply::pblapply(inputs, FUN, cl = n_cores))
      }
      n_cores <- max(1, n_cores - 1)
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterExport(cl, varlist = ls(environment(FUN)),
                              envir = environment(FUN))
      return(pbapply::pblapply(inputs, FUN, cl = cl))
    }
    return(lapply(inputs, FUN))
  }
  results <- apply_fits(configs, cvi_wrapper)
  init_idx <- seq_along(results)
  if (laplace_both_starts) {
    n_warm <- length(results)
    results <- c(results, apply_fits(configs, laplace_cold_wrapper))
    init_idx <- rep(seq_len(n_warm), 2)
  }

  # Select the initialisation (and the model) with the largest ELBO
  final_elbos <- vapply(results, FUN = function(out) {
    return(sum(utils::tail(out$optimisation$ELBO, 1)[[1]]))
  }, FUN.VALUE = numeric(1))
  best_idx <- which.max(final_elbos)
  best_result <- results[[best_idx]]
  if (effective_n_inits > 1){
    best_result$index <- init_idx[best_idx]
  }
  if (laplace_warm_start) {
    best_result$Model_selection <- data.frame(
      "init" = init_idx,
      "model" = vapply(results, FUN = function(out) {
        return(out$model)
      }, FUN.VALUE = character(1)),
      "start" = vapply(results, FUN = function(out) {
        return(out$start)
      }, FUN.VALUE = character(1)),
      "ELBO" = final_elbos)
  }
  best_result$model <- NULL
  best_result$start <- NULL
  # Extract data for plots
  posterior <- best_result$posterior
  optimisation <- best_result$optimisation
  clustering <- apply(posterior[["log Probability matrix"]], 1, which.max)
  
  # PCA plot
  if (pca_plot == TRUE){
    if (ncol(X)==2){
      pca <- stats::prcomp(X)
      var_explained <- pca$sdev^2 / sum(pca$sdev^2)
    } else {
      pca <- irlba::prcomp_irlba(X,2)
      var_explained <- pca$sdev^2 / pca$totalvar
    }
    pc1_pct <- round(var_explained[1] * 100, 2)
    pc2_pct <- round(var_explained[2] * 100, 2)
    #the plot
    pca_df <- data.frame("PC1" = pca$x[,1], "PC2" = pca$x[,2], "Cluster" = as.factor(clustering))
    ggplot_pca <- ggplot2::ggplot(pca_df, ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data$Cluster, shape = .data$Cluster)) +
      ggplot2::geom_point(size = 3, alpha = 0.8) +
      ggplot2::labs(title = "PCA projection of SparseDPMM clusters", 
                    x = paste0("PC 1 (", pc1_pct, "%)"), 
                    y = paste0("PC 2 (", pc2_pct, "%)")) +
      ggplot2::theme_minimal()
    
    best_result$PCA_viz <- ggplot_pca
  }
  
  # ELBO plot
  Elbo <- unlist(lapply(optimisation$ELBO[-1], sum))
  Elbo_df <- data.frame(x = 1:length(Elbo), y = Elbo)
  ggplot_ELBO <- ggplot2::ggplot(Elbo_df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_line() +
    ggplot2::labs(title = "ELBO Optimisation", x = "Iterations", y = "ELBO") +
    ggplot2::theme_minimal()
  
  best_result$ELBO_viz <- ggplot_ELBO
  
  #Attach seeds used for reproducibility
  best_result$Seed_used <- Seed
  
  #Attach the empirical Bayes based output for a0 hyper-parameter of Sparse DPMM
  if (need_random_priors) {
    best_result$Empirical_Bayes_estimates <- empBayes_values
  }
  
  class(best_result) <- "CVIoutput" 
  return(best_result)  
}

