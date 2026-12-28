#' Collapsed stick-breaking term of the allocation update
#'
#' @param P allocation probability matrix (N x T0)
#' @param ea expected value of the DP concentration alpha
#' @param va variance of alpha (0 when alpha is fixed)
#'
#' @return a N x T0 matrix of log-weights for the allocation update
#'
#' @keywords internal
#' @noRd
stick_breaking_term <- function(P, ea, va){
  full_eni <- Rfast::colsums(P)
  full_vni <- Rfast::colsums(P * (1 - P))
  full_enj <- cum_clustprop(P)
  full_vnj <- cum_clustprop_var(P)
  row_T <- Rfast::rowsums(P)
  return(stick_breaking_rows(P, full_eni, full_vni, full_enj, full_vnj, row_T,
                             ea, va))
}


#' Moments of the DP concentration alpha used by the updates and the ELBO
#'
#' With `params$fixed_alpha = TRUE`, alpha is fixed at
#' `prior_shape_alpha/prior_rate_alpha`: its variance is 0 and its log is
#' known. Otherwise alpha follows its variational Gamma posterior.
#'
#' @param params a list of required arguments
#'
#' @return a list with `mean`, `var` and `log` (expected log) of alpha
#'
#' @keywords internal
#' @noRd
alpha_moments <- function(params){
  if (isTRUE(params$fixed_alpha)) {
    alpha <- params$prior_shape_alpha/params$prior_rate_alpha
    return(list("mean" = alpha, "var" = 0, "log" = log(alpha)))
  }
  W1 <- params$post_shape_alpha
  W2 <- params$post_rate_alpha
  return(list("mean" = W1/W2, "var" = W1/W2^2, "log" = digamma(W1) - log(W2)))
}


#' Update of the variational Gamma posterior of the DP concentration alpha
#'
#' @param P allocation probability matrix (N x T0)
#' @param N number of samples
#' @param s1 prior shape parameter of alpha
#' @param s2 prior rate parameter of alpha
#'
#' @return a list with `post_shape_alpha` and `post_rate_alpha`
#'
#' @keywords internal
#' @noRd
update_alpha <- function(P, N, s1, s2){
  C0sum <- Rfast::colsums(P)
  index <- which(C0sum >= 1)
  l0 <- max(index)
  #update of the shape parameter of alpha
  W1 <- s1 + l0 - 1
  #update of the rate parameter of alpha
  alpha0 <- l0/log(N)
  if (l0 > 1){
    a_eni <- Rfast::colsums(P[,1:l0])
    a_vni <- Rfast::colsums(P[,1:l0]*(1-P[,1:l0]))
    a_enj <- cum_clustprop(P[,1:l0])
    a_vnj <- cum_clustprop_var(P[,1:l0])
    #variance of the number of samples in clusters k and above
    a_vge <- c(0, a_vnj)[1:(l0 - 1)]
    W20 <- log(alpha0 + a_eni[1:(l0 - 1)] + a_enj[1:(l0 - 1)]) -
      0.5*a_vge/((alpha0 + a_eni[1:(l0 - 1)] + a_enj[1:(l0 - 1)])^2) -
      log(alpha0 + a_enj[1:(l0 - 1)]) +
      0.5*a_vnj[1:(l0 - 1)]/((alpha0 + a_enj[1:(l0 - 1)])^2)
    W21 <- log(alpha0 + a_eni[l0]) - 0.5*a_vni[l0]/((alpha0 + a_eni[l0])^2) -
      log(alpha0)
    W2f <- sum(W20) + W21
  } else {
    W2f <- log(alpha0 + sum(P[,l0])) -
      0.5*sum(P[,l0]*(1-P[,l0]))/((alpha0 + sum(P[,l0]))^2) - log(alpha0)
  }
  W2 <- s2  + W2f
  return(list("post_shape_alpha" = W1, "post_rate_alpha" = W2))
}


#' ELBO terms of the DP concentration and of the collapsed allocations
#'
#' @param params a list of required arguments
#'
#' @return a list with `e_alpha`, `e_alloc`, `e_alpha_post` and `e_alloc_post`
#'
#' @keywords internal
#' @noRd
elbo_dp_terms <- function(params){
  T0 <- params$T0
  s1 <- params$prior_shape_alpha #shape1 parameter for alpha prior
  s2 <- params$prior_rate_alpha #shape2 parameter for alpha prior
  W1 <- params$post_shape_alpha #posterior shape1 parameter for alpha
  W2 <- params$post_rate_alpha #posterior shape2 parameter for alpha
  Plog <- params[["log_prob_matrix"]] #log of posterior probability allocation matrix
  P <- params[["P"]]
  RP <- Rfast::colsums(P)
  am <- alpha_moments(params)
  ea <- am$mean #expected value of alpha
  va <- am$var #variance of alpha
  
  #expectation of alpha prior
  e_alpha <- s1*log(s2) - lgamma(s1) + (s1 - 1)*(digamma(W1) - log(W2)) -
    s2 * (W1 / W2)
  
  #expectation of latent probability allocation prior
  cp <- RP #cluster proportions
  v_cp <- Rfast::colsums(P*(1 - P)) #variance of the cluster proportions
  ccp <- cum_clustprop(P) #cumulative cluster proportions
  v_ccp <- cum_clustprop_var(P) #variance of the cumulative cluster proportions
  e_indiv_alloc <- lgamma(1 + cp) + 0.5 * trigamma(1 + cp) * v_cp +
    lgamma(ea + ccp) + 0.5 * trigamma(ea + ccp) * (va + v_ccp) -
    lgamma(1 + ea + cp + ccp) -
    0.5*trigamma(1 + ea + cp + ccp) * (va + c(0, v_ccp[-T0]))
  #as in update_alpha(): the sticks after the last occupied one (l0)
  #contribute 0, and the last one has no log(alpha)
  l0 <- max(which(RP >= 1))
  v_ge <- c(0, v_ccp[-T0]) #variance of the counts of clusters k and above
  e_last <- lgamma(1 + cp[l0]) + 0.5*trigamma(1 + cp[l0])*v_cp[l0] +
    lgamma(1 + ea + ccp[l0]) + 0.5*trigamma(1 + ea + ccp[l0])*(va + v_ccp[l0]) -
    lgamma(1 + ea + cp[l0] + ccp[l0]) -
    0.5*trigamma(1 + ea + cp[l0] + ccp[l0])*(va + v_ge[l0])
  e_alloc <- (l0 - 1)*am$log + sum(e_indiv_alloc[seq_len(l0 - 1)]) + e_last
  
  #Variational expectation of alpha & latent allocations
  e_alpha_post <- W1 * log(W2) - lgamma(W1) + (W1 - 1)*(-log(W2) + digamma(W1)) - W1
  e_alloc_post <- sum(exp(Plog) * Plog)
  
  #a fixed alpha has no prior or variational distribution
  if (isTRUE(params$fixed_alpha)) {
    e_alpha <- 0
    e_alpha_post <- 0
  }
  
  return(list("e_alpha" = e_alpha, "e_alloc" = e_alloc,
              "e_alpha_post" = e_alpha_post, "e_alloc_post" = e_alloc_post))
}