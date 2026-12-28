# Collapsed variational inference for non-parametric Bayesian mixture models

Collapsed variational inference for non-parametric Bayesian mixture
models

## Usage

``` r
cvi_npmm(
  X,
  variational_params,
  prior_shape_alpha,
  prior_rate_alpha,
  post_shape_alpha,
  post_rate_alpha,
  prior_mean_eta,
  post_mean_eta,
  log_prob_matrix = NULL,
  maxit = 100,
  n_inits = 5,
  Seed = NULL,
  parallel = FALSE,
  pca_plot = FALSE,
  covariance_type = "full",
  fixed_variance = FALSE,
  cluster_specific_covariance = TRUE,
  variance_prior_type = c("IW", "decomposed", "sparse", "off-diagonal normal", "laplace"),
  update = NULL,
  fixed_alpha = FALSE,
  ...
)
```

## Arguments

- X:

  input data as a matrix

- variational_params:

  number of clusters in the variational distribution

- prior_shape_alpha:

  shape parameter of Gamma prior for the DP concentration parameter
  alpha. Default is 0.001

- prior_rate_alpha:

  rate parameter of Gamma prior for the DP concentration parameter
  alpha. Default is 0.001

- post_shape_alpha:

  initial value for posterior update of shape parameter for alpha.
  Default is 0.001

- post_rate_alpha:

  initial value for posterior update of ratee parameter for alpha.
  Default is 0.001

- prior_mean_eta:

  mean vector of MVN prior for the DP mean parameters. Default is zero
  vector

- post_mean_eta:

  initial value of posterior update for the DP mean parameter

- log_prob_matrix:

  logarithm of cluster allocation probability matrix. Default is NULL

- maxit:

  maximum number of iterations. Default is 100

- n_inits:

  Number of random initialisations if log_prob_matrix and other
  case-specific hyperparameters are NULL. Default is 5

- Seed:

  Seeds for random initialisation; either a vector of n_inits integers
  or NULL. Default is NULL.

- parallel:

  Logical input for parallelisation. Default is FALSE

- pca_plot:

  Logical input for pca plot. Default is FALSE

- covariance_type:

  covariance matrix is considered diagonal or full. Default is 'full'

- fixed_variance:

  covariance matrix of the data is considered known (fixed) or unknown.
  Default is FALSE

- cluster_specific_covariance:

  covariance matrix is specific to a cluster allocation or it is same
  over all cluster choices. Default is TRUE

- variance_prior_type:

  For unknown and full covariance matrix, choice of matrix prior is
  either Inverse-Wishart ('IW') or Cholesky-decomposed ('decomposed').
  For unknown, full and cluster-specific covariance matrix, choice of
  matrix prior is either Inverse-Wishart ('IW'), element-wise Gamma and
  Laplace distributed ('sparse'), Cholesky factor with element-wise
  Gamma and Normal priors ('off-diagonal normal') or Cholesky factor
  with element-wise Gamma and Laplace priors ('laplace')

- update:

  allocation update: `"sequential"` updates the samples one at a time
  from leave-one-out statistics, `"parallel"` updates all samples from
  the same statistics. Default is `NULL`, i.e. `"sequential"` for the
  sparse and laplace cluster-specific covariances and `"parallel"`
  otherwise (the only one implemented for the other models)

- fixed_alpha:

  if `TRUE`, the DP concentration parameter alpha is fixed at
  `prior_shape_alpha/prior_rate_alpha`; `post_shape_alpha` and
  `post_rate_alpha` are then not used. Default is `FALSE`: alpha has a
  Gamma prior and is updated

- ...:

  additional parameters, further details given below

## Value

`[vimixr()]` returns a `list` with the following elements:

- `alpha`: posterior DP concentration parameter

- `Cluster number`: number of clusters from posterior probability
  allocation matrix

- `Cluster Proportion`: cluster proportions from posterior probability
  allocation matrix

- `log Probability matrix`: log of posterior probability allocation
  matrix

- `ELBO`: Optimisation of the ELBO function

- `Iterations`: Number of iterations required for convergence

- `PCA_viz`: A PCA `[ggplot2]` plot to visualize the clustering of data
  based on cluster labels

- `ELBO_viz`: A line `[ggplot2]` plot to visualize the ELBO optimisation

- `Model_selection`: for the Laplace model with `laplace_warm_start`,
  the start (`"initialisation"` or `"diagonal optimum"`) and final ELBO
  of each fit

- `Empirical_Bayes_estimates`: values of the heuristic
  [`eBa0()`](https://annesh07.github.io/vimixr/reference/eBa0.md) for
  each initialisation, when the Gamma priors of the Sparse DPMM are not
  given

## Details

The following models are supported in `vimixr`, listing their required
input arguments in `...` when calling `cvi_npmm()`:

- **Known covariance**

  - *diagonal covariance* We need the following additional arguments:

    - `cov_data`: a non-negative diagonal matrix, representing the
      covariance of the data:
    - `prior_precision_scalar_eta`: a non-negative scalar, representing
      the precision prior for the DP mean parameters:
    - `post_precision_scalar_eta`: initial value for the posterior
      update of precision for the DP mean parameters:

  - *full covariance* We need the following additional arguments:

    - `cov_data`: a positive definite matrix, representing the
      covariance of the data:
    - `prior_cov_eta`: a positive definite matrix, representing the
      covariance prior for the DP mean parameters:
    - `post_cov_eta`: initial value for the posterior update of
      covariance for the DP mean parameters:

- **Unknown covariance (Global)**

  - *diagonal covariance* We need the following additional arguments:

    - `prior_shape_scalar_cov`: a non-negative scalar, representing the
      shape parameter of Gamma prior for the precision:
    - `prior_rate_scalar_cov`: a non-negative scalar, representing the
      rate parameter of Gamma prior for the precision:
    - `post_shape_scalar_cov`: initial value for posterior update of
      precision shape parameter:
    - `post_rate_scalar_cov`: initial value for posterior update of
      precision rate parameter:
    - `prior_precision_scalar_eta`: a non-negative scalar, representing
      the precision prior for the DP mean parameters:
    - `post_precision_scalar_eta`: initial value for the posterior
      update of precision for the DP mean parameters:

  - *Inverse-Wishart* We need the following additional arguments:

    - `prior_df_cov`: a scalar as the degree of freedom parameter of the
      Inverse-Wishart prior, Default value D+2:
    - `prior_scale_cov`: positive-definite matrix as the scale parameter
      of the Inverse-Wishart prior:
    - `post_df_cov`: initial value for the posterior update of degree of
      freedom:
    - `post_scale_cov`: initial value for the posterior update of scale
      matrix:
    - `prior_cov_eta`: a positive definite matrix, representing the
      covariance prior for the DP mean parameters:
    - `post_cov_eta`: initial value for the posterior update of
      covariance for the DP mean parameters:

  - *Cholesky-decomposition* Precision matrix \\L L^T\\, with \\L\\
    lower triangular, independent Gamma priors on the squared diagonal
    elements and, given \\L\_{dd}\\, Normal priors with mean \\L\_{dd}
    \mu\_{0,jd}\\ on the off-diagonal elements \\L\_{jd}\\, \\j \> d\\,
    so that \\L\_{jd}/L\_{dd}\\ has prior mean \\\mu\_{0,jd}\\. We need
    the following additional arguments:

    - `prior_shape_diag_decomp`: a non-negative scalar as the shape
      parameter of Gamma prior for the squared diagonal elements of the
      Cholesky factor:
    - `prior_rate_diag_decomp`: a non-negative scalar as the rate
      parameter of Gamma prior for the squared diagonal elements of the
      Cholesky factor:
    - `prior_var_offdiag_decomp`: a non-negative scalar as the variance
      parameter of Normal prior for off-diagonal elements of the
      Cholesky factor:
    - `prior_mean_offdiag_decomp`: optional, the prior means \\\mu_0\\
      of the ratios \\L\_{jd}/L\_{dd}\\: a scalar, a vector of length
      \\D(D-1)/2\\ (the lower triangle, column by column) or a \\D
      \times D\\ matrix (its lower triangle is used). Default is 0:
    - `post_shape_diag_decomp`: initial value for posterior update of
      the shape parameter for diagonal elements:
    - `post_rate_diag_decomp`: initial value for posterior update of the
      rate parameter for diagonal elements:
    - `prior_cov_eta`: a positive definite matrix, representing the
      covariance prior for the DP mean parameters:
    - `post_cov_eta`: initial value for the posterior update of
      covariance for the DP mean parameters:

- **Unknown covariance (cluster-specific)**

  - *Inverse Wishart* We need the following additional arguments:

    - `prior_df_cs_cov`: a vector representing degree of freedom
      parameters for each cluster-specific Inverse-Wishart prior:
    - `prior_scale_cs_cov`: an array of positive-definite matrices
      representing scale matrix parameters for each cluster-specific
      Inverse-Wishart prior:
    - `post_df_cs_cov`: initial value for posterior update of the degree
      of freedom parameters:
    - `post_scale_cs_cov`: initial value for posterior update of the
      scale matrix parameters:
    - `scaling_cov_eta`: a non-negative scaling factor for covariance
      matrix of the DP mean parameters:

  - *Element-wise Gamma and Laplace prior* We need the following
    additional arguments:

    - `prior_shape_d_cs_cov`: a non-negative vector as shape parameters
      for cluster-specific Gamma priors of the diagonal elements:
    - `prior_rate_d_cs_cov`: a non-negative matrix as rate parameter for
      cluster-specific Gamma prior of the diagonal elements:
    - `prior_var_offd_cs_cov`: a non-negative vector as variance
      parameter for cluster-specific Laplace priors of the off-diagonal
      elements:
    - `post_shape_d_cs_cov`: initial value for posterior update of the
      diagonal shape parameters:
    - `post_rate_d_cs_cov`: initial value for posterior update of the
      diagonal rate parameters:
    - `post_var_offd_cs_cov`: initial value for sum, squared sum and log
      sum of the off-diagonal variance parameters for computation
      purpose, strictly positive:
    - `scaling_cov_eta`: a non-negative scaling factor for covariance
      matrix of the DP mean parameters:

  - *Cholesky prior* (`"off-diagonal normal"`) Cluster precision
    matrices \\L_k L_k^T\\, with \\L_k\\ lower triangular, independent
    Gamma priors on the squared diagonal elements and, given the
    diagonal, Normal priors on the off-diagonal elements of \\L_k\\ such
    that \\L\_{k,jd}/L\_{k,dd}\\ has prior mean \\\mu\_{0,jd}\\. We need
    the following additional arguments:

    - `prior_shape_d_cs_cov`: a non-negative vector as shape parameters
      for cluster-specific Gamma priors of the squared diagonal
      elements:
    - `prior_rate_d_cs_cov`: a non-negative matrix as rate parameter for
      cluster-specific Gamma prior of the squared diagonal elements:
    - `prior_var_offd_cs_cov`: a non-negative scalar as variance
      parameter of the Normal priors of the off-diagonal elements:
    - `prior_mean_offd_cs_cov`: optional, the prior means \\\mu_0\\ of
      the ratios \\L\_{k,jd}/L\_{k,dd}\\, the same for all clusters: a
      scalar, a vector of length \\D(D-1)/2\\ or a \\D \times D\\
      matrix. Default is 0:
    - `post_shape_d_cs_cov`: initial value for posterior update of the
      diagonal shape parameters:
    - `post_rate_d_cs_cov`: initial value for posterior update of the
      diagonal rate parameters:
    - `scaling_cov_eta`: a non-negative scaling factor for covariance
      matrix of the DP mean parameters:

  - *Laplace Cholesky prior* (`"laplace"`) Cluster precision matrices
    \\L_k L_k^T\\, with \\L_k\\ lower triangular, independent Gamma
    priors on the squared diagonal elements and Laplace priors with rate
    \\\lambda\\ on the off-diagonal elements of \\L_k\\, and a Gamma
    prior on \\\lambda^2\\. Same arguments as the Cholesky prior without
    `prior_var_offd_cs_cov`, and optionally:

    - `prior_shape_lambda2`, `prior_rate_lambda2`: shape and rate of the
      Gamma prior on \\\lambda^2\\. Default is 1 and `1/(4 D)`, i.e. a
      prior mean of \\4D\\:
    - `laplace_lambda`: `"shared"` (default) for one \\\lambda\\ for all
      clusters, `"cluster"` for one per cluster:
    - `laplace_warm_start`: if `TRUE` (default), the Sparse DPMM is
      fitted first, with sequential updates, and the Laplace model is
      started from its optimum; `prior_shape_d_cs_cov` must then be the
      same for all variables of a cluster. With `"both"`, the Laplace
      model is also started from the initialisations and the fit with
      the largest ELBO is returned. With `FALSE`, it is started from the
      initialisations:
    - `laplace_tol`: relative tolerance on the ELBO of the updates for
      fixed allocations. Default is 1e-6:

    For fixed allocations, the off-diagonal variances and \\\lambda^2\\
    are updated to convergence, with SQUAREM extrapolation. Sequential
    updates hold the regressions of the Cholesky factors and the
    variances of their Laplace mixtures fixed during a sweep.

## Examples

``` r

X <- rbind(matrix(rnorm(100, m=0, sd=0.5), ncol=2),
           matrix(rnorm(100, m=3, sd=0.5), ncol=2))

#for fixed-diagonal
res <- cvi_npmm(X, variational_params = 20, prior_shape_alpha = 0.001,
         prior_rate_alpha = 0.001, post_shape_alpha = 0.001,
         post_rate_alpha = 0.001, prior_mean_eta = matrix(0, 1, ncol(X)),
         post_mean_eta = matrix(0.001, 20, ncol(X)),
         log_prob_matrix = t(apply(matrix(-3, nrow(X), 20), 1,
                             function(x){x/sum(x)})), maxit = 100,
         fixed_variance = TRUE, covariance_type = "diagonal",
         prior_precision_scalar_eta = 0.001,
         post_precision_scalar_eta = matrix(0.001, 20, 1),
         cov_data = diag(ncol(X)))
#> outer loop: 1
#> -8.60816065795372-306.851594228977-175.004336924803-458.048700084738321.913982761104
#> outer loop: 2
#> -8.53468416286445-300.514569272537-175.963727425412-457.086966858262321.710324945513
#> outer loop: 3
#> -8.45643281005211-292.296463046681-175.970634282556-457.079527184733317.704875917189
#> outer loop: 4
#> -8.37229194751676-282.602726756315-176.807074475268-456.237289983976316.503636230871
#> outer loop: 5
#> -8.28184016976582-271.801216510151-177.04651944487-455.954082933652312.879408458546
#> outer loop: 6
#> -8.18486661617305-260.657318175981-178.10179348495-454.351698839369311.662183540093
#> outer loop: 7
#> -8.08102432904375-251.04521892113-179.35806859347-445.562567766076310.029466735812
#> outer loop: 8
#> -8.08062987039814-253.961780647455-180.270598520726-370.308132249337297.375695059866
#> outer loop: 9
#> -8.07963482148754-251.856843636645-180.956454688128-245.80200794967255.497727220326
#> outer loop: 10
#> -7.96908032952691-240.17477438021-181.334526896091-225.301119805132243.834864641373
#> outer loop: 11
#> -7.84480794999375-230.150331494328-181.961674348935-223.439724122735239.268032240048
#> outer loop: 12
#> -7.84355374495069-220.995330240178-182.527600695818-222.786104340362239.177282277043
#> outer loop: 13
#> -7.5589758092654-212.17169501622-183.955469087907-221.359144746157236.675758196033
#> outer loop: 14
#> -7.38639814233001-203.652610090555-183.98210346545-221.332965391451232.907526501684
#> outer loop: 15
#> -7.38471835784369-196.601432903101-185.713844367359-219.593920252663236.280713712061
#> outer loop: 16
#> -7.38435501374035-189.925860703251-186.746832201676-218.55323854614235.72634910537
#> outer loop: 17
#> -7.1875973062574-182.890172607606-186.943211500186-218.354304121946230.664637847227
#> outer loop: 18
#> -7.18622693807277-175.483795649236-186.949398906205-218.346207946853225.924058863158
#> outer loop: 19
#> -6.95179991437909-168.791586849727-187.756446433534-217.536566057774225.193126654881
#> outer loop: 20
#> -6.66170610190448-162.899002511629-187.95006747229-217.341550209815221.641957660278
#> outer loop: 21
#> -6.66025833029301-158.140844245869-188.845819288172-216.445335056806222.936511701379
#> outer loop: 22
#> -6.65986822996162-154.763589517713-189.301930814515-215.98722292645223.89981184015
#> outer loop: 23
#> -6.65986445894581-151.608983531882-189.931700891924-215.352453002828222.191605815407
#> outer loop: 24
#> -6.65986445894581-147.933790971448-189.93176188128-215.352039886349219.059401957634
#> outer loop: 25
#> -6.65986445894581-143.704743732679-189.931866211832-215.351372965703215.48955497503
#> outer loop: 26
#> -6.65986445894581-138.950854713904-189.932070832908-215.35037719961211.545436371168
#> outer loop: 27
#> -6.28137049649318-134.105487197008-189.932573262838-215.348771955411207.20413571668
#> outer loop: 28
#> -6.27989216424794-128.746762197226-189.934763642337-215.345381854417203.312417841036
#> outer loop: 29
#> -6.27922835575008-124.249633687862-189.985613225955-215.285808729649201.680877449341
#> outer loop: 30
#> -6.27918832500842-120.487007343429-190.931599197801-214.337665649814201.191259213677
#> outer loop: 31
#> -6.27918832500842-116.318655281763-190.931643802049-214.336802149645197.536385279332
#> outer loop: 32
#> -6.27918832500842-111.646227262849-190.931714186722-214.335902445643193.486762624172
#> outer loop: 33
#> -6.27918832500842-106.47404278079-190.931838602677-214.334762001102189.087726008524
#> outer loop: 34
#> -6.27918832500842-100.888486892078-190.932101625915-214.333217393738184.486559429347
#> outer loop: 35
#> -5.72294465213596-95.6866131506549-190.932862142234-214.330825107478179.734801123483
#> outer loop: 36
#> -5.72175129642472-90.1828272807315-190.938225113814-214.323481107354176.350789358488
#> outer loop: 37
#> -5.72145716018614-86.5744108475813-191.708674939348-213.550816831822177.667786748268
#> outer loop: 38
#> -5.72145659467775-83.3832703067974-191.931789639739-213.327216150579175.280853519521
#> outer loop: 39
#> -5.72145659467775-79.9614406315739-191.93213512019-213.327407176504172.645622537738
#> outer loop: 40
#> -4.64724532278716-78.2921366598259-191.933393933635-213.327096751333169.841000540481
#> outer loop: 41
#> -4.64642925725884-75.4448532654059-191.955280853378-213.306465946033169.922920902302
#> outer loop: 42
#> -4.64635617872147-75.3360138082761-192.92201563586-212.341972610406173.321287889043
 summary(res)
#>              Length Class           Mode     
#> posterior    5      -none-          list     
#> optimisation 3      -none-          list     
#> ELBO_viz     1      ggplot2::ggplot object   
#> Seed_used    1      -none-          character
 plot(res)

```
