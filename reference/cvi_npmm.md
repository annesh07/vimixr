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
  variance_prior_type = c("IW", "decomposed", "sparse", "off-diagonal normal"),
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
  matrix prior is either Inverse-Wishart ('IW'), Cholesky factor with
  element-wise Gamma and Laplace priors ('sparse') or Cholesky factor
  with element-wise Gamma and Normal priors ('off-diagonal normal')

- update:

  allocation update: `"sequential"` updates the samples one at a time
  from leave-one-out statistics, `"parallel"` updates all samples from
  the same statistics. Default is `NULL`, i.e. `"sequential"` for the
  sparse cluster-specific covariance and `"parallel"` otherwise (the
  only one implemented for the other models)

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

  - *Sparse prior* (`"sparse"`) Cluster precision matrices \\L_k
    L_k^T\\, with \\L_k\\ lower triangular, independent Gamma priors on
    the squared diagonal elements and Laplace priors \\Lap(0, c_0)\\ on
    the off-diagonal elements of \\L_k\\. We need the following
    additional arguments:

    - `prior_shape_d_cs_cov`: a non-negative vector as shape parameters
      for cluster-specific Gamma priors of the squared diagonal
      elements:
    - `prior_rate_d_cs_cov`: a non-negative matrix as rate parameter for
      cluster-specific Gamma prior of the squared diagonal elements:
    - `prior_var_offd_cs_cov`: a positive scalar \\c_0\\, the scale of
      the Laplace priors of the off-diagonal elements:
    - `post_shape_d_cs_cov`: initial value for posterior update of the
      diagonal shape parameters:
    - `post_rate_d_cs_cov`: initial value for posterior update of the
      diagonal rate parameters:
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

## Computation

The heaviest steps (the quadratic forms of the samples under each
cluster, the scatter matrices, the column regressions and variance steps
of the sparse model, and its sequential allocation update) run in C++
with OpenMP threads: by default as many as the physical cores, or the
number set with `options(vimixr.threads = n)`. The other matrix
operations use the BLAS and LAPACK libraries of R: for large dimensions
an optimised BLAS (such as OpenBLAS or MKL) makes them much faster than
the reference BLAS that R uses by default on Windows. With the
cluster-specific Inverse-Wishart (diagonal prior scale) and off-diagonal
normal models, a cluster with fewer samples than a third of the
dimension D is handled exactly through small matrices (Woodbury
identity), at a cost linear in D apart from forming its D x D scale
matrix.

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
#> -8.60816065795372-306.807514103312-175.004336924803-458.048700084738321.913982761104
#> outer loop: 2
#> -8.53468416286445-299.509982023636-175.963727425412-457.086966858262321.710324945513
#> outer loop: 3
#> -8.45643281005211-290.609199483684-175.970634282556-457.079527184733317.704875917189
#> outer loop: 4
#> -8.37229194751676-280.768382831164-176.807074475268-456.237289983976316.503636230871
#> outer loop: 5
#> -8.28184016976582-270.276396421786-177.04651944487-455.954082933652312.879408458546
#> outer loop: 6
#> -8.18486661617305-259.521078864375-178.10179348495-454.351698839368311.662183540093
#> outer loop: 7
#> -8.08102432904375-249.972830749707-179.35806859347-445.562567766073310.029466735813
#> outer loop: 8
#> -8.08062987039815-253.206351444326-180.270598520726-370.308132249404297.375695059923
#> outer loop: 9
#> -8.07963482148754-251.592358226002-180.956454688128-245.802007949602255.497727220531
#> outer loop: 10
#> -7.96908032952692-238.853982174835-181.334526896083-225.301119805177243.834864641619
#> outer loop: 11
#> -7.84480794999371-229.423643950225-181.961674348935-223.439724122751239.268032240383
#> outer loop: 12
#> -7.84355374495069-220.96465525307-182.527600695965-222.786104340214239.177282277653
#> outer loop: 13
#> -7.55897580926536-210.492849160273-183.955469087907-221.359144746158236.675758196437
#> outer loop: 14
#> -7.38639814233015-202.516509751704-183.982103465449-221.332965391452232.907526502105
#> outer loop: 15
#> -7.38471835784376-196.409961119246-185.713844367445-219.593920252576236.280713712498
#> outer loop: 16
#> -7.38435501374035-189.903502664001-186.746832201427-218.553238546389235.726349105524
#> outer loop: 17
#> -7.18759730625732-182.052197589823-186.943211500186-218.354304121946230.664637847746
#> outer loop: 18
#> -7.18622693807274-175.282170397935-186.949398906205-218.346207946852225.924058863755
#> outer loop: 19
#> -6.95179991437919-167.931157369466-187.75644643362-217.536566057687225.193126655515
#> outer loop: 20
#> -6.66170610190474-161.658367601395-187.950067472289-217.341550209816221.641957660622
#> outer loop: 21
#> -6.66025833029312-157.828567393515-188.845819288065-216.445335056913222.936511701435
#> outer loop: 22
#> -6.65986822996163-154.678769408168-189.301930814147-215.987222926821223.89981183937
#> outer loop: 23
#> -6.65986445894581-151.526197601081-189.931700891924-215.352453002828222.191605815624
#> outer loop: 24
#> -6.65986445894581-147.851005040652-189.93176188128-215.352039886349219.059401957856
#> outer loop: 25
#> -6.65986445894581-143.621957801887-189.931866211832-215.351372965703215.489554975257
#> outer loop: 26
#> -6.65986445894581-138.868068783115-189.932070832908-215.35037719961211.545436371398
#> outer loop: 27
#> -6.28137049649319-132.704402324265-189.932573262838-215.348771955411207.204135716911
#> outer loop: 28
#> -6.27989216424794-128.159614931222-189.934763642337-215.345381854417203.312417841267
#> outer loop: 29
#> -6.27922835575008-124.073489042662-189.985613225954-215.28580872965201.680877449558
#> outer loop: 30
#> -6.27918832500842-120.331368183655-190.931599197801-214.337665649814201.191259213918
#> outer loop: 31
#> -6.27918832500842-116.163016122001-190.931643802049-214.336802149645197.536385279587
#> outer loop: 32
#> -6.27918832500842-111.490588103108-190.931714186722-214.335902445643193.486762624448
#> outer loop: 33
#> -6.27918832500842-106.318403621084-190.931838602677-214.334762001102189.087726008836
#> outer loop: 34
#> -6.27918832500842-100.73284773243-190.932101625915-214.333217393738184.486559429719
#> outer loop: 35
#> -5.72294465213586-94.1270500770099-190.932862142234-214.330825107478179.734801123956
#> outer loop: 36
#> -5.72175129642467-89.5968345759977-190.938225113815-214.323481107353176.350789359167
#> outer loop: 37
#> -5.72145716018614-86.2080165023171-191.70867493952-213.55081683165177.667786749192
#> outer loop: 38
#> -5.72145659467775-83.0170976407547-191.931789639739-213.327216150579175.280853520257
#> outer loop: 39
#> -5.72145659467775-79.5952679655701-191.93213512019-213.327407176504172.645622538431
#> outer loop: 40
#> -4.64724532278748-75.5732752029358-191.933393933634-213.327096751334169.841000540913
#> outer loop: 41
#> -4.64642925725892-74.0168588428985-191.955280853352-213.306465946059169.922920901534
#> outer loop: 42
#> -4.64635617872147-73.8716660880699-192.92201563586-212.341972610405173.321287889042
 summary(res)
#>              Length Class           Mode     
#> posterior    5      -none-          list     
#> optimisation 3      -none-          list     
#> ELBO_viz     1      ggplot2::ggplot object   
#> Seed_used    1      -none-          character
 plot(res)

```
