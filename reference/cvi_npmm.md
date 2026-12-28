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
the reference BLAS that R uses by default on Windows.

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
#> -8.37229194751676-280.768382831163-176.807074475268-456.237289983976316.503636230871
#> outer loop: 5
#> -8.28184016976582-270.276396421786-177.04651944487-455.954082933652312.879408458546
#> outer loop: 6
#> -8.18486661617305-259.521078864374-178.10179348495-454.35169883937311.662183540093
#> outer loop: 7
#> -8.08102432904375-249.9728307497-179.35806859347-445.56256776609310.029466735812
#> outer loop: 8
#> -8.08062987039814-253.206351444239-180.270598520725-370.308132249535297.375695059874
#> outer loop: 9
#> -8.07963482148754-251.592358225523-180.956454688127-245.802007949942255.497727220167
#> outer loop: 10
#> -7.96908032952693-238.853982174177-181.334526896103-225.301119805098243.834864641047
#> outer loop: 11
#> -7.84480794999386-229.423643949423-181.961674348933-223.439724122699239.268032239576
#> outer loop: 12
#> -7.8435537449507-220.964655252093-182.527600695435-222.786104340745239.177282275895
#> outer loop: 13
#> -7.55897580926519-210.492849159271-183.955469087907-221.359144746157236.67575819564
#> outer loop: 14
#> -7.38639814232982-202.51650975078-183.982103465452-221.332965391449232.907526501478
#> outer loop: 15
#> -7.38471835784363-196.409961118307-185.713844367711-219.593920252307236.280713712291
#> outer loop: 16
#> -7.38435501374035-189.903502663045-186.746832201855-218.55323854596235.726349105293
#> outer loop: 17
#> -7.18759730625711-182.052197588918-186.943211500187-218.354304121946230.664637846995
#> outer loop: 18
#> -7.18622693807264-175.28217039703-186.949398906207-218.34620794685225.924058863188
#> outer loop: 19
#> -6.95179991437906-167.931157368689-187.756446433927-217.536566057381225.193126655257
#> outer loop: 20
#> -6.66170610190444-161.658367600828-187.950067472291-217.341550209815221.641957660213
#> outer loop: 21
#> -6.660258330293-157.828567393079-188.845819288204-216.445335056775222.936511701344
#> outer loop: 22
#> -6.65986822996162-154.67876940785-189.30193081455-215.987222926414223.89981184016
#> outer loop: 23
#> -6.65986445894581-151.526197600747-189.931700891924-215.352453002828222.191605815304
#> outer loop: 24
#> -6.65986445894581-147.85100504029-189.93176188128-215.352039886349219.059401957507
#> outer loop: 25
#> -6.65986445894581-143.62195780149-189.931866211832-215.351372965703215.489554974872
#> outer loop: 26
#> -6.65986445894581-138.868068782671-189.932070832908-215.35037719961211.545436370965
#> outer loop: 27
#> -6.28137049649327-132.704402323723-189.932573262838-215.348771955411207.204135716412
#> outer loop: 28
#> -6.27989216424799-128.159614930592-189.934763642336-215.345381854417203.312417840656
#> outer loop: 29
#> -6.27922835575009-124.073489041917-189.985613225942-215.285808729662201.680877448665
#> outer loop: 30
#> -6.27918832500842-120.331368182818-190.931599197801-214.337665649814201.19125921315
#> outer loop: 31
#> -6.27918832500842-116.163016121076-190.93164380205-214.336802149645197.536385278744
#> outer loop: 32
#> -6.27918832500842-111.490588102084-190.931714186722-214.335902445643193.486762623525
#> outer loop: 33
#> -6.27918832500842-106.318403619952-190.931838602677-214.334762001102189.087726007832
#> outer loop: 34
#> -6.27918832500842-100.732847731193-190.932101625915-214.333217393738184.486559428647
#> outer loop: 35
#> -5.72294465213572-94.1270500757704-190.932862142234-214.330825107477179.734801122864
#> outer loop: 36
#> -5.72175129642461-89.5968345747507-190.938225113817-214.323481107351176.350789358212
#> outer loop: 37
#> -5.72145716018614-86.2080165010503-191.708674939777-213.550816831393177.66778674845
#> outer loop: 38
#> -5.72145659467775-83.0170976393697-191.931789639739-213.32721615058175.280853519143
#> outer loop: 39
#> -5.72145659467775-79.5952679641264-191.93213512019-213.327407176504172.645622537382
#> outer loop: 40
#> -4.647245322787-75.5732752020484-191.933393933635-213.327096751333169.841000540259
#> outer loop: 41
#> -4.6464292572588-74.0168588426542-191.955280853391-213.30646594602169.922920902696
#> outer loop: 42
#> -4.64635617872147-73.8716660880701-192.92201563586-212.341972610406173.321287889043
 summary(res)
#>              Length Class           Mode     
#> posterior    5      -none-          list     
#> optimisation 3      -none-          list     
#> ELBO_viz     1      ggplot2::ggplot object   
#> Seed_used    1      -none-          character
 plot(res)

```
