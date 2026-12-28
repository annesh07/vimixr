# Changelog

## vimixr (development version)

- Faster for large data, with the same updates and ELBO (results equal
  up to rounding):
  - no N x N matrices in the global and cluster-specific Inverse-Wishart
    models;
  - the cross-product of the data is computed once for the global
    models;
  - the Cholesky Normal-Gamma quantities with prior means of the
    off-diagonal ratios cost O(D^3) instead of O(D^4);
  - the quadratic forms, scatter matrices, inverses and log-determinants
    computed in an update are reused by the ELBO instead of recomputed;
  - quadratic forms of the samples and scatter matrices are computed in
    C++ from triangular factors, by blocks of rows, in parallel with
    OpenMP (`options(vimixr.threads = n)`); samples with weight below
    1e-12 in a cluster are left out of its scatter matrix, as the sparse
    model already did;
  - sparse model: one cross-product per cluster for the column
    regressions, which are solved in parallel; the variance steps and
    their SQUAREM extrapolation run in C++; the sequential allocation
    update uses matrix products by blocks of samples and updates its
    column sums to machine precision instead of recomputing them for
    each sample.

## vimixr 0.1.3

CRAN release: 2026-09-09

- Updated CRAN submission.
