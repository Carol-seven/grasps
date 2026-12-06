# Adjacency Matrix from Precision Matrix

Convert a precision matrix to a partial-correlation-based adjacency
matrix.

## Usage

``` r
prec_to_adj(
  prec.mat,
  diag.zero = TRUE,
  absolute = FALSE,
  threshold = NULL,
  weighted = TRUE
)
```

## Arguments

- prec.mat:

  A numeric symmetric \\p \times p\\ matrix, with \\p\\ \> 1, specifying
  the precision matrix, or a fitted `grasps` object. For a fitted
  object, the conversion uses its `hatOmega` matrix.

- diag.zero:

  A logical value (default = TRUE) specifying whether to set the
  diagonal entries of the adjacency matrix to 0. If `diag.zero = FALSE`,
  the diagonal entries are set to 1 for a weighted network. For an
  unweighted network (`weighted = FALSE`), the diagonal is always forced
  to 0 to avoid self-loops.

- absolute:

  A logical value (default = FALSE) specifying whether to take the
  absolute values of the partial correlations.

- threshold:

  A non-negative numeric value (default = `NULL`) specifying the
  threshold for edge filtering. Entries with absolute values smaller
  than the threshold are set to 0.

- weighted:

  A logical value (default = TRUE) specifying whether to return a
  weighted adjacency matrix. If `weighted = FALSE`, the matrix is a
  binary adjacency matrix with entries equal to 0 or 1.

## Value

A numeric adjacency matrix with S3 class `"adjmat"`.

## Details

For a precision matrix \\\Omega\\, the partial correlation between nodes
\\i\\ and \\j\\ is computed as \$\$\rho\_{ij} = -
\frac{\Omega\_{ij}}{\sqrt{\Omega\_{ii}\Omega\_{jj}}}.\$\$

The input matrix is not required to be positive definite. If `prec.mat`
is not positive definite, the function issues a warning but continues
the conversion. In that case, the result may not represent valid partial
correlations.

## Examples

``` r
library(grasps)

## reproducibility for everything
set.seed(1234)

## block-structured precision matrix based on SBM
sim <- gen_prec_sbm(p = 30, K = 3,
                    within.prob = 0.25, between.prob = 0.05,
                    weight.dists = list("gamma", "unif"),
                    weight.paras = list(c(shape = 20, rate = 10),
                                        c(min = 0, max = 5)),
                    cond.target = 100)
## ground truth visualization
plot(sim)


## n-by-p data matrix
X <- matrix(rnorm(20 * ncol(sim$Sigma)), nrow = 20) 

## precision matrix: adaptive lasso; BIC
prec <- grasps(X = X, membership = sim$membership, penalty = "adapt", crit = "BIC")

## precision matrix visualization
plot(prec)


## performance
assess_prec_est(est = prec, truth = sim$Omega)
#>      measure       value
#> 1   sparsity      0.1402
#> 2  Frobenius    531.9650
#> 3         KL    575.4516
#> 4  quadratic 266022.6206
#> 5   spectral    213.7810
#> 6         TP     42.0000
#> 7         TN     55.0000
#> 8         FP    332.0000
#> 9         FN      6.0000
#> 10       TPR      0.8750
#> 11       FPR      0.8579
#> 12        F1      0.1991
#> 13       MCC      0.0154

## adjacency matrix: diagonal = 0; raw partial correlations;
##                   no thresholding; weighted network
adj <- prec_to_adj(prec, diag.zero = TRUE, absolute = FALSE,
                threshold = NULL, weighted = TRUE)

## adjacency matrix visualization
plot(adj)
```
