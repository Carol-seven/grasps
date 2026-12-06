# Assess a Precision Matrix Estimate Against a Reference

Compute a collection of loss-based and structure-based measures to
evaluate the performance of an estimated precision matrix.

## Usage

``` r
assess_prec_est(est, truth)

performance(hatOmega, Omega)
```

## Arguments

- est:

  A numeric symmetric \\p \times p\\ matrix, with \\p\\ \> 1, specifying
  the estimated precision matrix, or a fitted `grasps` object whose
  `hatOmega` matrix is used.

- truth:

  A numeric symmetric \\p \times p\\ matrix, with \\p\\ \> 1, specifying
  the reference (typically true) precision matrix. It must have the same
  dimensions as the estimated precision matrix.

- hatOmega:

  The estimated precision matrix for `performance()`.

- Omega:

  The reference precision matrix for `performance()`.

## Value

A data frame of S3 class `"performance"`, with one row per performance
metric and two columns:

- measure:

  The name of each performance metric. The reported metrics include:
  sparsity, Frobenius norm loss, Kullback-Leibler divergence, quadratic
  norm loss, spectral norm loss, true positive, true negative, false
  positive, false negative, true positive rate, false positive rate, F1
  score, and Matthews correlation coefficient.

- value:

  The corresponding numeric value. Undefined measures are returned as
  `NA`.

## Details

Let \\\Omega\_{p \times p}\\ and \\\hat{\Omega}\_{p \times p}\\ be the
reference (true) and estimated precision matrices, respectively. When
\\\Omega\\ is positive definite, \\\Sigma = \Omega^{-1}\\ is the
corresponding covariance matrix. Edges are defined by nonzero
off-diagonal entries in the upper triangle of the precision matrices.

The input matrices are not required to be positive definite. If either
matrix is not positive definite, the function issues a warning but
continues computing the performance measures. In this case, covariance-
and likelihood-based measures may not have their usual statistical
interpretation. If \\\Omega\\ is singular, the KL and quadratic losses
are returned as `NA`, while the remaining measures are still computed.
For non-positive-definite but invertible matrices, the reported KL value
uses the log absolute determinant and need not be non-negative. A
classification-based measure is returned as `NA` when its denominator is
zero.

Sparsity is treated as a structural summary, while the remaining
measures are grouped into loss-based measures, raw confusion-matrix
counts, and classification-based (structure-recovery) measures.

"sparsity": Sparsity is computed as the proportion of zero entries among
the off-diagonal elements in the upper triangle of \\\hat{\Omega}\\.

**Loss-based measures:**

- "Frobenius": Frobenius (Hilbert-Schmidt) norm loss \\= \Vert \Omega -
  \hat{\Omega} \Vert_F\\.

- "KL": Kullback-Leibler divergence \\= \mathrm{tr}(\Sigma
  \hat{\Omega}) - \log\det(\Sigma \hat{\Omega}) - p\\.

- "quadratic": Quadratic norm loss \\= \Vert \Sigma \hat{\Omega} - I_p
  \Vert_F^2\\.

- "spectral": Spectral (operator) norm loss \\= \Vert \Omega -
  \hat{\Omega} \Vert\_{2,2} = e_1\\, where \\e_1^2\\ is the largest
  eigenvalue of \\(\Omega - \hat{\Omega})^2\\.

**Confusion-matrix counts:**

- "TP": True positive \\=\\ number of edges in both \\\Omega\\ and
  \\\hat{\Omega}\\.

- "TN": True negative \\=\\ number of edges in neither \\\Omega\\ nor
  \\\hat{\Omega}\\.

- "FP": False positive \\=\\ number of edges in \\\hat{\Omega}\\ but not
  in \\\Omega\\.

- "FN": False negative \\=\\ number of edges in \\\Omega\\ but not in
  \\\hat{\Omega}\\.

**Classification-based (structure-recovery) measures:**

- "TPR": True positive rate (TPR), recall, sensitivity \\= \mathrm{TP} /
  (\mathrm{TP} + \mathrm{FN})\\.

- "FPR": False positive rate (FPR) \\= \mathrm{FP} / (\mathrm{FP} +
  \mathrm{TN})\\.

- "F1": \\F_1\\ score \\= 2\\\mathrm{TP} / (2\\\mathrm{TP} +
  \mathrm{FN} + \mathrm{FP})\\

- "MCC": Matthews correlation coefficient (MCC) \\=
  (\mathrm{TP}\times\mathrm{TN} - \mathrm{FP}\times\mathrm{FN}) /
  \sqrt{(\mathrm{TP}+\mathrm{FP})(\mathrm{TP}+\mathrm{FN})
  (\mathrm{TN}+\mathrm{FP})(\mathrm{TN}+\mathrm{FN})}\\

The following table summarizes the confusion matrix and related rates:

|  |  |  |  |  |
|----|----|----|----|----|
|  | **Predicted Positive** | **Predicted Negative** |  |  |
| **Real Positive** (P) | True positive (TP) | False negative (FN) | True positive rate (TPR), recall, sensitivity = TP / P = 1 - FNR | False negative rate (FNR) = FN / P = 1 - TPR |
| **Real Negative** (N) | False positive (FP) | True negative (TN) | False positive rate (FPR) = FP / N = 1 - TNR | True negative rate (TNR), specificity = TN / N = 1 - FPR |
|  | Positive predictive value (PPV), precision = TP / (TP + FP) = 1 - FDR | False omission rate (FOR) = FN / (TN + FN) = 1 - NPV |  |  |
|  | False discovery rate (FDR) = FP / (TP + FP) = 1 - PPV | Negative predictive value (NPV) = TN / (TN + FN) = 1 - FOR |  |  |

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
