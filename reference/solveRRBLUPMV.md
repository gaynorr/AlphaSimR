# Solve Multivariate RR-BLUP

Solves a multivariate mixed model of form \\Y=X\beta+Mu+e\\, where the
marker effects of the t traits have covariance \\V_u\\ among traits and
are independent across markers, and the errors have covariance \\V_e\\
among traits and are independent across records. \\V_u\\ and \\V_e\\ are
unstructured and estimated by REML.

## Usage

``` r
solveRRBLUPMV(Y, X, M, maxIter = 1000L, tol = 1e-06)
```

## Arguments

- Y:

  a matrix with n rows and q columns

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- M:

  a matrix with n rows and m columns

- maxIter:

  maximum number of iterations

- tol:

  tolerance for convergence

## Value

A list containing

- Vu:

  q by q covariance matrix of the marker effects

- Ve:

  q by q covariance matrix of the errors

- beta:

  x by q matrix of fixed effects

- u:

  m by q matrix of marker effects

- LL:

  the restricted log-likelihood
  \\-\frac{1}{2}\[(N-p)\log(2\pi)+\log\|V\|+\log\|X'V^{-1}X\|+y'Py\]\\
  of \\y=vec(Y)\\, where N is nq, p is q times the rank of X and the
  \\\log\|X'X\|\\ term is excluded

- iter:

  number of iterations taken

A warning is given if `maxIter` is reached without convergence.

## Details

The records are rotated by the eigendecomposition of \\MM'\\, and the
traits by a second transformation that diagonalizes \\V_u\\ and \\V_e\\
together, following Zhou and Stephens (2014) . The likelihood and its
derivatives are then linear in the number of records. When there are
fewer markers than records, the eigenvectors come from the
eigendecomposition of \\M'M\\ and the records in the null space of
\\MM'\\ are summarized, so no matrix with n rows and n columns is
formed.

Starting values come from univariate REML fits of each trait, by the
method of Lippert et al. (2011) , with the correlation among least
squares residuals for both covariance matrices. Five EM iterations
follow, and then Newton steps in the Cholesky factors of \\V_u\\ and
\\V_e\\, whose Hessian is built from the average information matrix
(Gilmour et al. 1995) . Working with the factors keeps both matrices
positive semidefinite, so an estimate on the boundary of the parameter
space, such as a correlation of one, is reached without leaving it. An
EM step is taken whenever a Newton step fails to increase the
likelihood. Iteration stops when the restricted log-likelihood changes
by less than `tol`.

## References

Gilmour AR, Thompson R, Cullis BR (1995). “Average Information REML: An
Efficient Algorithm for Variance Parameter Estimation in Linear Mixed
Models.” *Biometrics*, **51**(4), 1440–1450.
[doi:10.2307/2533274](https://doi.org/10.2307/2533274) .  
  
Lippert C, Listgarten J, Liu Y, Kadie CM, Davidson RI, Heckerman D
(2011). “FaST linear mixed models for genome-wide association studies.”
*Nature Methods*, **8**(10), 833–835.
[doi:10.1038/nmeth.1681](https://doi.org/10.1038/nmeth.1681) .  
  
Zhou X, Stephens M (2014). “Efficient multivariate linear mixed model
algorithms for genome-wide association studies.” *Nature Methods*,
**11**(4), 407–409.
[doi:10.1038/nmeth.2848](https://doi.org/10.1038/nmeth.2848) .
