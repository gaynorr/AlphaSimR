# Solve Multivariate Model

Solves a multivariate mixed model of form \\Y=X\beta+Zu+e\\, where the
random effects have covariance \\V_u \otimes K\\ and the errors \\V_e
\otimes I\\, with \\V_u\\ and \\V_e\\ the unstructured covariance
matrices among the q traits. They are estimated by REML.

## Usage

``` r
solveMVM(Y, X, Z, K, tol = 1e-06, maxIter = 1000L)
```

## Arguments

- Y:

  a matrix with n rows and q columns

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- Z:

  a matrix with n rows and m columns

- K:

  a matrix with m rows and m columns

- tol:

  tolerance for convergence

- maxIter:

  maximum number of iterations

## Value

A list containing

- Vu:

  q by q covariance matrix of the random effects

- Ve:

  q by q covariance matrix of the errors

- beta:

  x by q matrix of fixed effects

- u:

  m by q matrix of random effects

- LL:

  the restricted log-likelihood
  \\-\frac{1}{2}\[(N-p)\log(2\pi)+\log\|V\|+\log\|X'V^{-1}X\|+y'Py\]\\
  of \\y=vec(Y)\\, where N is nq, p is q times the rank of X and the
  \\\log\|X'X\|\\ term is excluded

- iter:

  number of iterations taken

A warning is given if `maxIter` is reached without convergence.

## Details

The method is the one described for
[`solveRRBLUPMV`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUPMV.md),
with the kernel \\ZKZ'\\ on the records in place of \\MM'\\ (Zhou and
Stephens 2014) . K may be singular, and Z may map several records to one
level. When there are fewer levels than records, K is factored as
\\K=FF'\\ and the method works with \\ZF\\, so no matrix with n rows and
n columns is formed.

## References

Zhou X, Stephens M (2014). “Efficient multivariate linear mixed model
algorithms for genome-wide association studies.” *Nature Methods*,
**11**(4), 407–409.
[doi:10.1038/nmeth.2848](https://doi.org/10.1038/nmeth.2848) .
