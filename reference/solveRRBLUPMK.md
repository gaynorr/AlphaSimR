# Solve Multikernel RR-BLUP

Solves a mixed model with multiple random effects, where random term i
contributes `Vu[i]*Mlist[[i]]%*%t(Mlist[[i]])` to the variance of the
records and its effects are the marker effects of `Mlist[[i]]`. The
variance components are estimated by average information REML (Gilmour
et al. 1995; Johnson and Thompson 1995) , and the matrices in `Mlist`
may have different numbers of columns. When `y` has more than one
column, a multiple trait model is fitted, in which each term's effects
and the errors have unstructured covariance matrices among the traits.

## Usage

``` r
solveRRBLUPMK(y, X, Mlist, maxIter = 40L)
```

## Arguments

- y:

  a matrix with n rows and 1 column, or one column per trait for a
  multiple trait model

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- Mlist:

  a list of M matrices

- maxIter:

  maximum number of iterations

## Value

A list with the variance components `Vu` (one per matrix in `Mlist`) and
`Ve`, the fixed effects `beta`, a list `u` of marker effects for each
matrix in `Mlist`, the restricted log-likelihood `LL` at the estimates,
and the number of iterations `iter`. `LL` is
\\-\frac{1}{2}\[(n-p)\log(2\pi) + \log\|V\| + \log\|X'V^{-1}X\| +
y'Py\]\\, where p is the rank of X; it excludes the \\\log\|X'X\|\\
term.

For a multiple trait model with q traits, `Vu` is instead a list of q by
q covariance matrices, one per matrix in `Mlist`, `Ve` is a q by q
matrix, `beta` has one column per trait, and each element of `u` has one
column per trait. `LL` is then that of \\y=vec(Y)\\, with nq records and
p equal to q times the rank of X.

## Details

The model is fitted in whichever of two equivalent ways is cheaper. With
fewer records than marker effects it works with the variance matrix of
the records, which has one row per record. With fewer marker effects
than records it works with Henderson's mixed model equations, which have
one row per effect. Both give the same estimates; only the time and
memory they need differ.

Iteration starts with half of the residual variance from a least squares
fit of X assigned to the error and half shared equally among the random
terms. A step that would lower the likelihood is halved, and an EM-REML
step is used if halving does not help. Variance components are kept
non-negative: a component that reaches zero stays there for as long as
the likelihood would fall by increasing it. Iteration stops when the
change in log-likelihood and the relative change in the variance
components are both below 1e-6, and a warning is given if `maxIter` is
reached first.

The multiple trait model needs every trait recorded on every record. Its
covariance matrices start with half of each trait's residual variance
from the least squares fit assigned to the error and half shared equally
among the random terms, with the correlation among the least squares
residuals for every matrix. Each iteration takes a Newton step in the
Cholesky factors of the covariance matrices, as described for
[`solveRRBLUPMV`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUPMV.md),
which keeps every matrix positive semidefinite. Unlike
[`solveRRBLUPMV`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUPMV.md),
it starts with no EM iterations, and an EM step is taken only when
halving a Newton step does not keep the likelihood from falling.
Iteration stops when the restricted log-likelihood changes by less than
1e-6.

## References

Gilmour AR, Thompson R, Cullis BR (1995). “Average Information REML: An
Efficient Algorithm for Variance Parameter Estimation in Linear Mixed
Models.” *Biometrics*, **51**(4), 1440–1450.
[doi:10.2307/2533274](https://doi.org/10.2307/2533274) .  
  
Johnson DL, Thompson R (1995). “Restricted maximum likelihood estimation
of variance components for univariate animal models using sparse matrix
techniques and average information.” *Journal of Dairy Science*,
**78**(2), 449–456.
[doi:10.3168/jds.S0022-0302(95)76654-1](https://doi.org/10.3168/jds.S0022-0302%2895%2976654-1)
.

## Examples

``` r
set.seed(1)
n = 50
M1 = matrix(rnorm(n*20), n)
M2 = matrix(rnorm(n*10), n)
y = M1%*%rnorm(20, sd=0.3) + rnorm(n)
ans = solveRRBLUPMK(y, matrix(1, n, 1), list(M1, M2))
ans$Vu
#>            [,1]
#> [1,] 0.08170884
#> [2,] 0.00000000
```
