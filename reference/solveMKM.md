# Solve Multikernel Model

Solves a univariate mixed model with multiple random effects, \\y =
X\beta + \sum_i Z_i u_i + e\\, where \\u_i\\ has covariance \\K_i
V\_{u_i}\\ and \\e\\ has covariance \\I V_e\\. The variance components
are estimated by average information REML (Gilmour et al. 1995; Johnson
and Thompson 1995) .

## Usage

``` r
solveMKM(y, X, Zlist, Klist, maxIter = 40L, tol = 1e-04)
```

## Arguments

- y:

  a matrix with n rows and 1 column

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- Zlist:

  a list of Z matrices

- Klist:

  a list of K matrices

- maxIter:

  maximum number of iterations

- tol:

  tolerance for convergence

## Value

A list with the variance components `Vu` (one per random term) and `Ve`,
the fixed effects `beta`, a list `u` of BLUPs for each random term, the
restricted log-likelihood `LL` at the estimates, and the number of
iterations `iter`. `LL` is \\-\frac{1}{2}\[(n-p)\log(2\pi) + \log\|V\| +
\log\|X'V^{-1}X\| + y'Py\]\\, where p is the rank of X; it excludes the
\\\log\|X'X\|\\ term.

## Details

The model is fitted in whichever of two equivalent ways is cheaper. When
the random terms have more levels in total than there are records, it
works with the variance matrix of the records, \\V = \sum_i V\_{u_i} Z_i
K_i Z_i' + I V_e\\. Otherwise it works with Henderson's mixed model
equations, writing each \\K_i\\ as \\F_i F_i'\\ over its positive
eigenvalues, so a singular \\K_i\\ is allowed. Both give the same
estimates; only the time and memory they need differ. Each \\K_i\\ must
be positive semidefinite.

Iteration starts with half of the residual variance from a least squares
fit of X assigned to the error and half shared equally among the random
terms. A step that would lower the likelihood is halved, and an EM-REML
step is used if halving does not help. Variance components are kept
non-negative: a component that reaches zero stays there for as long as
the likelihood would fall by increasing it. Iteration stops when the
change in log-likelihood and the relative change in the variance
components are both below `tol`, and a warning is given if `maxIter` is
reached first.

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
#Two kernels from two sets of markers
set.seed(1)
n = 16
M1 = matrix(rnorm(n*20), n)
M2 = matrix(rnorm(n*20), n)
y = M1%*%rnorm(20, sd=0.3) + M2%*%rnorm(20, sd=0.3) + rnorm(n)
Z = diag(n)
K = list(tcrossprod(M1)/20, tcrossprod(M2)/20)
ans = solveMKM(y, matrix(1, n, 1), list(Z, Z), K)
ans$Vu
#>           [,1]
#> [1,] 0.5736878
#> [2,] 1.9023232
```
