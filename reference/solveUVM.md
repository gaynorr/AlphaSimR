# Solve Univariate Model

Solves a univariate mixed model of form \\y=X\beta+Zu+e\\, where \\u
\sim N(0,K\sigma^2_u)\\ and \\e \sim N(0,I\sigma^2_e)\\. The variance
components are estimated by REML (Patterson and Thompson 1971) using the
spectral approach of FaST-LMM (Lippert et al. 2011) , applied to
\\ZKZ'\\. The fixed effects are the generalized least squares estimates
and the random effects are the BLUPs (Henderson 1975) , both at the
estimated variance components.

## Usage

``` r
solveUVM(y, X, Z, K)
```

## Arguments

- y:

  a matrix with n rows and 1 column

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- Z:

  a matrix with n rows and m columns

- K:

  a positive semidefinite matrix with m rows and m columns. Eigenvalues
  that are negative only at rounding level are treated as zero.

## Value

A list with the random effect variance `Vu`, the residual variance `Ve`,
the fixed effects `beta`, the BLUPs `u` of the m levels, and the
restricted log-likelihood `LL`. `LL` is
\$\$-\frac{1}{2}\left\[(n-p)\log(2\pi)+\log\|V\|+\log\|X'V^{-1}X\|+y'Py\right\]\$\$
for \\V=ZKZ'\sigma^2_u+I\sigma^2_e\\, \\p\\ the rank of \\X\\ and
\\P=V^{-1}-V^{-1}X(X'V^{-1}X)^{-1}X'V^{-1}\\, with \\X\\ reduced to the
columns that are kept. It excludes the \\\log\|X'X\|\\ term that some
definitions include.

## Details

The decomposition is taken in whichever space is smaller. When there are
fewer levels than records, \\ZKZ'\\ is never formed: its nonzero
eigenvalues are found from \\K\\ and \\Z'Z\\, and the directions in
which it is zero are summarized analytically. \\K\\ may be singular, and
records may repeat levels.

## References

Henderson CR (1975). “Best linear unbiased estimation and prediction
under a selection model.” *Biometrics*, **31**(2), 423–447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430) .  
  
Lippert C, Listgarten J, Liu Y, Kadie CM, Davidson RI, Heckerman D
(2011). “FaST linear mixed models for genome-wide association studies.”
*Nature Methods*, **8**(10), 833–835.
[doi:10.1038/nmeth.1681](https://doi.org/10.1038/nmeth.1681) .  
  
Patterson HD, Thompson R (1971). “Recovery of inter-block information
when block sizes are unequal.” *Biometrika*, **58**(3), 545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545) .
