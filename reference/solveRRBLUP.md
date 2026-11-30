# Solve RR-BLUP

Solves a univariate mixed model of form \\y=X\beta+Mu+e\\, where \\u
\sim N(0,I\sigma^2_u)\\ and \\e \sim N(0,I\sigma^2_e)\\. The variance
components are estimated by REML (Patterson and Thompson 1971) using the
factored spectral approach of FaST-LMM (Lippert et al. 2011) .

## Usage

``` r
solveRRBLUP(y, X, M)
```

## Arguments

- y:

  a matrix with n rows and 1 column

- X:

  a matrix with n rows and x columns. Columns that are linearly
  dependent on the others are dropped and get a fixed effect of zero. An
  intercept, a column whose values are all the same, is always kept.

- M:

  a matrix with n rows and m columns

## Value

A list with the marker variance `Vu`, the residual variance `Ve`, the
fixed effects `beta` and the marker effects `u`.

## Details

REML is reduced to a one dimensional search over delta, the ratio of the
residual variance to the marker variance. FaST-LMM works with M\*M'
itself and re-estimates the fixed effects at every delta. One
decomposition therefore supplies the likelihood, the generalized least
squares solution for the fixed effects, and the BLUPs, and that
decomposition is taken in whichever of the two spaces is smaller. When
there are fewer markers than records the eigenvectors of M'\*M serve in
place of those of M\*M', the rank deficient directions are summarized
analytically, and no matrix larger than M is ever formed.

This is an independent implementation of the published method. It shares
no code with the FaST-LMM software distributed by Microsoft.

## References

Lippert C, Listgarten J, Liu Y, Kadie CM, Davidson RI, Heckerman D
(2011). “FaST linear mixed models for genome-wide association studies.”
*Nature Methods*, **8**(10), 833–835.
[doi:10.1038/nmeth.1681](https://doi.org/10.1038/nmeth.1681) .  
  
Patterson HD, Thompson R (1971). “Recovery of inter-block information
when block sizes are unequal.” *Biometrika*, **58**(3), 545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545) .
