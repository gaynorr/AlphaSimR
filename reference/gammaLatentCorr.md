# Latent correlation for gamma distributed effects

Finds the correlation matrix for the normal deviates that gives the
requested correlation after gamma distributed traits pass through
[`gammaTransform`](https://gaynorr.github.io/AlphaSimR/reference/gammaTransform.md)

## Usage

``` r
gammaLatentCorr(R, gamma, shape, nCoef = 51L)
```

## Arguments

- R:

  the requested correlation matrix

- gamma:

  indicator of whether trait should use a gamma distribution

- shape:

  gamma distribution shape parameter

- nCoef:

  number of Hermite coefficients used for each trait

## Value

a correlation matrix with the same dimensions as R

## Details

By Mehler's formula, when two standard normal deviates have correlation
rho, transformed deviates have correlation sum_k b_ik b_jk rho^k / (sd_i
sd_j), where b_ik are the Hermite coefficients of trait i's transform.
That series is inverted for each pair of traits with `uniroot`. Pairs of
normal traits and pairs with a requested correlation of zero are left
unchanged.

Traits whose effects have different distributions cannot reach every
correlation. When a requested correlation is beyond the attainable
maximum, the maximum is used and a warning is given. The returned matrix
may not be positive semi-definite, which
[`transMat`](https://gaynorr.github.io/AlphaSimR/reference/transMat.md)
handles.
