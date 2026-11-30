# Hermite coefficients of the symmetric gamma transform

Computes the coefficients of
[`gammaTransform`](https://gaynorr.github.io/AlphaSimR/reference/gammaTransform.md)
in the basis of orthonormal Hermite polynomials

## Usage

``` r
gammaHermCoef(shape, nCoef = 51L)
```

## Arguments

- shape:

  gamma distribution shape parameter

- nCoef:

  number of coefficients, starting from order one

## Value

a vector of length nCoef whose k-th element is the coefficient of order
k
