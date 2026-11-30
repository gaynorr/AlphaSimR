# Variance components for a fast multikernel model

Puts Vu and Ve in the form the conjugate gradient route of
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
and
[`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md)
passes to C++: a list with one nTraits by nTraits matrix per random
term, and an nTraits by nTraits matrix. For one trait, Vu may be a
vector with one value per term, and for several traits a list of
covariance matrices or the block diagonal matrix held in the Vu slot of
a fit, so a fit's own values can be passed back. When either is NULL,
both are estimated, and placeholders are returned.

## Usage

``` r
fastMKVarComp(Vu, Ve, nTerm, nTraits)
```

## Arguments

- Vu:

  the marker effect variances, or NULL

- Ve:

  the error variance, or NULL

- nTerm:

  the number of random terms of the model

- nTraits:

  the number of traits fitted
