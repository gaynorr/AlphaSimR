# Fast RR-BLUP fit

[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) with
solver "cg", which solves the mixed model equations by preconditioned
conjugate gradient and estimates the variance components by REML on
every record, as the conjugate gradient route of
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
does, with a single additive term. See
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) for
what it fits and for its arguments. simParam and nThreads have already
been resolved by the caller.

## Usage

``` r
fitFastRRBLUP(
  pop,
  y,
  traits,
  snpChip,
  useQtl,
  maxIter,
  Vu,
  Ve,
  estVarComp,
  simParam,
  nThreads
)
```

## Arguments

- pop:

  the training population

- y:

  the response, as getResponse returns it

- traits:

  the trait or traits to model, as given to RRBLUP

- snpChip:

  the SNP chip, or trait whose QTL, to use

- useQtl:

  whether QTL genotypes are used instead of a SNP chip

- maxIter:

  maximum number of conjugate gradient iterations

- Vu:

  marker effect variance or covariance matrix, or NULL

- Ve:

  error variance or covariance matrix, or NULL

- estVarComp:

  whether the variance components are estimated, starting from Vu and Ve
  when they are supplied, or Vu and Ve are held fixed

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)

- nThreads:

  number of threads
