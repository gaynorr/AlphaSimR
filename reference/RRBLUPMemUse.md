# RRBLUP Memory Usage

Estimates the amount of RAM needed to fit one of AlphaSimR's genomic
selection models to a training population of a given size. The estimate
covers the matrices the solvers hold at their peak, which is what
decides whether a model can be fitted at all. It does not cover the
population object itself or anything else in the R session, so it is a
lower bound on what the whole simulation needs. Every model reads its
markers straight from the population's genotypes, so fitting one does
not copy the genotypes of the loci that are not markers.

## Usage

``` r
RRBLUPMemUse(
  nInd,
  nMarker,
  model = "RRBLUP",
  nTraits = 1L,
  nFixEff = 1L,
  solver = c("cg", "direct"),
  useEM = TRUE
)
```

## Arguments

- nInd:

  the number of individuals in the training population

- nMarker:

  the number of markers per individual

- model:

  the model being fitted, given as the name of the function that fits
  it. One of "RRBLUP", "RRBLUP2", "RRBLUP_D", "RRBLUP_D2", "RRBLUP_GCA",
  "RRBLUP_GCA2", "RRBLUP_SCA" or "RRBLUP_SCA2". The older values "REG",
  "GCA" and "SCA" are still accepted and are read as "RRBLUP",
  "RRBLUP_GCA" and "RRBLUP_SCA", and "fastRRBLUP" is read as "RRBLUP"
  with solver "cg".

- nTraits:

  the number of traits fitted at once.
  [`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md),
  [`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
  [`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
  and
  [`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md)
  fit more than one; the numbered models fit one.

- nFixEff:

  the number of fixed effect levels, which is the number of distinct
  values in the population's fixEff slot.

- solver:

  the solver of
  [`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md),
  [`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
  [`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
  and
  [`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md):
  "cg", conjugate gradient, their default and this one's, or "direct".
  Ignored by every other model.

- useEM:

  whether the variance components will be estimated. FALSE is for a
  numbered model with useEM FALSE, or for an unnumbered model with
  estVarComp FALSE, which solves without estimating them. With solver
  "direct" that is for one trait only. Starting values do not change the
  memory needed.

## Value

Returns an estimate for the required gigabytes of RAM

## Details

The models differ in what they have to hold in memory, and the
differences are large enough to decide which one is usable.

[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) with
solver "direct" decomposes a square matrix whose dimensions are the
smaller of the number of records and the number of markers, because a
matrix and its transpose share their nonzero eigenvalues. Fitted to
several traits, it does the same, decomposing the cross product of the
markers when they are fewer than the records.

The numbered models estimate variance components with Henderson's mixed
model equations, whose coefficient matrix is square with dimensions
equal to the number of fixed effects plus the number of random effects,
so they grow with the number of markers rather than the number of
records. Estimating variance components needs the trace of part of the
inverse of that matrix, which is reached through the inverse of its
Cholesky factor, so it costs one more matrix of the same size.

With the variance components fixed, which is useEM false, the numbered
models write the model on the records instead when there are fewer
records than marker effects, so their estimate depends on useEM, and
with useEM false it grows with the number of records once the marker
effects outnumber them. The unnumbered models given Vu and Ve with
solver "direct" use the solver of the REML fit of the GCA, SCA and
dominance models, with a single term for
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md), and
are estimated as that fit is, which is an upper bound.

The four unnumbered models with solver "cg" hold the markers packed to
one bit per allele, assumed here to be a diploid's two bits per marker,
and no square matrix of the markers or the records.
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) has
one random term, the dominance and GCA models two and the SCA model
three. Their iteration holds a few matrices of markers by terms and
traits. It also holds the eigenvectors its preconditioner deflates, each
with one value per marker, term and trait, in as much memory as 1,000
eigenvectors of one term and trait. The variance components are
estimated on every record, which solves the records together with five
sets of simulated records, so the iteration holds six times as much,
along with the random deviates the simulated records are made from.
Between the solves, the step for several traits holds a vector of
markers by terms and traits and a vector of records by traits for each
covariance parameter, whose number grows with the square of the number
of traits.

The GCA, SCA and dominance models fit more than one random effect. They
work with whichever of two forms is cheaper: a square matrix of the
records, holding several of them when there are more marker effects than
records, or Henderson's equations, whose coefficient matrix grows with
the number of marker effects, when there are fewer. They are the most
demanding of the set when the marker effects outnumber the records.
Fitted to several traits, both forms grow with the number of traits: the
square matrix of the records has one row per record and trait, and
Henderson's equations one per marker effect and trait, so the memory
needed grows with the square of the number of traits.

## Examples

``` r
RRBLUPMemUse(nInd=1000, nMarker=5000)
#> [1] 0.02390445

# The same training data, fitted several ways
RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP")
#> [1] 0.0228837
RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP", solver="direct")
#> [1] 0.25
RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP_SCA", solver="direct")
#> [1] 1.93048
RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP_SCA")
#> [1] 0.05761106

# RRBLUP fitted directly with more markers than records, estimating the
# variance components and given them
RRBLUPMemUse(nInd=1000, nMarker=10000, model="RRBLUP", solver="direct")
#> [1] 0.13
RRBLUPMemUse(nInd=1000, nMarker=10000, model="RRBLUP", solver="direct",
             useEM=FALSE)
#> [1] 0.138
```
