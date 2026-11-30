# Variance components from an earlier fit

Takes Vu and Ve from a fit passed to a model as varComp, after checking
that it was fitted with the same model, to the same number of traits and
on the same markers. Vu is the variance of a marker effect, so it
carries over only to the markers it was estimated on. A fit that records
no model, as one created directly or saved before the model slot
existed, cannot be checked and is refused.

## Usage

``` r
varCompFromFit(varComp, Vu, Ve, model, nTraits, lociPerChr, lociLoc)
```

## Arguments

- varComp:

  the earlier fit, an object of
  [`RRsol-class`](https://gaynorr.github.io/AlphaSimR/reference/RRsol-class.md)

- Vu:

  the Vu argument of the model, which must be NULL

- Ve:

  the Ve argument of the model, which must be NULL

- model:

  the name of the model being fitted

- nTraits:

  the number of traits being fitted

- lociPerChr:

  the number of markers on each chromosome

- lociLoc:

  the positions of the markers on their chromosomes
