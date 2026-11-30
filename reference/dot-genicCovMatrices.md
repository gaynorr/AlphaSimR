# Genic covariance matrices between traits

Forms the genic covariances between traits, and their adjustments for
departures from Hardy-Weinberg genotype frequencies, from the per-locus
tables returned by `calcGenParamMulti` with `locusTables=TRUE`. Used by
[`genParam`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md).

## Usage

``` r
.genicCovMatrices(tabs, traits, pop)
```

## Arguments

- tabs:

  a list with one element per trait, the `tables` returned for that
  trait

- traits:

  the list of traits, in the same order

- pop:

  the population the tables were calculated in

## Value

a list of nTraits by nTraits matrices: `A`, `D` and `AA`, the genic
covariances under Hardy-Weinberg and linkage equilibrium, and `A_HW`,
`D_HW` and `AA_HW`, the genic covariances under the observed marginal
genotype frequencies less those under Hardy-Weinberg frequencies

## Details

A genic covariance is a sum over loci of the product of two traits'
statistical values at each genotype, weighted by the genotype
frequencies, which belong to the locus rather than to either trait. A
trait contributes nothing at a locus where it has no QTL, so traits on
disjoint QTL have no genic covariance. Additive-by-additive deviations
are defined for pairs of loci, and two traits' deviations only covary
where both traits pair the same two loci, because a deviation averages
to zero over either locus of its pair. The sums are taken in R, in a
fixed order, so that they do not depend on BLAS threading.
