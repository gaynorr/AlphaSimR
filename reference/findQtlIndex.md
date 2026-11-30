# Find trait QTL index

Finds the positions of a trait's QTL within the set of all active QTL.
The QTL of the trait are assumed to be a subset of the active QTL, so
every trait QTL is expected to be matched.

## Usage

``` r
findQtlIndex(activeQtl, traitQtl)
```

## Arguments

- activeQtl:

  a
  [`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md)
  representing all active QTL

- traitQtl:

  a
  [`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md)
  representing QTL for a trait of interest

## Value

an integer vector for relative positions of traitQtl on activeQtl
