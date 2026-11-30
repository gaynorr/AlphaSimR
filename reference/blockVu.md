# Marker variances of a multiple trait multikernel fit

Stores the covariance matrices among traits of each random term of a
multiple trait fit as one block diagonal matrix, so they fit the Vu slot
of
[`RRsol-class`](https://gaynorr.github.io/AlphaSimR/reference/RRsol-class.md).
The blocks are in the order of the terms, and the rows and columns are
named "term:trait".

## Usage

``` r
blockVu(Vu, terms, traits)
```

## Arguments

- Vu:

  a list of covariance matrices, one per term

- terms:

  the names of the terms

- traits:

  the names of the traits
