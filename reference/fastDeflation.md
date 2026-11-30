# Size of the deflation preconditioner

The number of records the deflation preconditioner of
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md),
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
and
[`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md)
with solver "cg" is estimated from, and the most eigenvalues it
deflates. The preconditioner costs about the square of the number of
records it is estimated from times the number of markers, and a cube of
the number of records for its eigendecomposition, while each iteration
it saves costs the number of records times the number of markers, so it
is estimated from five times the square root of the number of records.
On a breeding population of 50,000 records and 20,000 markers that was
the fastest choice, and anywhere between 1,000 and 1,500 records was
within five percent of it. Never more than 3000 records are used. The
records are evenly spaced through the population rather than sampled, so
that the preconditioner draws no random numbers and supplying Vu and Ve
leaves the random number stream where it was. The sizes are for one term
and trait. A model with more spreads the records over the traits and
caps the eigenvalues deflated at maxRank over the number of terms times
traits.

The models always call it with maxRank at its default. A maxRank of zero
turns the deflation off, leaving the models with their scaling of each
term and trait, which the tests reach by replacing this function for the
length of a test.

## Usage

``` r
fastDeflation(nRecords, maxRank = 1000L)
```

## Arguments

- nRecords:

  the number of records

- maxRank:

  the most eigenvalues deflated
