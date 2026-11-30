# Sample individuals for the pull\*Af functions

Checks the sample argument of the pull\*Af functions and draws that many
individuals from the population at random. Each population in a MultiPop
is checked on its own, so the error names the shortfall in the
population that is too small.

## Usage

``` r
samplePop(pop, sample)
```

## Arguments

- pop:

  an object of
  [`RawPop-class`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)

- sample:

  either NULL for all individuals or a single whole number from 1 to
  nInd(pop)

## Value

pop, or a random subset of sample individuals from it
