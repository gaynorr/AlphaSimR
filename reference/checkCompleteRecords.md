# Check that every trait is recorded

The multiple trait models need every trait recorded on every individual.
Their solvers would stop on a missing value too, but not with a message
that says why, so the wrappers call this first. Every multiple trait
wrapper goes through it, so supporting missing records later starts
here.

## Usage

``` r
checkCompleteRecords(y)
```

## Arguments

- y:

  the matrix of responses
