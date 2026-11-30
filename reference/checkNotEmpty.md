# Stop if a population has no individuals

The selection functions index candidates as 1:nInd, which is c(1, 0) for
an empty population, so without this check they fail later with messages
that say nothing about the cause.

## Usage

``` r
checkNotEmpty(pop, call = sys.call(-1))
```

## Arguments

- pop:

  a population

- call:

  the call to report
