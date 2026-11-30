# Returns a vector response from a population

Returns a vector response from a population

## Usage

``` r
getResponse(pop, trait, use, simParam = NULL, nThreads = NULL, ...)
```

## Arguments

- pop:

  an object of class Pop or HybridPop

- trait:

  a vector or custom function

- use:

  a character ("rand", "gv", "ebv", "pheno", or "bv"; note that "bv"
  doesn't work on class HybridPop)

- simParam:

  simulation parameters. Only used when `use="bv"`. If `NULL`, the
  function uses the object named `SP` from the global environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- ...:

  are additional arguments passed to trait when trait is a function
