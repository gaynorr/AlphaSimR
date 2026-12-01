# Add additive traits

Randomly assigns eligible QTLs for one or more additive traits. If
simulating more than one trait, all traits will be pleiotropic with
correlated additive genotypic effects.

## Usage

    SP$addTraitA(
      nQtlPerChr,
      mean = 0,
      var = 1,
      corA = NULL,
      gamma = FALSE,
      shape = 1,
      force = FALSE,
      name = NULL,
      nThreads = NULL
    )

## Arguments

- `nQtlPerChr`:

  number of QTLs per chromosome. Can be a single value or nChr values.

- `mean`:

  a vector of requested founder means (mean genetic values) for one or
  more traits

- `var`:

  a vector of desired genetic variances in the founder population for
  one or more traits

- `corA`:

  a matrix of correlations between additive genotypic effects

- `gamma`:

  should a gamma distribution be used instead of normal

- `shape`:

  the shape parameter for the gamma distribution (the rate/scale
  parameter of the gamma distribution is accounted for via the desired
  level of genetic variance, the var argument)

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing.

- `name`:

  optional name for trait(s)

- `nThreads`:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `self$nThreads`.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
```
