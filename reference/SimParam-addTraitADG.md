# Add additive and dominance traits with GxE

Randomly assigns eligible QTLs for a trait with dominance and GxE.

## Usage

    SP$addTraitADG(
      nQtlPerChr,
      mean = 0,
      var = 1,
      varEnv = 0,
      varGxE = 1e-06,
      meanDD = 0,
      varDD = 0,
      corA = NULL,
      corDD = NULL,
      corGxE = NULL,
      useVarA = TRUE,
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

- `varGxE`:

  a vector of total genotype-by-environment variances for the traits

- `varEnv`:

  a vector of environmental variances for one or more traits

- `meanDD`:

  mean dominance degree

- `varDD`:

  variance of dominance degree

- `corA`:

  a matrix of correlations between additive genotypic effects

- `corDD`:

  a matrix of correlations between dominance degrees

- `corGxE`:

  a matrix of correlations between genotype-by-environment genotypic
  effects

- `useVarA`:

  if `TRUE`, scale genotypic effects to achieve the requested additive
  genetic variance (variance of breeding values) in the founder
  population. If `FALSE`, use total genetic variance (variance of
  genetic values).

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
SP$addTraitADG(10, meanDD=0.5, varGxE=2)
```
