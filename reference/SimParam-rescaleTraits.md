# Rescale traits

Linearly scales all traits to achieve desired values of means and
variances in the founder population.

## Note

By default the founder population is the population used to initialize
the SimParam object. This population can be changed by replacing the
population in the founderPop slot. You must run
[`resetPop`](https://gaynorr.github.io/AlphaSimR/reference/resetPop.md)
on any existing populations to obtain the new trait values. The error
variances are not rescaled, so set them again with
[`setVarE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setVarE.md)
before generating phenotypes.

## Usage

    SP$rescaleTraits(
      mean = 0,
      var = 1,
      varEnv = NULL,
      varGxE = NULL,
      useVarA = TRUE,
      nThreads = NULL
    )

## Arguments

- `mean`:

  a vector of requested mean genetic values in the founder population

- `var`:

  a vector of requested genetic variances in the founder population

- `varEnv`:

  a vector of new environmental variances for traits with GxE. If
  `NULL`, 0 is used unless `varGxE` is also `NULL`.

- `varGxE`:

  a vector of new GxE variances. If `NULL`, 1e-6 is used unless `varEnv`
  is also `NULL`. When both are `NULL`, the GxE effects are left as they
  are.

- `useVarA`:

  if `TRUE`, scale genotypic effects to achieve the requested additive
  genetic variance (variance of breeding values) in the founder
  population. If `FALSE`, use total genetic variance (variance of
  genetic values).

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

#Create population
pop = newPop(founderPop, simParam=SP)
meanG(pop)
#>        Trait1 
#> -5.551115e-18 

#Change mean to 1
SP$rescaleTraits(mean=1)
#Run resetPop for change to take effect
pop = resetPop(pop, simParam=SP)
meanG(pop)
#> Trait1 
#>      1 
```
