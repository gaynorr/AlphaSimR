# Additive genetic variance

Returns additive genetic variance for all traits

## Usage

``` r
varA(pop, simParam = NULL, nThreads = NULL)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

An nTraits by nTraits matrix of variances and covariances between
traits.

## Details

This is the variance of additive genetic (breeding) values in `pop`.
Variances and covariances use the population divisor `nInd`, rather than
the sample divisor `nInd - 1` (see
[`popVar`](https://gaynorr.github.io/AlphaSimR/reference/popVar.md)).

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitAD(10, meanDD=0.5)

#Create population
pop = newPop(founderPop, simParam=SP)
varA(pop, simParam=SP)
#>        Trait1
#> Trait1      1
```
