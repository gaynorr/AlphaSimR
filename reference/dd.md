# Dominance deviations

Returns dominance deviations for all traits

## Usage

``` r
dd(pop, simParam = NULL, nThreads = NULL)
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

An nInd by nTraits matrix.

## Details

Dominance deviations derive from the breeding value parameterization of
genetic values. They have mean zero in `pop`, which supplies the
reference quantities used by
[`genParam`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md).
Evaluating the same individual in a different population can therefore
change returned values.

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
dd(pop, simParam=SP)
#>            Trait1
#>  [1,]  0.34579544
#>  [2,] -0.19405814
#>  [3,] -0.19665467
#>  [4,] -0.20656672
#>  [5,]  0.03482464
#>  [6,] -0.04218188
#>  [7,]  0.20881293
#>  [8,]  0.04709423
#>  [9,] -0.19755576
#> [10,]  0.20048993
```
