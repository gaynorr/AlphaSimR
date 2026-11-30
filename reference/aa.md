# Additive-by-additive epistatic deviations

Returns additive-by-additive epistatic deviations for all traits

## Usage

``` r
aa(pop, simParam = NULL, nThreads = NULL)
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

Additive-by-additive epistatic deviations derive from the breeding value
parameterization of genetic values. They have mean zero in `pop`, which
supplies the reference quantities used by
[`genParam`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md).
Evaluating the same individual in a different population can therefore
change its returned values.

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitADE(10, meanDD=0.5, relAA=0.2)

#Create population
pop = newPop(founderPop, simParam=SP)
aa(pop, simParam=SP)
#>           Trait1
#>  [1,] -0.1455190
#>  [2,] -0.4919093
#>  [3,]  0.3130570
#>  [4,] -0.1411642
#>  [5,]  0.1229540
#>  [6,]  1.1153266
#>  [7,]  0.2719886
#>  [8,] -1.2534645
#>  [9,] -0.1058802
#> [10,]  0.3146108
```
