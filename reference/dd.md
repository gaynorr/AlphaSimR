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
#>             Trait1
#>  [1,] -0.036104144
#>  [2,] -0.004134107
#>  [3,] -0.251215996
#>  [4,] -0.189347218
#>  [5,]  0.123646388
#>  [6,]  0.014407541
#>  [7,]  0.160792289
#>  [8,] -0.469580491
#>  [9,]  0.694163962
#> [10,] -0.042628224
```
