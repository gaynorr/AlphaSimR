# Breeding value

Returns breeding values for all traits

## Usage

``` r
bv(pop, simParam = NULL, nThreads = NULL)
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

Breeding values derive from the breeding value parameterization of
genetic values. They have mean zero in `pop`, which supplies the
reference quantities used by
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
SP$addTraitAD(10, meanDD=0.5)

#Create population
pop = newPop(founderPop, simParam=SP)
bv(pop, simParam=SP)
#>             Trait1
#>  [1,]  1.776586638
#>  [2,]  0.550239934
#>  [3,]  0.218091270
#>  [4,] -0.009414399
#>  [5,]  0.833178793
#>  [6,]  0.349435089
#>  [7,] -0.570823257
#>  [8,] -1.750820574
#>  [9,]  0.111315827
#> [10,] -1.507789319
```
