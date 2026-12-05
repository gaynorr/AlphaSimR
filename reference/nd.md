# Non-additive deviations

Returns non-additive deviations for all traits (includes dominance and
epistatic deviations)

## Usage

``` r
nd(pop, simParam = NULL, nThreads = NULL)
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

Non-additive deviations derive from the breeding value parameterization
of genetic values. They have mean zero in `pop`, which supplies the
reference quantities used by
[`genParam`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md).
Evaluating the same individual in a different population can therefore
change its returned values. The total non-additive deviation is
`nd = dd + aa`.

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
cbind(dd(pop, simParam=SP),
      aa(pop, simParam=SP),
      nd(pop, simParam=SP))
#>            Trait1      Trait1      Trait1
#>  [1,]  0.53176369 -0.07328007  0.45848361
#>  [2,]  0.12994922 -0.06571054  0.06423868
#>  [3,]  0.01250376  0.12905420  0.14155796
#>  [4,] -0.14798618 -0.18818228 -0.33616846
#>  [5,] -0.03693866  0.06211992  0.02518127
#>  [6,]  0.02255132  0.11025572  0.13280704
#>  [7,] -0.34114130  0.18684997 -0.15429132
#>  [8,] -0.07336966 -0.07815310 -0.15152276
#>  [9,]  0.03888920  0.08896348  0.12785268
#> [10,] -0.13622141 -0.17191730 -0.30813871
```
