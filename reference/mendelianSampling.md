# Calculate Mendelian sampling

Calculate Mendelian sampling

## Usage

``` r
mendelianSampling(
  pop,
  parents = NULL,
  mothers = NULL,
  fathers = NULL,
  use = "gv",
  simParam = NULL,
  nThreads = NULL
)
```

## Arguments

- pop:

  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  with individuals whose Mendelian samplings will be calculated

- parents:

  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  with mothers and fathers of individuals in `pop`; if `NULL` must
  provide `mothers` and `fathers`

- mothers:

  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  with mothers of individuals in `pop`; if `NULL` must provide `parents`

- fathers:

  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  with fathers of individuals in `pop`; if `NULL` must provide `parents`

- use:

  character, calculate using
  `"`[`gv`](https://gaynorr.github.io/AlphaSimR/reference/gv.md)`"`,
  `"`[`ebv`](https://gaynorr.github.io/AlphaSimR/reference/ebv.md)`"`,
  or
  `"`[`pheno`](https://gaynorr.github.io/AlphaSimR/reference/pheno.md)`"`

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

a matrix of Mendelian samplings with dimensions nInd by nTraits

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitAD(10, meanDD=0.5)
SP$setVarE(h2=0.5)

#Create population
pop = newPop(founderPop, simParam=SP)
pop2 = randCross(pop, nCrosses=10, nProgeny=2, simParam=SP)
mendelianSampling(pop2, parents = pop, simParam = SP)
#>            Trait1
#>  [1,] -0.30002470
#>  [2,] -0.63823696
#>  [3,]  0.16803069
#>  [4,]  0.25654064
#>  [5,]  0.23117222
#>  [6,] -0.41563695
#>  [7,] -0.93945446
#>  [8,]  1.57677467
#>  [9,] -1.18965145
#> [10,]  0.29576622
#> [11,]  0.24437139
#> [12,]  0.10994130
#> [13,]  0.65879095
#> [14,] -0.80350185
#> [15,] -0.54557952
#> [16,] -0.20512714
#> [17,] -0.06990769
#> [18,] -0.14587404
#> [19,]  1.13920263
#> [20,]  1.58752322
mendelianSampling(pop2, mothers = pop, fathers = pop, simParam = SP)
#>            Trait1
#>  [1,] -0.30002470
#>  [2,] -0.63823696
#>  [3,]  0.16803069
#>  [4,]  0.25654064
#>  [5,]  0.23117222
#>  [6,] -0.41563695
#>  [7,] -0.93945446
#>  [8,]  1.57677467
#>  [9,] -1.18965145
#> [10,]  0.29576622
#> [11,]  0.24437139
#> [12,]  0.10994130
#> [13,]  0.65879095
#> [14,] -0.80350185
#> [15,] -0.54557952
#> [16,] -0.20512714
#> [17,] -0.06990769
#> [18,] -0.14587404
#> [19,]  1.13920263
#> [20,]  1.58752322
```
