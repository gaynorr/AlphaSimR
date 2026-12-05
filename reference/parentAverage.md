# Calculate parent average

Calculate parent average

## Usage

``` r
parentAverage(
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
  with individuals whose parent average will be calculated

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

a matrix of parent averages with dimensions nInd by nTraits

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
parentAverage(pop2, parents = pop, simParam = SP)
#>           Trait1
#>  [1,]  1.0882805
#>  [2,]  1.0882805
#>  [3,]  0.6288224
#>  [4,]  0.6288224
#>  [5,]  0.9952569
#>  [6,]  0.9952569
#>  [7,]  0.0962866
#>  [8,]  0.0962866
#>  [9,]  0.1862914
#> [10,]  0.1862914
#> [11,]  0.6850142
#> [12,]  0.6850142
#> [13,] -1.2808103
#> [14,] -1.2808103
#> [15,] -0.2139561
#> [16,] -0.2139561
#> [17,]  0.2255561
#> [18,]  0.2255561
#> [19,]  0.5491523
#> [20,]  0.5491523
parentAverage(pop2, mothers = pop, fathers = pop, simParam = SP)
#>           Trait1
#>  [1,]  1.0882805
#>  [2,]  1.0882805
#>  [3,]  0.6288224
#>  [4,]  0.6288224
#>  [5,]  0.9952569
#>  [6,]  0.9952569
#>  [7,]  0.0962866
#>  [8,]  0.0962866
#>  [9,]  0.1862914
#> [10,]  0.1862914
#> [11,]  0.6850142
#> [12,]  0.6850142
#> [13,] -1.2808103
#> [14,] -1.2808103
#> [15,] -0.2139561
#> [16,] -0.2139561
#> [17,]  0.2255561
#> [18,]  0.2255561
#> [19,]  0.5491523
#> [20,]  0.5491523
```
