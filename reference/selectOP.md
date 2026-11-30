# Select open pollinating plants

This function models selection in an open pollinating plant population.
It allows for varying the percentage of selfing. The function also
provides an option for modeling selection as occurring before or after
pollination.

## Usage

``` r
selectOP(
  pop,
  nInd,
  nSeeds,
  probSelf = 0,
  pollenControl = FALSE,
  trait = 1,
  use = "pheno",
  selectTop = TRUE,
  candidates = NULL,
  simParam = NULL,
  nThreads = NULL,
  onShortfall = "warning",
  ...
)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)

- nInd:

  the number of plants to select

- nSeeds:

  number of seeds per plant

- probSelf:

  percentage of seeds expected from selfing. Value ranges from 0 to 1.

- pollenControl:

  are plants selected before pollination

- trait:

  the trait for selection. Either a number indicating a single trait or
  a function returning a vector of length nInd. The function must work
  on a vector or matrix of `use` values as `trait(pop@use, ...)` -
  depending on what `use` is. See the examples and
  [`selIndex`](https://gaynorr.github.io/AlphaSimR/reference/selIndex.md).

- use:

  the selection criterion. Either a character (genetic values "gv",
  estimated breeding values "ebv", breeding values "bv", phenotypes
  "pheno", or randomly "rand") or a function returning a vector of
  length nInd. The function must work on `pop` as `use(pop, trait, ...)`
  or as `trait(pop@use, ...)` depending on what `trait` is. See the
  examples.

- selectTop:

  selects highest values if true. Selects lowest values if false.

- candidates:

  an optional vector of eligible selection candidates.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- onShortfall:

  what to do when fewer suitable candidates are available than
  requested. "warning" (the default) warns and returns all of them,
  "error" stops, and "none" returns them silently.

- ...:

  additional arguments if using a function for `trait` and `use`

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)

## See also

Other mating functions:
[`hybridCross()`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md),
[`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md),
[`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md),
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
[`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md),
[`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md),
[`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md),
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md),
[`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md),
[`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)

Other selection functions:
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`selectFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectFam.md),
[`selectInd()`](https://gaynorr.github.io/AlphaSimR/reference/selectInd.md),
[`selectOC()`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md),
[`selectWithinFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectWithinFam.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)

#Create population
pop = newPop(founderPop, simParam=SP)

#Create new population by selecting the best 3 plant
#Assuming 50% selfing in plants and 10 seeds per plant
pop2 = selectOP(pop, nInd=3, nSeeds=10, probSelf=0.5, simParam=SP)
```
