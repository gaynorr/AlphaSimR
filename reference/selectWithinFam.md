# Select individuals within families

Selects a subset of nInd individuals from each full-sib family within a
population. Will return all individuals from a full-sib family if it has
less than or equal to nInd individuals.

## Usage

``` r
selectWithinFam(
  pop,
  nInd,
  trait = 1,
  use = "pheno",
  sex = "B",
  famType = "B",
  selectTop = TRUE,
  returnPop = TRUE,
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
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
  [`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)

- nInd:

  the number of individuals to select within a family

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

- sex:

  which sex to select. Use "B" for both, "F" for females and "M" for
  males. If the simulation is not using sexes, the argument is ignored.

- famType:

  which type of family to select. Use "B" for full-sib families, "F" for
  half-sib families on female side and "M" for half-sib families on the
  male side. An individual whose family is not known, because a parent
  defining it is unknown ("0" or `NA`), is treated as a family of its
  own. For "B", that is either parent.

- selectTop:

  selects highest values if true. Selects lowest values if false.

- returnPop:

  should results be returned as a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md).
  If FALSE, only the index of selected individuals is returned.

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

  what to do when a family has fewer suitable candidates than `nInd`.
  "warning" (the default) warns and returns all of that family's
  candidates, "error" stops, and "none" returns them silently. Use
  "none" when `nInd` is meant as a cap on family size, so that small
  families are expected.

- ...:

  additional arguments if using a function for `trait` and `use`

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
or
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)

## See also

Other selection functions:
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`selectFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectFam.md),
[`selectInd()`](https://gaynorr.github.io/AlphaSimR/reference/selectInd.md),
[`selectOC()`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md)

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

#Create 3 biparental families with 10 progeny
pop2 = randCross(pop, nCrosses=3, nProgeny=10, simParam=SP)

#Select best individual per family
pop3 = selectWithinFam(pop2, 1, simParam=SP)
```
