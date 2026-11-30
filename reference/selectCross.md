# Select and randomly cross

This is a wrapper that combines the functionalities of
[`randCross`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md)
and
[`selectInd`](https://gaynorr.github.io/AlphaSimR/reference/selectInd.md).
The purpose of this wrapper is to combine both selection and crossing in
one function call that minimizes the amount of intermediate populations
created. This reduces RAM usage and simplifies code writing. Note that
this wrapper does not provide the full functionality of either function.

## Usage

``` r
selectCross(
  pop,
  nInd = NULL,
  nFemale = NULL,
  nMale = NULL,
  nCrosses,
  nProgeny = 1,
  trait = 1,
  use = "pheno",
  selectTop = TRUE,
  simParam = NULL,
  nThreads = NULL,
  ...,
  balance = TRUE,
  restrInbr = FALSE,
  inbrTarget = 0.01,
  inbrType = "relative",
  snpChip = 1,
  useQtl = FALSE,
  usePed = FALSE,
  onShortfall = "warning"
)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- nInd:

  the number of individuals to select. These individuals are selected
  without regard to sex and it supersedes values for nFemale and nMale.
  Thus if the simulation uses sexes, it is likely better to leave this
  value as NULL and use nFemale and nMale instead.

- nFemale:

  the number of females to select. This value is ignored if nInd is set.

- nMale:

  the number of males to select. This value is ignored if nInd is set.

- nCrosses:

  total number of crosses to make

- nProgeny:

  number of progeny per cross

- trait:

  the trait for selection. Either a number indicating a single trait or
  a function returning a vector of length nInd.

- use:

  select on genetic values "gv", estimated breeding values "ebv",
  breeding values "bv", phenotypes "pheno", or randomly "rand"

- selectTop:

  selects highest values if true. Selects lowest values if false.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- ...:

  additional arguments if using a function for trait

- balance:

  if using sexes, this option will balance the number of progeny per
  parent. This argument occurs after ..., so the argument name must be
  matched exactly.

- restrInbr:

  should selection restrict the expected increase in fixation, using
  [`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md).
  If FALSE, parents are selected by truncation on `trait` and `use`.
  This argument occurs after ..., so the argument name must be matched
  exactly.

- inbrTarget:

  the target for expected fixation when `restrInbr=TRUE`. Its meaning
  depends on `inbrType`. The default of 0.01 with `inbrType="relative"`
  allows a loss of 1% of the current heterozygosity per generation,
  which corresponds to an effective population size of 50 for a diploid.
  See
  [`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md).
  This argument occurs after ..., so the argument name must be matched
  exactly.

- inbrType:

  either "relative", where `inbrTarget` is the allowed increase in
  expected fixation as a proportion of the remaining heterozygosity in
  `pop`, or "absolute", where `inbrTarget` is the maximum allowed
  expected fixation. This argument occurs after ..., so the argument
  name must be matched exactly.

- snpChip:

  an integer indicating which SNP chip genotypes are used to measure
  expected fixation when `restrInbr=TRUE`. This argument occurs after
  ..., so the argument name must be matched exactly.

- useQtl:

  should QTL genotypes be used instead of a SNP chip to measure expected
  fixation. If TRUE, snpChip specifies which trait's QTL to use. This
  argument occurs after ..., so the argument name must be matched
  exactly.

- usePed:

  should the pedigree relationship matrix of
  [`pedigreeA`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeA.md)
  be used instead of genotypes to measure expected fixation when
  `restrInbr=TRUE`. The pedigree must have been tracked from the start
  of the simulation, see
  [`setTrackPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackPed.md).
  If TRUE, `snpChip` is ignored and `useQtl` must be FALSE. This
  argument occurs after ..., so the argument name must be matched
  exactly.

- onShortfall:

  what to do when fewer suitable candidates are available than
  requested. "warning" (the default) warns and uses all of them, "error"
  stops, and "none" uses them silently. This argument occurs after ...,
  so the argument name must be matched exactly.

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

## Details

When `restrInbr=TRUE`, parents are selected with
[`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md),
an approximation to optimal contribution selection that maximizes merit
while restricting the expected increase in fixation. They are then
crossed at random, exactly as when `restrInbr=FALSE`. See
[`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md)
for the method, for how `inbrTarget` and `inbrType` set the target, and
for how the restriction differs with `usePed=TRUE`.

The method assumes every selected parent contributes equally to the next
generation. Setting `nInd` when the simulation uses sexes only
approximates this, because crosses must be between sexes, so a warning
is given.

## See also

Other mating functions:
[`hybridCross()`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md),
[`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md),
[`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md),
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
[`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md),
[`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md),
[`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md),
[`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md),
[`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md),
[`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)

Other selection functions:
[`selectFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectFam.md),
[`selectInd()`](https://gaynorr.github.io/AlphaSimR/reference/selectInd.md),
[`selectOC()`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md),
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

#Select 4 individuals and make 8 crosses
pop2 = selectCross(pop, nInd=4, nCrosses=8, simParam=SP)

#Select 4 individuals while restricting the increase in expected
#fixation measured at the QTL, and make 8 crosses
pop3 = selectCross(pop, nInd=4, nCrosses=8, restrInbr=TRUE,
                   inbrTarget=0.5, useQtl=TRUE, simParam=SP)
#> selectOC: kappa = 0, F = 0.09375 (target 0.5285, current 0.057)
```
