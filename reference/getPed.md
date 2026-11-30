# Get pedigree

Returns the population's pedigree as stored in the id, mother and father
slots. NULL is returned if the input population lacks the required
information. With `nGen` greater than 1, ancestors are added from the
pedigree recorded in
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).

## Usage

``` r
getPed(pop, nGen = 1, simParam = NULL)
```

## Arguments

- pop:

  a population

- nGen:

  number of generations of pedigree to return. The default of 1 returns
  the parents recorded in the population's slots. A larger value, or
  `Inf` for all ancestors, follows the pedigree recorded in `simParam`,
  which requires pedigree tracking to be turned on with
  `SimParam$setTrackPed(TRUE)` before the individuals were created.

- simParam:

  an object of
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment. Only used when `nGen` is greater than 1.

## Value

a data.frame with columns id, mother and father, or NULL

## Details

The two sources can differ. The slots of a population made by
[`self`](https://gaynorr.github.io/AlphaSimR/reference/self.md) or
[`makeDH`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md) with
`keepParents=TRUE` name the parents of the individuals that were selfed,
while the pedigree in `simParam` always records the immediate parents.
With `nGen` greater than 1, every meiosis, including each generation of
selfing and each doubled haploid, therefore counts as one generation.

The returned pedigree then contains the individuals in `pop` and their
ancestors up to `nGen` generations back, each once, ordered so that
parents come before their progeny. Ancestors whose own parents are not
included have their parents given as "0", as do founders.

## Examples

``` r
# Create a founder population
founderPop = quickHaplo(2,1,2)

# Set simulation parameters
SP = SimParam$new(founderPop)

# Create a population
pop = newPop(founderPop, simParam=SP)

# Get the pedigree
getPed(pop)
#>   id mother father
#> 1  1      0      0
#> 2  2      0      0

# Returns NULL when a population lacks a pedigree
getPed(founderPop)
#> NULL

# Pedigree for more than one generation, which needs pedigree
# tracking from the start of the simulation
SP = SimParam$new(founderPop)
SP$setTrackPed(TRUE)
pop = newPop(founderPop, simParam=SP)
pop2 = randCross(pop, nCrosses=2, simParam=SP)
pop3 = randCross(pop2, nCrosses=2, simParam=SP)
getPed(pop3, nGen=2, simParam=SP)
#>   id mother father
#> 1  3      0      0
#> 2  4      0      0
#> 3  5      3      4
#> 4  6      3      4
```
