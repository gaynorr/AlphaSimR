# Pedigree cross

Creates a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
from a generic pedigree and a set of founder individuals.

## Usage

``` r
pedigreeCross(
  founderPop,
  id,
  mother,
  father,
  matchID = FALSE,
  maxCycle = NULL,
  DH = NULL,
  nSelf = NULL,
  useFemale = TRUE,
  simParam = NULL,
  nThreads = NULL,
  unknownParent = NA_character_,
  ...
)
```

## Arguments

- founderPop:

  a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  or
  [`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md).
  A map population is taken to mean that no simulation has been set up
  yet: see details. Matching on ID needs a population that has IDs, so a
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  can only be used with matchID=FALSE.

- id:

  a vector of unique identifiers for individuals in the pedigree. The
  values of these IDs are separate from the IDs in the founderPop if
  matchID=FALSE.

- mother:

  a vector of identifiers for the mothers of individuals in the
  pedigree. See details for the treatment of unknown parents.

- father:

  a vector of identifiers for the fathers of individuals in the
  pedigree. See details for the treatment of unknown parents.

- matchID:

  indicates if the IDs in founderPop should be matched to the id
  argument. See details.

- maxCycle:

  the maximum number of passes to make over the pedigree while working
  out which generation each individual belongs to. If `NULL`, the number
  of individuals is used, which is the deepest a pedigree of that size
  can be and so is always enough. A pedigree that cannot be sorted is
  reported as such whatever this is set to, because a pass that places
  nobody is a cycle and is detected as one.

- DH:

  an optional vector indicating if an individual should be made a
  doubled haploid.

- nSelf:

  an optional vector indicating how many generations an individual
  should be selfed.

- useFemale:

  If creating DH lines, should female recombination rates be used. This
  parameter has no effect if recombRatio=1.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment. Ignored, with a warning, when founderPop is a map
  population.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- unknownParent:

  the values in mother and father that mean the parent is unknown, such
  as `"0"` or `""`. More than one may be given. `NA` is always treated
  as unknown, whatever this is set to, because it cannot name an
  individual.

- ...:

  the recombination settings `v`, `p` and `quadProb`, used only when
  founderPop is a map population. Any that are not given keep the
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
  defaults. Passing them with a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  is an error, because that simulation already defines them.

## Value

a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
or a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
when founderPop is a map population. With matchID=TRUE this holds the
matched individuals and their descendants, which may be fewer than the
pedigree supplied.

## Details

A map population and a population are handled differently, because they
mean different things about where the user is.

Passing a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
means a simulation is already running, so the pedigree is built with the
user's
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
and the result is a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
belonging to that simulation.

Passing a
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
or a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
means no simulation has been set up yet. No
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
is looked for and none is created for the user: the function makes a
temporary one of its own, uses it to run the crossing, and discards it.
The result is a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
carrying the supplied genetic map and the pedigree's IDs, which the user
can then pass to `SimParam$new()` to start a simulation from. Because
the temporary
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
defines no traits, nothing about traits or SNP chips survives the call.
The recombination settings it uses can be given as `v`, `p` and
`quadProb` through `...`. The id, mother and father vectors are always
taken as character vectors, and anything else is coerced to one. A
parent is unknown if it is `NA` or one of the values given as
unknownParent, and any other value names an individual. By default `NA`
is the only unknown value, so a parent of `0` names an individual called
"0" unless `unknownParent="0"` is given. An id of `NA`, or an id that is
one of the unknownParent values, is not allowed.

The pedigree is extended backwards before it is used, so that every
parent is either another row of the pedigree or unknown. An individual
named as a parent but without a row of its own is given one, with both
of its parents unknown, and those rows are placed ahead of the supplied
pedigree. How much is added depends on matchID.

What happens next also depends on matchID.

If matchID is FALSE, only the missing names that are needed are added. A
missing name is added when it is used as a parent twice or more,
counting the mother and father vectors together, because leaving it out
would break a relationship: two half sibs would come back unrelated, and
an individual whose mother and father are the same missing name would
come back as an outcross rather than a self. A missing name used once
carries no relationship, so it is treated as unknown, and the individual
it belonged to becomes a founder. A pedigree of id "3" with mother "2"
and father "1" is therefore the single founder "3", because neither "1"
nor "2" is used anywhere else. The returned mother and father show what
was simulated, so a dropped name comes back as `NA`.

The founders are then the individuals whose parents are both unknown,
and they are randomly sampled from founderPop. An individual with
exactly one unknown parent is a half founder, and that parent is given a
founder genome of its own, so a pedigree with several half founders
needs one extra founder for each of them. Two half founders never share
a genome. Every individual in the extended pedigree is returned.

If matchID is TRUE, every missing name is added, because a name has to
have a row of its own before it can be matched. An individual whose id
is found in founderPop takes its genotype from there, and its own
ancestry is not simulated. Only the matched individuals and what
descends from them are simulated, so the returned population is smaller
than the extended pedigree whenever the pedigree reaches back beyond a
match. An individual that is neither matched nor descended from a match
cannot be made at all, and the function stops rather than guessing.

## See also

Other mating functions:
[`hybridCross()`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md),
[`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md),
[`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md),
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
[`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md),
[`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md),
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md),
[`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md),
[`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md),
[`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Create population
pop = newPop(founderPop, simParam=SP)

#Pedigree for a biparental cross with 7 generations of selfing.
#An unknown parent is NA.
id = as.character(1:10)
mother = c(NA, NA, "1", as.character(3:9))
father = c(NA, NA, "2", as.character(3:9))
pop2 = pedigreeCross(pop, id, mother, father, simParam=SP)

#An incomplete pedigree, with half founders in rows 3 and 4
founderPop = quickHaplo(nInd=8, nChr=1, segSites=10)
SP = SimParam$new(founderPop)
pop = newPop(founderPop, simParam=SP)
id = as.character(1:5)
mother = c(NA, NA, NA, "1", "1")
father = c(NA, NA, "2", NA, "2")
pop3 = pedigreeCross(pop, id, mother, father, simParam=SP)

#A pedigree naming parents that have no row of their own. "A" is used
#twice, so it is added and "11" and "12" come back as half sibs. "B" and
#"C" are used once, so they are treated as unknown and "13" comes back as
#a founder.
id = c("11", "12", "13")
mother = c("A", "A", "B")
father = c(NA, NA, "C")
pop4 = pedigreeCross(pop, id, mother, father, simParam=SP)
getPed(pop4)
#>   id mother father
#> 1  A   <NA>   <NA>
#> 2 11      A   <NA>
#> 3 12      A   <NA>
#> 4 13   <NA>   <NA>

#A pedigree that writes an unknown parent as 0
id = as.character(1:3)
mother = c("0", "0", "1")
father = c("0", "0", "2")
pop5 = pedigreeCross(pop, id, mother, father, unknownParent="0",
                     simParam=SP)
```
