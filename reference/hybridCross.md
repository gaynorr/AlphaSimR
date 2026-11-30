# Hybrid crossing

A convenient function for hybrid plant breeding simulations. Allows for
easy specification of a test cross scheme and/or creation of an object
of
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md).
Note that the
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
should only be used if the parents were created using the
[`makeDH`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md)
function or
[`newPop`](https://gaynorr.github.io/AlphaSimR/reference/newPop.md)
using inbred founders. When a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
is returned, new individuals are given ids from the
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)'s
counter in the same way as any other cross. When a
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
or
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
is returned, the id for new individuals is \[mother_id\]\_\[father_id\].

## Usage

``` r
hybridCross(
  females,
  males,
  crossPlan = "testcross",
  returnHybridPop = FALSE,
  simParam = NULL,
  nThreads = NULL,
  ...
)
```

## Arguments

- females:

  female population, an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  or
  [`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md).
  A map population is taken to mean that no simulation has been set up
  yet: see details.

- males:

  male population, of the same kind as females

- crossPlan:

  either "testcross" for all possible combinations or a matrix with two
  columns for designed crosses

- returnHybridPop:

  should results be returned as
  [`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md).
  If false returns results as
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md).
  Population must be fully inbred if TRUE. Must be FALSE when females
  and males are map populations, because they have no traits.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment. Ignored, with a warning, when females and males are map
  populations.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- ...:

  the recombination settings `v`, `p` and `quadProb`, used only when
  females and males are map populations. Any that are not given keep the
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
  defaults. Passing them with a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  is an error, because that simulation already defines them.

## Value

a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md).
When females and males are map populations, a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
if both are a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
and otherwise a
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md).

## Details

Passing a
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
or
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
for both females and males means no simulation has been set up yet. This
is intended for making hybrids to use as the founder population of a
hybrid breeding program. No
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
is looked for and none is created for the user: the function makes a
temporary one of its own, uses it to make the crosses, and discards it.
The recombination settings it uses can be given as `v`, `p` and
`quadProb` through `...`. Both populations must share the same genetic
map, and the result carries that map, so it can be passed to
`SimParam$new()`.

When both populations are a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md),
the result is a
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
whose id is \[mother_id\]\_\[father_id\] and whose mother and father are
the parents' ids. A crossPlan that makes the same cross more than once
would repeat an id, so every copy of a repeated id is given a further
underscore and letters to tell the copies apart, as in "A_B_a", "A_B_b"
and so on, with "aa" following "z". When either population is a plain
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
its parents have no ids to name the hybrids after, so the result is a
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md).

## See also

Other mating functions:
[`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md),
[`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md),
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
[`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md),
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

#Make crosses for full diallele
pop2 = hybridCross(pop, pop, simParam=SP)

#Make hybrid founders before a simulation is set up, using inbred
#haplotypes as the parents
inbreds = quickHaplo(nInd=4, nChr=1, segSites=10, inbred=TRUE)
hybridFounders = hybridCross(inbreds[1:2], inbreds[3:4], nThreads=1L)
SP = SimParam$new(hybridFounders)
pop3 = newPop(hybridFounders, simParam=SP)
```
