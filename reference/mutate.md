# Add Random Mutations

Adds random mutations to individuals in a population. Note that any
existing phenotypes or EBVs are kept. Thus, the user will need to run
[`setPheno`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md)
and/or
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md) to
generate new phenotypes or EBVs that reflect changes introduced by the
new mutations.

## Usage

``` r
mutate(pop, ...)

# S4 method for class 'Pop'
mutate(
  pop,
  mutRate = 2.5e-08,
  returnPos = FALSE,
  simParam = NULL,
  nThreads = NULL
)

# S4 method for class 'ANY'
mutate(pop, ...)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- ...:

  arguments passed on to the method, or to another package's `mutate`
  when pop is not a population. See details.

- mutRate:

  rate of new mutations

- returnPos:

  should the positions of mutations be returned

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
if returnPos=FALSE or a list containing a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and a data.frame containing the positions of mutations if returnPos=TRUE

## Details

`mutate` is a generic, and dispatches on its first argument. This is so
that attaching AlphaSimR does not take `mutate` away from a package that
also provides one, such as dplyr. Anything that is not a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
is passed on to the next `mutate` on the search path, and an error is
raised only when there is no other one to pass it to.

The reverse is not true. If AlphaSimR is attached first and another
package providing `mutate` is attached after it, that package's function
is found first and this one is not reached. Call `AlphaSimR::mutate` in
that case.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)

#Create population
pop = newPop(founderPop, simParam=SP)
hapBefore = pullSegSiteHaplo(pop)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()

#Introduce mutations
mutate(pop, mutRate = 0.1, returnPos=TRUE, simParam=SP)
#> [[1]]
#> An object of class "Pop" 
#> Ploidy: 2 
#> Individuals: 2 
#> Chromosomes: 1 
#> Loci: 10 
#> Traits: 1 
#> 
#> [[2]]
#>   individual chromosome haplotype site
#> 1          1          1         2    3
#> 2          1          1         2    2
#> 3          2          1         1    5
#> 4          2          1         2    1
#> 
pop = mutate(pop, mutRate = 0.1, simParam=SP)
hapAfter = pullSegSiteHaplo(pop)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()
hapAfter - hapBefore
#> Error: object 'hapAfter' not found
```
