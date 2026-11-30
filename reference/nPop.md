# Number of populations

Counts the number of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
objects in a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object.

## Usage

``` r
nPop(x)
```

## Arguments

- x:

  A
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

## Value

Integer scalar giving the number of terminal `Pop` objects contained in
`x`.

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)

# Create population
pop = newPop(founderPop, simParam=SP)
nPop(pop)
#> [1] 1

mp = splitPop(
  pop,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) sample(c("g1", "g2"), size = length(x), replace = TRUE)
  )
)
nPop(mp)
#> [1] 4
```
