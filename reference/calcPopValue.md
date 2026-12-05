# Calculate values from Pop or MultiPop objects

Apply a summary function to each
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
in a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
and optionally simplify the output to a requested level of nesting.

## Usage

``` r
calcPopValue(x, FUN, simplify = FALSE, level = 1, ...)
```

## Arguments

- x:

  A
  [`RawPop-class`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  (including
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  and
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)),
  [`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object. A `MultiPop` can only hold `Pop` and `MultiPop` objects, so a
  `HybridPop` or a `MapPop` are only accepted on their own.

- FUN:

  Function to apply to each `Pop`. Must accept a `Pop` (or a `RawPop` or
  `HybridPop`, when `x` is one) as its first argument.

- simplify:

  Logical. If `TRUE`, simplify the output by flattening the `MultiPop`
  in `x` to the requested `level` using
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md).
  The corresponding output matrices from each `Pop` are combined with
  [`rbind`](https://rdrr.io/r/base/cbind.html), and a `"source"`
  attribute is added to indicate the origin of each row (see Details).

- level:

  Integer scalar \>= 1. Number of `MultiPop` levels to preserve when
  `simplify=TRUE`. Passed to
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md).
  Ignored if `simplify=FALSE`.

- ...:

  Additional arguments passed to `FUN`.

## Value

If `x` is a `Pop`, returns the value of `FUN(x, ...)`. Otherwise returns
a list (or a simplified matrix) of results, optionally with a `"source"`
attribute.

## Details

The `level` argument controls the depth of nesting retained when
`simplify=TRUE`. If `level` exceeds the depth of `x`, the output
structure is returned unchanged.

When the output is simplified (`simplify=TRUE`), a `"source"` attribute
is attached to the resulting matrix. This attribute is a data frame with
columns `level1`, `level2`, etc., that record the origin of each row.
The values correspond to the name or index of the population from which
the row was derived at each nesting level.

## See also

[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md),
[`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=6, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10, mean = c(0, 0), var = c(1, 1))
SP$setVarE(h2 = c(0.6, 0.4))

# Create population
pop = newPop(founderPop, simParam=SP)
pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Calculate phenotypes at different levels
calcPopValue(mp1, FUN = pheno, simplify = TRUE, level = 2)
#> $A
#>          Trait1      Trait2
#> [1,]  2.7223857 -1.27591149
#> [2,] -1.2340820 -1.85896793
#> [3,] -1.1654406  2.14774632
#> [4,] -1.6002364  1.51944827
#> [5,] -0.8128285 -0.03816014
#> [6,] -2.1458677 -0.69831081
#> attr(,"source")
#>   level2
#> 1    1_3
#> 2    1_3
#> 3    1_4
#> 4    1_4
#> 5    1_6
#> 6    1_6
#> 
#> $B
#>          Trait1     Trait2
#> [1,]  2.5584859 -2.8219503
#> [2,] -1.0199391 -0.7074977
#> [3,]  0.5483007 -0.4676571
#> [4,]  1.1387113 -1.1544390
#> [5,]  0.8769518  0.2323738
#> [6,] -1.6970434 -1.8120512
#> attr(,"source")
#>   level2
#> 1    1_3
#> 2    1_3
#> 3    1_4
#> 4    1_4
#> 5    1_6
#> 6    1_6
#> 
calcPopValue(mp1, FUN = pheno, simplify = TRUE, level = 1)
#>           Trait1      Trait2
#>  [1,]  2.7223857 -1.27591149
#>  [2,] -1.2340820 -1.85896793
#>  [3,] -1.1654406  2.14774632
#>  [4,] -1.6002364  1.51944827
#>  [5,] -0.8128285 -0.03816014
#>  [6,] -2.1458677 -0.69831081
#>  [7,]  2.5584859 -2.82195028
#>  [8,] -1.0199391 -0.70749766
#>  [9,]  0.5483007 -0.46765714
#> [10,]  1.1387113 -1.15443903
#> [11,]  0.8769518  0.23237377
#> [12,] -1.6970434 -1.81205122
#> attr(,"source")
#>    level1 level2
#> 1       A    1_3
#> 2       A    1_3
#> 3       A    1_4
#> 4       A    1_4
#> 5       A    1_6
#> 6       A    1_6
#> 7       B    1_3
#> 8       B    1_3
#> 9       B    1_4
#> 10      B    1_4
#> 11      B    1_6
#> 12      B    1_6

# Custom function returning a summary matrix
calcPopValue(mp1, FUN = function(x) colMeans(pheno(x)),
             simplify = TRUE, level = 1)
#>          Trait1     Trait2
#> [1,]  0.7441519 -1.5674397
#> [2,] -1.3828385  1.8335973
#> [3,] -1.4793481 -0.3682355
#> [4,]  0.7692734 -1.7647240
#> [5,]  0.8435060 -0.8110481
#> [6,] -0.4100458 -0.7898387
#> attr(,"source")
#>   level1 level2
#> 1      A    1_3
#> 2      A    1_4
#> 3      A    1_6
#> 4      B    1_3
#> 5      B    1_4
#> 6      B    1_6
```
