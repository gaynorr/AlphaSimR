# Mean genetic values

Returns mean genetic values for all traits in a population. Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
requested nesting level.

## Usage

``` r
meanG(pop, simplify = FALSE, level = 1L)
```

## Arguments

- pop:

  A
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
  [`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

- simplify:

  Logical. Only used when `pop` is a
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md).
  If `TRUE`, flatten `pop` to the requested `level` with
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md),
  combine results across populations with
  [`rbind`](https://rdrr.io/r/base/cbind.html), and attach a `"source"`
  attribute describing row origins.

- level:

  Integer scalar \\\ge 1\\. Only used when `pop` is a
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  and `simplify=TRUE`. Number of `MultiPop` levels to preserve. Passed
  to
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md).
  Ignored when `simplify=FALSE`.

## Value

If `pop` is a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
returns a numeric vector of mean genetic values (one value per trait).

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
and `simplify=FALSE`, returns a list matching the `MultiPop` nesting
structure, with one numeric vector per `Pop` object. If `simplify=TRUE`,
the nested list is simplified down to a requested `level` by binding
individual `Pop` results with
[`rbind`](https://rdrr.io/r/base/cbind.html): rows correspond to
populations and columns to traits and a `"source"` attribute records row
origins. If `level=1` the whole structure is simplified to a numeric
matrix.

## Details

When `simplify=FALSE`, `MultiPop` structure is preserved and output
follows the same nesting as `pop`.

When `simplify=TRUE`, the result is simplified to the requested `level`.
If `level` exceeds the nesting depth of `pop`, the structure is returned
unchanged. If `level` \\\< 1\\, the function sets `level=1` issuing a
warning.

Simplified output includes a `"source"` attribute. This is a data frame
with columns `level1`, `level2`, etc., indicating the name (or index) of
the source population for each row at each retained nesting level.

The mean is calculated from the genetic values in `pop`. It includes the
trait intercept and can differ from both the intercept and the requested
founder mean.

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

## See also

[`meanGPop`](https://gaynorr.github.io/AlphaSimR/reference/meanGPop.md),
[`gv`](https://gaynorr.github.io/AlphaSimR/reference/gv.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)

# Create population
pop = newPop(founderPop, simParam=SP)
meanG(pop)
#>       Trait1 
#> 1.387779e-15 

pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Calculate mean genetic values and simplify at different levels
meanG(mp1, simplify = FALSE)
#> $A
#> $A$`1_6`
#>    Trait1 
#> 0.5225133 
#> 
#> $A$`4_8`
#>     Trait1 
#> -0.5597463 
#> 
#> $A$`7_9`
#>   Trait1 
#> 1.743912 
#> 
#> 
#> $B
#> $B$`1_6`
#>     Trait1 
#> -0.3765927 
#> 
#> $B$`4_8`
#>     Trait1 
#> -0.6047509 
#> 
#> $B$`7_9`
#>    Trait1 
#> -1.378075 
#> 
#> 
meanG(mp1, simplify = TRUE, level = 2)
#> $A
#>          Trait1
#> [1,]  0.5225133
#> [2,] -0.5597463
#> [3,]  1.7439122
#> attr(,"source")
#>   level2
#> 1    1_6
#> 2    4_8
#> 3    7_9
#> 
#> $B
#>          Trait1
#> [1,] -0.3765927
#> [2,] -0.6047509
#> [3,] -1.3780746
#> attr(,"source")
#>   level2
#> 1    1_6
#> 2    4_8
#> 3    7_9
#> 
meanG(mp1, simplify = TRUE, level = 1)
#>          Trait1
#> [1,]  0.5225133
#> [2,] -0.5597463
#> [3,]  1.7439122
#> [4,] -0.3765927
#> [5,] -0.6047509
#> [6,] -1.3780746
#> attr(,"source")
#>   level1 level2
#> 1      A    1_6
#> 2      A    4_8
#> 3      A    7_9
#> 4      B    1_6
#> 5      B    4_8
#> 6      B    7_9
```
