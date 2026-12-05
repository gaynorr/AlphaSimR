# Get phenotype values from a population

Returns phenotype values for all traits in a population by extracting
the `@pheno` slot. Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
requested nesting level.

## Usage

``` r
pheno(pop, simplify = FALSE, level = 1L)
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
returns a numeric matrix of phenotype values (rows = individuals,
columns = traits).

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md):  
- with `simplify=FALSE`, returns a nested list matching the `MultiPop`
structure, with one numeric matrix per terminal `Pop`;  
- with `simplify=TRUE`, returns a simplified object where terminal `Pop`
`@pheno` matrices are combined (within each retained branch) using
[`rbind`](https://rdrr.io/r/base/cbind.html). A `"source"` attribute
records row origins. When `level=1`, output is a single numeric matrix.

## Details

When `simplify=FALSE`, `MultiPop` structure is preserved and output
follows the same nesting as `pop`.

When `simplify=TRUE`, output is simplified to the requested `level`. If
`level` exceeds the nesting depth of `pop`, the structure is returned
unchanged. If `level` \\\< 1\\, the function sets `level=1` and issues a
warning.

Simplified output includes a `"source"` attribute. This is a data frame
with columns `level1`, `level2`, etc., indicating the name (or index) of
the source population for each row at each retained nesting level.

## See also

[`setPheno`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md)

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
pheno(pop)
#>            Trait1
#>  [1,]  0.94405306
#>  [2,]  2.47925123
#>  [3,] -2.47586922
#>  [4,] -1.05133659
#>  [5,] -0.06529961
#>  [6,] -1.38656517
#>  [7,] -1.82489576
#>  [8,]  1.69954463
#>  [9,] -1.01607659
#> [10,]  2.56424583

pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Extract phenotype values at different simplification levels
pheno(mp1, simplify = FALSE)
#> $A
#> $A$`4_5`
#>          Trait1
#> [1,] -2.1835986
#> [2,]  0.6092334
#> 
#> $A$`6_7`
#>          Trait1
#> [1,] -0.2441269
#> [2,]  1.4713122
#> 
#> $A$`9_10`
#>        Trait1
#> [1,] 0.678146
#> [2,] 1.293822
#> 
#> 
#> $B
#> $B$`4_5`
#>          Trait1
#> [1,] -0.5791543
#> [2,]  0.1060676
#> 
#> $B$`6_7`
#>          Trait1
#> [1,] -0.3150355
#> [2,]  0.9234779
#> 
#> $B$`9_10`
#>          Trait1
#> [1,] -1.1517072
#> [2,] -0.5898717
#> 
#> 
pheno(mp1, simplify = TRUE, level = 2)
#> $A
#>          Trait1
#> [1,] -2.1835986
#> [2,]  0.6092334
#> [3,] -0.2441269
#> [4,]  1.4713122
#> [5,]  0.6781460
#> [6,]  1.2938220
#> attr(,"source")
#>   level2
#> 1    4_5
#> 2    4_5
#> 3    6_7
#> 4    6_7
#> 5   9_10
#> 6   9_10
#> 
#> $B
#>          Trait1
#> [1,] -0.5791543
#> [2,]  0.1060676
#> [3,] -0.3150355
#> [4,]  0.9234779
#> [5,] -1.1517072
#> [6,] -0.5898717
#> attr(,"source")
#>   level2
#> 1    4_5
#> 2    4_5
#> 3    6_7
#> 4    6_7
#> 5   9_10
#> 6   9_10
#> 
pheno(mp1, simplify = TRUE, level = 1)
#>           Trait1
#>  [1,] -2.1835986
#>  [2,]  0.6092334
#>  [3,] -0.2441269
#>  [4,]  1.4713122
#>  [5,]  0.6781460
#>  [6,]  1.2938220
#>  [7,] -0.5791543
#>  [8,]  0.1060676
#>  [9,] -0.3150355
#> [10,]  0.9234779
#> [11,] -1.1517072
#> [12,] -0.5898717
#> attr(,"source")
#>    level1 level2
#> 1       A    4_5
#> 2       A    4_5
#> 3       A    6_7
#> 4       A    6_7
#> 5       A   9_10
#> 6       A   9_10
#> 7       B    4_5
#> 8       B    4_5
#> 9       B    6_7
#> 10      B    6_7
#> 11      B   9_10
#> 12      B   9_10
```
