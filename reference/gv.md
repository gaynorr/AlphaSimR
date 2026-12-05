# Get genetic values from a population

Returns genetic values for all traits in a population by extracting the
`@gv` slot. Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
requested nesting level.

## Usage

``` r
gv(pop, simplify = FALSE, level = 1L)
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
returns a numeric matrix of genetic values (rows = individuals, columns
= traits).

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md):  
- with `simplify=FALSE`, returns a nested list matching the `MultiPop`
structure, with one numeric matrix per terminal `Pop`;  
- with `simplify=TRUE`, returns a simplified object where terminal `Pop`
`@gv` matrices are combined (within each retained branch) using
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

Genetic values include the trait intercept and the contributions of
additive, dominance, and additive-by-additive epistatic genotypic
effects present in the trait model. For a fixed trait definition, these
values do not depend on the population, unlike the breeding values and
non-additive deviations. For traits with genotype-by-environment
effects, these genetic values refer to the target environment, where the
environmental covariate is zero.

See
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md)
for the trait model.

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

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
gv(pop)
#>             Trait1
#>  [1,]  0.822423089
#>  [2,]  0.981456389
#>  [3,] -1.597212583
#>  [4,]  0.715779589
#>  [5,] -1.421291345
#>  [6,] -0.002500034
#>  [7,] -0.125673940
#>  [8,]  0.918428766
#>  [9,]  0.944041476
#> [10,] -1.235451407

pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Extract genetic values at different simplification levels
gv(mp1, simplify = FALSE)
#> $A
#> $A$`1_3`
#>          Trait1
#> [1,] -0.3705552
#> [2,] -0.7471100
#> 
#> $A$`3_8`
#>           Trait1
#> [1,]  0.02394103
#> [2,] -0.39250855
#> 
#> $A$`8_9`
#>          Trait1
#> [1,]  0.7098663
#> [2,] -0.5499681
#> 
#> 
#> $B
#> $B$`1_3`
#>           Trait1
#> [1,] -0.02767953
#> [2,] -0.37055521
#> 
#> $B$`3_8`
#>          Trait1
#> [1,]  0.1057411
#> [2,] -1.2453882
#> 
#> $B$`8_9`
#>         Trait1
#> [1,] 0.7098663
#> [2,] 1.4628203
#> 
#> 
gv(mp1, simplify = TRUE, level = 2)
#> $A
#>           Trait1
#> [1,] -0.37055521
#> [2,] -0.74710997
#> [3,]  0.02394103
#> [4,] -0.39250855
#> [5,]  0.70986626
#> [6,] -0.54996809
#> attr(,"source")
#>   level2
#> 1    1_3
#> 2    1_3
#> 3    3_8
#> 4    3_8
#> 5    8_9
#> 6    8_9
#> 
#> $B
#>           Trait1
#> [1,] -0.02767953
#> [2,] -0.37055521
#> [3,]  0.10574106
#> [4,] -1.24538823
#> [5,]  0.70986626
#> [6,]  1.46282028
#> attr(,"source")
#>   level2
#> 1    1_3
#> 2    1_3
#> 3    3_8
#> 4    3_8
#> 5    8_9
#> 6    8_9
#> 
gv(mp1, simplify = TRUE, level = 1)
#>            Trait1
#>  [1,] -0.37055521
#>  [2,] -0.74710997
#>  [3,]  0.02394103
#>  [4,] -0.39250855
#>  [5,]  0.70986626
#>  [6,] -0.54996809
#>  [7,] -0.02767953
#>  [8,] -0.37055521
#>  [9,]  0.10574106
#> [10,] -1.24538823
#> [11,]  0.70986626
#> [12,]  1.46282028
#> attr(,"source")
#>    level1 level2
#> 1       A    1_3
#> 2       A    1_3
#> 3       A    3_8
#> 4       A    3_8
#> 5       A    8_9
#> 6       A    8_9
#> 7       B    1_3
#> 8       B    1_3
#> 9       B    3_8
#> 10      B    3_8
#> 11      B    8_9
#> 12      B    8_9
```
