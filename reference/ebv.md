# Get estimated breeding values from a population

Returns estimated breeding values for all traits in a population by
extracting the `@ebv` slot. Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
requested nesting level.

## Usage

``` r
ebv(pop, simplify = FALSE, level = 1L)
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
returns a numeric matrix of estimated breeding values (rows =
individuals, columns = traits).

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md):  
- with `simplify=FALSE`, returns a nested list matching the `MultiPop`
structure, with one numeric matrix per terminal `Pop`;  
- with `simplify=TRUE`, returns a simplified object where terminal `Pop`
`@ebv` matrices are combined (within each retained branch) using
[`rbind`](https://rdrr.io/r/base/cbind.html). A `"source"` attribute
records row origins. When `level=1`, output is a single numeric matrix.

## Details

When `simplify=FALSE`, `MultiPop` structure is preserved and output
follows the same nesting as `pop`.

When `simplify=TRUE`, output is simplified to the requested `level`. If
`level` exceeds the nesting depth of `pop`, the structure is returned
unchanged. If `level` \\\< 1\\, the function sets `level=1` and issues a
warning.

Simplified output requires compatible `@ebv` columns across terminal
populations so that results can be combined with
[`rbind`](https://rdrr.io/r/base/cbind.html).

Simplified output includes a `"source"` attribute. This is a data frame
with columns `level1`, `level2`, etc., indicating the name (or index) of
the source population for each row at each retained nesting level.

The `ebv` slot stores predictions supplied by the user or
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md).
Depending on how it was populated, it can contain estimated breeding
values, estimated genetic values, or other estimated/predicted values.

## See also

[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
trtH2 = 0.5
SP$setVarE(h2=trtH2)

# Create population
pop = newPop(founderPop, simParam=SP)
pop@ebv = trtH2 * (pheno(pop) - meanP(pop))
ebv(pop)
#>            Trait1
#>  [1,] -1.56226591
#>  [2,] -0.12503861
#>  [3,]  0.87480357
#>  [4,]  0.75475287
#>  [5,] -0.48529332
#>  [6,]  0.09140658
#>  [7,] -0.14137837
#>  [8,]  0.64944038
#>  [9,]  0.37396980
#> [10,] -0.43039698

# Create a nested MultiPop
pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)
pop2@ebv = trtH2 * (pheno(pop2) - meanP(pop2))
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Extract estimated breeding values at different simplification levels
ebv(mp1, simplify = FALSE)
#> $A
#> $A$`2_5`
#>         Trait1
#> [1,] 0.5821595
#> [2,] 0.1050635
#> 
#> $A$`3_8`
#>          Trait1
#> [1,] -0.5669902
#> [2,] -0.6434009
#> 
#> $A$`3_9`
#>          Trait1
#> [1,] -0.2698272
#> [2,]  0.3365880
#> 
#> 
#> $B
#> $B$`2_5`
#>           Trait1
#> [1,] -0.07586531
#> [2,] -0.06982490
#> 
#> $B$`3_8`
#>          Trait1
#> [1,]  0.5692474
#> [2,] -0.4237555
#> 
#> $B$`3_9`
#>          Trait1
#> [1,] -0.4591894
#> [2,]  0.9157950
#> 
#> 
ebv(mp1, simplify = TRUE, level = 2)
#> $A
#>          Trait1
#> [1,]  0.5821595
#> [2,]  0.1050635
#> [3,] -0.5669902
#> [4,] -0.6434009
#> [5,] -0.2698272
#> [6,]  0.3365880
#> attr(,"source")
#>   level2
#> 1    2_5
#> 2    2_5
#> 3    3_8
#> 4    3_8
#> 5    3_9
#> 6    3_9
#> 
#> $B
#>           Trait1
#> [1,] -0.07586531
#> [2,] -0.06982490
#> [3,]  0.56924735
#> [4,] -0.42375545
#> [5,] -0.45918940
#> [6,]  0.91579502
#> attr(,"source")
#>   level2
#> 1    2_5
#> 2    2_5
#> 3    3_8
#> 4    3_8
#> 5    3_9
#> 6    3_9
#> 
ebv(mp1, simplify = TRUE, level = 1)
#>            Trait1
#>  [1,]  0.58215954
#>  [2,]  0.10506348
#>  [3,] -0.56699021
#>  [4,] -0.64340089
#>  [5,] -0.26982725
#>  [6,]  0.33658802
#>  [7,] -0.07586531
#>  [8,] -0.06982490
#>  [9,]  0.56924735
#> [10,] -0.42375545
#> [11,] -0.45918940
#> [12,]  0.91579502
#> attr(,"source")
#>    level1 level2
#> 1       A    2_5
#> 2       A    2_5
#> 3       A    3_8
#> 4       A    3_8
#> 5       A    3_9
#> 6       A    3_9
#> 7       B    2_5
#> 8       B    2_5
#> 9       B    3_8
#> 10      B    3_8
#> 11      B    3_9
#> 12      B    3_9
```
