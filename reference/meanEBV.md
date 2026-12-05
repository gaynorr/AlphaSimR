# Mean estimated breeding values

Returns mean estimated breeding values for all traits in a population.
Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
requested nesting level.

## Usage

``` r
meanEBV(pop, simplify = FALSE, level = 1L)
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
returns a numeric vector of mean estimated breeding values (one value
per column in `ebv(pop)`).

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
and `simplify=FALSE`, returns a list matching the `MultiPop` nesting
structure, with one numeric vector per `Pop` object. If `simplify=TRUE`,
the nested list is simplified down to a requested `level` by binding
individual `Pop` results with
[`rbind`](https://rdrr.io/r/base/cbind.html): rows correspond to
populations and columns to traits in `ebv(pop)` and a `"source"`
attribute records row origins. If `level=1` the whole structure is
simplified to a numeric matrix.

## Details

When `simplify=FALSE`, `MultiPop` structure is preserved and output
follows the same nesting as `pop`.

When `simplify=TRUE`, output is simplified to the requested `level`. If
`level` exceeds the nesting depth of `pop`, the structure is returned
unchanged. If `level` \\\< 1\\, the function sets `level=1` and issues a
warning.

Simplified output requires compatible `@ebv` columns (see
[`ebv`](https://gaynorr.github.io/AlphaSimR/reference/ebv.md)) across
terminal populations so that results can be combined with
[`rbind`](https://rdrr.io/r/base/cbind.html).

Simplified output includes a `"source"` attribute. This is a data frame
with columns `level1`, `level2`, etc., indicating the name (or index) of
the source population for each row at each retained nesting level.

This function calculated the mean of values stored in the `ebv` slot;
supplied by the user or
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md).
Depending on how it was populated, it can contain estimated breeding
values, estimated genetic values, or other estimated/predicted values.

## See also

[`ebv`](https://gaynorr.github.io/AlphaSimR/reference/ebv.md),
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
pop2 = randCross(pop, nCrosses = 3, nProgeny = 4, simParam = SP)

# Individual performance based EBV
pop2@ebv = trtH2 * (pheno(pop2) - meanP(pop2))
meanEBV(pop2)
#>       Trait1 
#> 9.251859e-18 

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)

# Calculate mean estimated breeding values and simplify at different levels
meanEBV(mp1, simplify = FALSE)
#> $A
#> $A$`1_8`
#>    Trait1 
#> 0.6117262 
#> 
#> $A$`2_3`
#>    Trait1 
#> 0.6922169 
#> 
#> $A$`2_4`
#>     Trait1 
#> -0.2160355 
#> 
#> 
#> $B
#> $B$`1_8`
#>    Trait1 
#> -0.449175 
#> 
#> $B$`2_3`
#>    Trait1 
#> 0.3229922 
#> 
#> $B$`2_4`
#>     Trait1 
#> -0.9617247 
#> 
#> 
meanEBV(mp1, simplify = TRUE, level = 2)
#> $A
#>          Trait1
#> [1,]  0.6117262
#> [2,]  0.6922169
#> [3,] -0.2160355
#> attr(,"source")
#>   level2
#> 1    1_8
#> 2    2_3
#> 3    2_4
#> 
#> $B
#>          Trait1
#> [1,] -0.4491750
#> [2,]  0.3229922
#> [3,] -0.9617247
#> attr(,"source")
#>   level2
#> 1    1_8
#> 2    2_3
#> 3    2_4
#> 
meanEBV(mp1, simplify = TRUE, level = 1)
#>          Trait1
#> [1,]  0.6117262
#> [2,]  0.6922169
#> [3,] -0.2160355
#> [4,] -0.4491750
#> [5,]  0.3229922
#> [6,] -0.9617247
#> attr(,"source")
#>   level1 level2
#> 1      A    1_8
#> 2      A    2_3
#> 3      A    2_4
#> 4      B    1_8
#> 5      B    2_3
#> 6      B    2_4
```
