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
#>           Trait1
#>  [1,]  0.2589183
#>  [2,]  1.0803712
#>  [3,]  0.1282087
#>  [4,]  0.3616580
#>  [5,] -0.3171622
#>  [6,] -0.3781643
#>  [7,]  0.1546259
#>  [8,]  0.2367236
#>  [9,] -0.9308824
#> [10,] -0.5942969

# Create a nested MultiPop
pop2 = randCross(pop, nCrosses = 3, nProgeny = 4)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()
pop2@ebv = trtH2 * (pheno(pop2) - meanP(pop2))
#> Error: object 'pop2' not found
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)
#> Error: object 'pop2' not found

# Extract estimated breeding values at different simplification levels
ebv(mp1, simplify = FALSE)
#> Error: object 'mp1' not found
ebv(mp1, simplify = TRUE, level = 2)
#> Error: object 'mp1' not found
ebv(mp1, simplify = TRUE, level = 1)
#> Error: object 'mp1' not found
```
