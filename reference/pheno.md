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
#>           Trait1
#>  [1,] -0.2006074
#>  [2,]  0.7678299
#>  [3,]  1.2659374
#>  [4,]  2.2917330
#>  [5,]  1.8804274
#>  [6,]  1.3374020
#>  [7,] -1.2947595
#>  [8,] -1.6347132
#>  [9,] -1.0426503
#> [10,] -1.1131532

pop2 = randCross(pop, nCrosses = 3, nProgeny = 4)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)
#> Error: object 'pop2' not found

# Extract phenotype values at different simplification levels
pheno(mp1, simplify = FALSE)
#> Error: object 'mp1' not found
pheno(mp1, simplify = TRUE, level = 2)
#> Error: object 'mp1' not found
pheno(mp1, simplify = TRUE, level = 1)
#> Error: object 'mp1' not found
```
