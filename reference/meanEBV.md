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
pop2 = randCross(pop, nCrosses = 3, nProgeny = 4)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()

# Individual performance based EBV
pop2@ebv = trtH2 * (pheno(pop2) - meanP(pop2))
#> Error: object 'pop2' not found
meanEBV(pop2)
#> Error: object 'pop2' not found

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out = length(x)),
    function(x) paste(x@mother, x@father, sep = "_")
  )
)
#> Error: object 'pop2' not found

# Calculate mean estimated breeding values and simplify at different levels
meanEBV(mp1, simplify = FALSE)
#> Error: object 'mp1' not found
meanEBV(mp1, simplify = TRUE, level = 2)
#> Error: object 'mp1' not found
meanEBV(mp1, simplify = TRUE, level = 1)
#> Error: object 'mp1' not found
```
