# Remove nested populations from a MultiPop

Recursively removes one or more
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
objects identified by positional paths through a nested `MultiPop`
object. Empty `MultiPop` objects created by the removal are also
removed.

## Usage

``` r
.stripPops(x, paths)
```

## Arguments

- x:

  a
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object

- paths:

  an integer matrix containing one positional path per row. Columns
  correspond to successive nesting levels. Trailing `NA` values indicate
  that a path ends at an earlier level.

## Value

A
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object with the specified objects removed. Intermediate `MultiPop`
objects left empty by the removal are also removed.

## Details

Population paths are interpreted relative to the original structure of
`x`. All requested objects are removed in one recursive traversal,
avoiding changes to positional indices while pruning is in progress. The
order and names of retained objects are preserved.
