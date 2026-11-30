# Helper function to recursively split a Pop object

Helper function to recursively split a Pop object

## Usage

``` r
.splitPop(pop, by)
```

## Arguments

- pop:

  A
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  object.

- by:

  A grouping specification. This may be:  
  - an atomic vector.  
  - a function returning an atomic vector.  
  - a list of vectors/functions for recursive nested splitting.  
  - a data frame whose columns define nested grouping levels.

  For data frames, rows are aligned to `pop@id` when possible, otherwise
  they are assumed to already be in population order. During recursion,
  the data frame is subset to each child population so that row
  alignment is preserved across levels.

## Value

A
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
produced by recursively applying `by`.
