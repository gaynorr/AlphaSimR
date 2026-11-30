# Recursive worker for `calcPopSummary`

Recurses over a nested
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object, applying a summary function to each
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
object and aggregating the resulting summaries across `MultiPop`
objects.

## Usage

``` r
.calcPopSummary(
  node,
  levelsRemaining,
  withinPopFUN,
  withinPopArgs,
  acrossPopFUN,
  acrossPopArgs
)
```

## Arguments

- node:

  a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object

- levelsRemaining:

  an integer indicating the number of nesting levels remaining before
  aggregation stops

- withinPopFUN:

  a function applied to each `Pop` object. The function must return a
  vector or one-row matrix of summary values.

- withinPopArgs:

  a list of additional arguments passed to `withinPopFUN`

- acrossPopFUN:

  a function used to aggregate summaries across the immediate children
  of each `MultiPop` object. The function must accept a matrix of child
  summaries and return a vector or one-row matrix with the same columns.

- acrossPopArgs:

  a list of additional arguments passed to `acrossPopFUN`

## Value

A vector or matrix of population summaries, aggregated until the
requested nesting level is reached.
