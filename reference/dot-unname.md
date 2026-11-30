# Helper function to recursively remove names from a MultiPop object at specified levels, where the top level is considered to be 1.

Helper function to recursively remove names from a MultiPop object at
specified levels, where the top level is considered to be 1.

## Usage

``` r
.unname(mp, level, levels)
```

## Arguments

- mp:

  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object

- level:

  Current level in the MultiPop hierarchy

- levels:

  Set of levels at which to remove names
