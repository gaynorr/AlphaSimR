# Helper to apply splitting only at requested nesting levels

Helper to apply splitting only at requested nesting levels

## Usage

``` r
.splitAtLevels(obj, currentLevel, levels, by)
```

## Arguments

- obj:

  A
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

- currentLevel:

  Integer; current depth during recursion (top-level = 1).

- levels:

  Integer vector or `Inf`; levels at which to apply splits.

- by:

  A list of grouping specs (vectors or functions).

## Value

The input object with splits applied at the requested levels.
