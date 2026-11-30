# Recursively flatten a MultiPop to the requested level without validation.

Recursively flatten a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object into a shallower `MultiPop` containing only
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
objects down to a requested level without validation.

## Usage

``` r
.flattenMultiPop(x, level, preserveNames)
```

## Arguments

- x:

  A
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

- level:

  Integer scalar specifying how many levels to preserve.

- preserveNames:

  Character scalar controlling name preservation.
