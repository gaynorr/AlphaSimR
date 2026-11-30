# Creates an empty Multi Population

Creates an empty
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object.

## Usage

``` r
newEmptyMultiPop()
```

## Value

Returns an object of
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
where the `multipop@pops` slot is an empty list.

## Examples

``` r
# Create an empty multi population
multipop = newEmptyMultiPop()
isMultiPop(multipop)
#> [1] TRUE
length(multipop)
#> [1] 0
```
