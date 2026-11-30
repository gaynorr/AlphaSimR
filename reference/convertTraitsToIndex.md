# Convert traits to indices

Returns the position of each trait within the SimParam, or NULL when the
response is a custom function and so has no trait behind it. Vectors
such as varA and varE are unnamed and indexed by position, so they need
this rather than `convertTraitsToNames`.

## Usage

``` r
convertTraitsToIndex(traits, simParam = NULL)
```

## Arguments

- traits:

  an integer, a character or a function

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
