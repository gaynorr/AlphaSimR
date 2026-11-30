# Raw population with genetic map

Extends
[`RawPop-class`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
with a genetic map. This is the first object created in a simulation. It
is used for creating initial populations and setting traits in the
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).

## Usage

``` r
# S4 method for class 'MapPop,ANY,ANY,ANY'
x[i]

# S4 method for class 'MapPop'
c(x, ...)

isMapPop(x)
```

## Arguments

- x:

  a `MapPop` object

- i:

  index of individuals

- ...:

  additional `MapPop` objects

## Methods (by generic)

- `x = MapPop[i = ANY, j = ANY, drop = ANY]`: Extract MapPop by index

- `c(MapPop)`: Combine multiple MapPops

## Functions

- `isMapPop()`: Test if object is of a MapPop class

## Slots

- `genMap`:

  list of chromosome genetic maps

- `centromere`:

  vector of centromere positions

- `inbred`:

  indicates whether the individuals are fully inbred

- `genLen`:

  vector of chromosome genetic lengths in Morgans. A chromosome runs
  from position 0 to its genetic length, which can lie past its last
  locus. An empty vector means each chromosome ends at its last locus.
