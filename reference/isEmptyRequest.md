# Check that a population can supply the individuals requested

An empty population cannot supply any individuals, so asking it for some
stops with the error from `checkNotEmpty`. Asking it for none is not an
error: the caller returns an empty result, which lets code that caps its
request at the number of individuals available, such as the SIMplyBee
package, select from a population that may be empty.

## Usage

``` r
isEmptyRequest(pop, n, call = sys.call(-1))
```

## Arguments

- pop:

  a population

- n:

  the number of individuals or families requested

- call:

  the call to report

## Value

TRUE when `pop` is empty and `n` is zero, so the caller should return an
empty result, and FALSE when `pop` has individuals
