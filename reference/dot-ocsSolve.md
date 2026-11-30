# Find the penalty that meets an expected fixation target

Finds the smallest penalty for which `f` returns a selected set meeting
the target, by doubling an initial guess until the target is met and
then bisecting.

## Usage

``` r
.ocsSolve(f, kappa0, target, nDouble = 20L, relTol = 1e-04, maxBisect = 60L)
```

## Arguments

- f:

  a function of the penalty returning a list with element F

- kappa0:

  the initial guess for the upper bound of the penalty

- target:

  the maximum allowed expected fixation

- nDouble:

  maximum number of times the upper bound is doubled

- relTol:

  bisection stops once the interval holding the penalty is narrower than
  this proportion of its upper end

- maxBisect:

  maximum number of bisection steps

## Value

the list returned by `f`, with the penalty used and whether the target
was met
