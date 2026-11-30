# Find individuals of desired sex

This function ignores sex if sexes is "no" in SimParam.

## Usage

``` r
checkSexes(pop, sex, simParam = NULL, ...)
```

## Arguments

- pop:

  a population

- sex:

  the desired sex (M or F)

- simParam:

  simulation parameters. If `NULL`, the function uses the object named
  `SP` from the global environment.

- ...:

  captures use of old gender argument
