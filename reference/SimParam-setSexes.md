# Set how sexes are assigned

Changes how sexes are determined in the simulation. The default value is
"no", indicating all individuals are hermaphrodites. To add sexes to the
simulation, run this function with "yes_sys" or "yes_rand". The value
"yes_sys" will systematically assign sexes to newly created individuals
as first male and then female. Populations with an odd number of
individuals will have one more male than female. The value "yes_rand"
will randomly assign a sex to each individual.

## Usage

    SP$setSexes(
      sexes,
      force = FALSE
    )

## Arguments

- `sexes`:

  acceptable values are "no", "yes_sys", or "yes_rand"

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$setSexes("yes_sys")
```
