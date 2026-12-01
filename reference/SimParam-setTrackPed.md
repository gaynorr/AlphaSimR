# Turn pedigree tracking on or off

Sets pedigree tracking for the simulation. By default pedigree tracking
is turned off. When turned on, the pedigree of all individuals created
will be tracked, except those created by
[`hybridCross`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md).
Turning off pedigree tracking will turn off recombination tracking if it
is turned on.

## Usage

    SP$setTrackPed(
      isTrackPed,
      force = FALSE
    )

## Arguments

- `isTrackPed`:

  should pedigree tracking be on.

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
SP$setTrackPed(TRUE)
```
