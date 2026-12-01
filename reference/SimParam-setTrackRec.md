# Turn recombination tracking on or off

Sets recombination tracking for the simulation. By default recombination
tracking is turned off. When turned on recombination tracking will also
turn on pedigree tracking. Recombination tracking keeps records of all
individuals created, except those created by
[`hybridCross`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md),
because their pedigree is not tracked.

## Usage

    SP$setTrackRec(
      isTrackRec,
      force = FALSE
    )

## Arguments

- `isTrackRec`:

  should recombination tracking be on.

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
SP$setTrackRec(TRUE)
```
