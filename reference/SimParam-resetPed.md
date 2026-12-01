# Reset the pedigree

Resets the internal lastId, the pedigree and recombination tracking (if
in use) to the supplied lastId. Be careful using this function because
it may introduce a bug if you use individuals from the deleted portion
of the pedigree.

## Usage

    SP$resetPed(
      lastId = 0L
    )

## Arguments

- `lastId`:

  last ID to include in pedigree

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Create population
pop = newPop(founderPop, simParam=SP)
pop@id # 1:10
#>  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10"

#Create another population after reseting pedigree
SP$resetPed()
pop2 = newPop(founderPop, simParam=SP)
pop2@id # 1:10
#>  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10"
```
