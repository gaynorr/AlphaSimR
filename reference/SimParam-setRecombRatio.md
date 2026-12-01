# Set the female to male recombination ratio

Set the relative recombination rates between males and females. This
allows for sex-specific recombination rates, under the assumption of
equivalent recombination landscapes.

## Usage

    SP$setRecombRatio(
      femaleRatio
    )

## Arguments

- `femaleRatio`:

  relative ratio of recombination in females compared to males. A value
  of 2 indicates twice as much recombination in females. The value must
  be greater than 0. (default is 1)

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$setRecombRatio(2) #Twice as much recombination in females
```
