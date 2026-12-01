# Import traits from QTL effects

Manually add a new trait(s) to the simulation. Unlike the manAddTrait
function, this function does not require formatting the trait as a
[`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md).
The formatting is performed automatically for the user, with more user
friendly data.frames or matrices taken as inputs. This function works
for A, AD, AE and ADE trait types.

## Details

See
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md)
for the implemented trait model and genotypic effects.

Supplying `epiPairs` and `epiEff` creates an AE trait, or an ADE trait
when `domEff` is also supplied. The epistatic model only allows
interactions between pairs of loci, and every marker in `markerNames`
must appear in exactly one pair, so `nrow(epiPairs)` is half of
`length(markerNames)`. The two markers in a pair may be on different
chromosomes. All traits imported in one call share the same pairs, with
effects taken from the corresponding column of `epiEff`. Markers do not
need to be given in map order; the pairs are matched to the loci by name
after the loci are put in map order.

## Usage

    SP$importTrait(
      markerNames,
      addEff,
      domEff = NULL,
      intercept = NULL,
      name = NULL,
      varE = NULL,
      force = FALSE,
      nThreads = NULL,
      epiPairs = NULL,
      epiEff = NULL
    )

## Arguments

- `markerNames`:

  a vector of unique names for the QTL

- `addEff`:

  a matrix of additive genotypic effects (nLoci x nTraits).
  Alternatively, a vector of length nLoci can be supplied for a single
  trait.

- `domEff`:

  optional dominance genotypic effects for each locus (nLoci x nTraits,
  or a vector of length nLoci for a single trait)

- `intercept`:

  optional trait intercepts in the genotypic parameterization

- `name`:

  optional name(s) for the trait(s)

- `varE`:

  default error variance for phenotype, optional

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing

- `nThreads`:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `self$nThreads`.

- `epiPairs`:

  optional two-column matrix or data.frame of marker names, with one row
  for each pair of loci that interact through additive-by-additive
  epistasis. Must be supplied with `epiEff`.

- `epiEff`:

  optional additive-by-additive epistatic genotypic effects, a matrix
  with one row for each row of `epiPairs` and one column for each trait.
  Alternatively, a vector of length `nrow(epiPairs)` can be supplied for
  a single trait.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=2, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Import an AE trait, with one pair spanning both chromosomes
SP$importTrait(markerNames=c("1_1","1_5","2_3","2_8"),
               addEff=c(1,-1,0.5,0.5),
               epiPairs=rbind(c("1_1","1_5"),
                              c("2_3","2_8")),
               epiEff=c(0.2,-0.4),
               name="AE")

#Import an ADE trait
SP$importTrait(markerNames=c("1_2","1_4","2_1","2_6"),
               addEff=c(1,-1,0.5,0.5),
               domEff=c(0.3,0.1,0,0.2),
               epiPairs=rbind(c("1_2","2_6"),
                              c("1_4","2_1")),
               epiEff=c(0.5,0.1),
               name="ADE")
```
