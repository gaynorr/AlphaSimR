# Add an additive and dominance trait by an alternative method

An alternative method for adding a trait with additive and dominance
genotypic effects to an AlphaSimR simulation. The function attempts to
create a trait matching user defined values for number of QTL,
inbreeding depression, additive genetic variance and dominance genetic
variance.

## Details

This function will always add a trait to 'SimParam', unless an error
occurs with picking QTLs. The resulting trait will always have the
requested founder mean and additive genetic variance. However, it may
not have the desired values for inbreeding depression and dominance
variance. Thus, it is strongly recommended to check the output printed
to the console to determine how close the trait's parameters came to
these desired values.

The mean and additive genetic variance will always be achieved exactly.
The function attempts to achieve the desired dominance variance and
inbreeding depression while staying within the user supplied constraints
for the acceptable range of dominance degree mean and variance. If the
desired values are not being achieved, the acceptable range needs to be
increased and/or the number of QTL may need to be increased. There are
no limits to setting the range for dominance degree mean and variance,
but care should be taken with regard to the biological feasibility of
the limits that are supplied. The default limits were somewhat
arbitrarily set, so I make no claim as to how reasonable these limits
are for routine use.

Inbreeding depression in this function is defined as the difference in
mean genetic value between a population with the same allele frequency
as the reference population (population used to initialize SimParam) in
Hardy-Weinberg equilibrium compared to a population with the same allele
frequency that is fully inbred. This is equivalent to the amount the
mean of a population increases when going from an inbreeding coefficient
of 1 (fully inbred) to a population with an inbreeding coefficient of 0
(Hardy-Weinberg equilibrium). Note that the sign of the value should
(usually) be positive. This corresponds to a detrimental effect of
inbreeding when higher values of the trait are considered biologically
beneficial.

Summary information on this trait is printed to the console when
silent=FALSE. The summary information reports the inbreeding depression
and dominance variance for the population as well as the dominance
degree mean and variance applied to the trait.

## Usage

    SP$altAddTraitAD(
      nQtlPerChr,
      mean = 0,
      varA = 1,
      varD = 0,
      inbrDepr = 0,
      limMeanDD = c(0, 1.5),
      limVarDD = c(0, 0.5),
      silent = FALSE,
      force = FALSE,
      name = NULL,
      nThreads = NULL
    )

## Arguments

- `nQtlPerChr`:

  number of QTLs per chromosome. Can be a single value or nChr values.

- `mean`:

  requested founder mean (mean genetic value) of the trait

- `varA`:

  desired additive variance

- `varD`:

  desired dominance variance

- `inbrDepr`:

  desired inbreeding depression, see details

- `limMeanDD`:

  limits for meanDD, see details

- `limVarDD`:

  limits for varDD, see details

- `silent`:

  should summary details be printed to the console

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing.

- `name`:

  optional name for trait

- `nThreads`:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `self$nThreads`.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=100, nChr=1, segSites=100)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$altAddTraitAD(nQtlPerChr=10, mean=0, varA=1, varD=0.05, inbrDepr=0.2)
#> A new trait called Trait1 was added. 
#>    varD = 0.02859864 
#>    inbrDepr = 0.2104766 
#>    meanDD = 0.04276408 
#>    varDD = 0.5 
```
