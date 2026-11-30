# Alternative wrapper for MaCS

A wrapper function for
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md).
This wrapper is designed to provide a more intuitive interface for
writing custom commands in \`MaCS\` (Chen et al. 2009) . It effectively
automates the creation of an appropriate line for the manualCommand
argument in
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md)
using user supplied variables, but only allows for a subset of the
functionality offered by this argument. The default demographic model
matches `species="GENERIC"` in
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md).

## Usage

``` r
runMacs2(
  nInd,
  nChr = 1,
  segSites = NULL,
  Ne = 100,
  bp = 1e+08,
  genLen = 1,
  mutRate = 1e-08,
  histNe = c(500, 1500, 6000, 12000, 1e+05),
  histGen = c(100, 1000, 10000, 1e+05, 1e+06),
  inbred = FALSE,
  split = NULL,
  ploidy = 2L,
  returnCommand = FALSE,
  nThreads = NULL
)
```

## Arguments

- nInd:

  number of individuals to simulate

- nChr:

  number of chromosomes to simulate (using independent simulations)

- segSites:

  number of segregating sites to keep per chromosome. A value of `NULL`
  results in retaining all simulated segregating sites. Requesting more
  sites than were generated raises an error.

- Ne:

  present effective population size

- bp:

  base pair length of chromosome

- genLen:

  genetic length of chromosome in Morgans

- mutRate:

  mutation rate per base pair per generation

- histNe:

  historical effective population sizes Each size applies backward in
  time from the corresponding boundary in `histGen` until the next
  boundary, or indefinitely for the oldest size.

- histGen:

  generation boundaries measured in generations ago, in increasing
  order, corresponding to `histNe`. The present size `Ne` applies from
  the present to the first boundary.

- inbred:

  should founder individuals be inbred by replicating their
  whole-chromosome haplotypes (see also `ploidy`). This creates fully
  homozygous founders without simulating a history of selfing.

- split:

  an optional historic population split in terms of generations ago

- ploidy:

  level of species to simulate `nInd * ploidy` whole-chromosome
  haplotypes per chromosome unless `inbred=TRUE`, where `nInd`
  haplotypes are simulated and each is copied across all homologues of
  an individual. Also multiplies `Ne` and `histNe` by `ploidy / 2`,
  regardless of `inbred`, consistent with the autotetraploid coalescent
  scaling of (Arnold et al. 2012) .

- returnCommand:

  should the command passed to manualCommand in
  [`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md)
  be returned. If TRUE, \`MaCS\` will not be called and the command is
  returned instead.

- nThreads:

  if OpenMP is available, this will allow for simulating chromosomes in
  parallel. If the value is NULL, the number of threads is automatically
  detected.

## Value

an object of
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
or if returnCommand is true a string giving the MaCS command passed to
the manualCommand argument of
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md).

## Details

See the [Demographic Models
article](https://gaynorr.github.io/AlphaSimR/articles/DemographicModels.html)
for further information on `runMacs2` and demographic models.

As with
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md),
results from a seed are reproducible on the same platform but not
necessarily across platforms; see the details of
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md).

## References

Arnold B, Bomblies K, Wakeley J (2012). “Extending Coalescent Theory to
Autotetraploids.” *Genetics*, **192**(1), 195–204.
[doi:10.1534/genetics.112.140582](https://doi.org/10.1534/genetics.112.140582)
.  
  
Chen GK, Marjoram P, Wall JD (2009). “Fast and Flexible Simulation of
DNA Sequence Data.” *Genome Research*, **19**(1), 136–142.
[doi:10.1101/gr.083634.108](https://doi.org/10.1101/gr.083634.108) .
<https://genome.cshlp.org/content/19/1/136>.

## Examples

``` r
# Creates a population of 10 outbred individuals
# Their genome consists of 1 chromosome and retains 100 segregating sites
# The command is equivalent to species="GENERIC" in runMacs
if (FALSE) { # \dontrun{
founderPop = runMacs2(nInd=10,nChr=1,segSites=100)

# runMacs() Implementation of the CATTLE demographic model following
#  Macleod et al. (2013) https://doi.org/10.1093/molbev/mst125
cattleGenome = 2.8e9 # https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_002263795.3/
(cattleChr = round(cattleGenome / 30))
recRate = 9.26e-09
(cattleGenLen = recRate * cattleChr)
cattleMutRate = 9.4e-9
runMacs2(nInd = 10, nChr = 1, Ne = 90, bp = cattleChr,
         genLen = cattleGenLen, mutRate = cattleMutRate,
         histNe  = c(120, 250, 350, 1000, 1500, 2000, 2500, 3500, 7000, 10000, 17000, 62000),
         histGen = c(  3,   6,  12,   18,   24,  154,  454,  654, 1754,  2354,  3354, 33154),
         returnCommand = TRUE)
} # }
```
