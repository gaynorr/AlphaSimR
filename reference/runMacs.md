# Create founder haplotypes using MaCS

Uses the \`MaCS\` software to produce founder haplotypes (Chen et al.
2009) .

## Usage

``` r
runMacs(
  nInd,
  nChr = 1,
  segSites = NULL,
  inbred = FALSE,
  species = "GENERIC",
  split = NULL,
  ploidy = 2L,
  manualCommand = NULL,
  manualGenLen = NULL,
  nThreads = NULL,
  mutRate = NULL
)
```

## Arguments

- nInd:

  number of individuals to simulate.

- nChr:

  number of chromosomes to simulate (using independent simulations)

- segSites:

  number of segregating sites to keep per chromosome. A value of `NULL`
  results in retaining all simulated segregating sites. Requesting more
  sites than were generated raises an error.

- inbred:

  should founder individuals be inbred by replicating their
  whole-chromosome haplotypes (see also `ploidy`). This creates fully
  homozygous founders without simulating a history of selfing.

- species:

  demographic model to simulate (see details).

- split:

  an optional historic population split in terms of generations ago.

- ploidy:

  level of species to simulate `nInd * ploidy` whole-chromosome
  haplotypes per chromosome unless `inbred=TRUE`, where `nInd`
  haplotypes are simulated and each is copied across all homologues of
  an individual. Unlike
  [`runMacs2`](https://gaynorr.github.io/AlphaSimR/reference/runMacs2.md),
  this does not rescale the demographic model's effective population
  sizes when ploidy changes.

- manualCommand:

  user provided \`MaCS\` options. For advanced users only. See the
  [Demographic Models
  article](https://gaynorr.github.io/AlphaSimR/articles/DemographicModels.html)
  for details.

- manualGenLen:

  user provided genetic length. This must be supplied if using
  `manualCommand`. If not using `manualCommand`, this value will replace
  the predefined genetic length for the species. However, this genetic
  length is only used by AlphaSimR and is not passed to \`MaCS\`, so
  \`MaCS\` still uses the predefined genetic length. For advanced users
  only.

- nThreads:

  if OpenMP is available, this will allow for simulating chromosomes in
  parallel. If the value is NULL, the number of threads is automatically
  detected.

- mutRate:

  optional mutation rate per base pair per generation to reduce or
  increase the number of segregating sites; NULL uses the preset
  mutation rate in species demographic models (GENERIC: 1e-8; CATTLE:
  9.4e-9; WHEAT: 2e-9; MAIZE: 1.25e-8). Cannot be combined with
  manualCommand.

## Value

an object of
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)

## Details

There are currently four demographic models available: GENERIC, CATTLE,
WHEAT, and MAIZE.

The GENERIC demographic model is meant to be a reasonable all-purpose
choice for breeding simulations. It runs quickly and models a population
with an effective population size that has gone through several historic
bottlenecks. This demographic model has the same parameters as the
default arguments in the
[`runMacs2`](https://gaynorr.github.io/AlphaSimR/reference/runMacs2.md)
function, so examine that function for the details.

The CATTLE demographic model is based on estimated demographic
parameters from real genome sequence data (MacLeod et al. 2013) .

The WHEAT (Gaynor et al. 2017) and MAIZE (Hickey et al. 2014)
demographic models have been included due to their use in previous
simulations. Note that neither faithfully represent demographic
histories of these species. This is apparent by the lower number of
segregating sites simulated by each demographic models relative to their
real-world analogs. Adjusting these demographic models to better
represent their real-world analogs would result in a drastic increase to
runtime with \`MaCS\`.

For a fixed sample size, chromosome length, and demographic history,
expected site counts scale with `mutRate`. Reducing the rate reduces
sequence diversity and memory usage and may save simulation time, but
ancestry simulation limits the runtime saving. The number of sites
remains random, so allow a margin above `segSites` when choosing a rate.
Consider whether reduced diversity suits the simulation's goals and
report the mutation rate used.

See the [Demographic Models
article](https://gaynorr.github.io/AlphaSimR/articles/DemographicModels.html)
for further information on `runMacs` and demographic models.

Segregating sites are placed at absolute genetic map positions, scaled
from their positions on the simulated chromosome by its genetic length.
Each chromosome keeps that genetic length, which extends past its last
site, and its centromere is placed at half of it, whichever sites are
returned.

Results from a seed are reproducible on the same platform and build, but
not necessarily across platforms. \`MaCS\` draws its random numbers from
seeds taken from R's random number generator, and those numbers are the
same everywhere, but the floating-point mathematics applied to them can
differ in the last bits between operating systems and compilers. Such a
difference usually changes only the last digits of site positions, but
it can also change the simulated history of a chromosome and so give
different haplotypes. When founders must be identical across machines,
create them once and save them, for example with `saveRDS`, rather than
running `runMacs` again on each machine.

## References

Chen GK, Marjoram P, Wall JD (2009). “Fast and Flexible Simulation of
DNA Sequence Data.” *Genome Research*, **19**(1), 136–142.
[doi:10.1101/gr.083634.108](https://doi.org/10.1101/gr.083634.108) .
<https://genome.cshlp.org/content/19/1/136>.  
  
Gaynor RC, Gorjanc G, Bentley AR, Ober ES, Howell P, Jackson R, Mackay
IJ, Hickey JM (2017). “A Two-Part Strategy for Using Genomic Selection
to Develop Inbred Lines.” *Crop Science*, **57**(5), 2372–2386.
[doi:10.2135/cropsci2016.09.0742](https://doi.org/10.2135/cropsci2016.09.0742)
.
<https://acsess.onlinelibrary.wiley.com/doi/full/10.2135/cropsci2016.09.0742>.  
  
Hickey JM, Dreisigacker S, Crossa J, Hearne S, Babu R, Prasanna BM,
Grondona M, Zambelli A, Windhausen VS, Mathews K, Gorjanc G (2014).
“Evaluation of Genomic Selection Training Population Designs and
Genotyping Strategies in Plant Breeding Programs Using Simulation.”
*Crop Science*, **54**(4), 1476–1488.
[doi:10.2135/cropsci2013.03.0195](https://doi.org/10.2135/cropsci2013.03.0195)
.  
  
MacLeod IM, Larkin DM, Lewin HA, Hayes BJ, Goddard ME (2013). “Inferring
Demography from Runs of Homozygosity in Whole-Genome Sequence, with
Correction for Sequence Errors.” *Molecular Biology and Evolution*,
**30**(9), 2209–2223.
[doi:10.1093/molbev/mst125](https://doi.org/10.1093/molbev/mst125) .

## Examples

``` r
# Creates a population of 10 outbred individuals
# Their genome consists of 1 chromosome and retains 100 segregating sites
if (FALSE) { # \dontrun{
founderPop = runMacs(nInd=10,nChr=1,segSites=100)
} # }
```
