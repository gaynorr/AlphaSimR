# Importing Data into AlphaSimR

## Introduction

Most simulations start from founder genomes simulated by `runMacs` or
`quickHaplo`. Sometimes it is better to start from real data: the
haplotypes or genotypes of an existing breeding population, a genetic
map from a linkage study, or marker effects estimated in a genomic
prediction model. This article shows how to bring each of these into
`AlphaSimR` and start a simulation from them.

Three functions create a founder population from external data:

| Function | Input | Use when |
|:---|:---|:---|
| `importHaplo` | phased haplotypes | the phase of every allele is known |
| `importInbredGeno` | genotypes of inbred lines | the individuals are fully inbred, so genotypes give the haplotypes |
| `newMapPop` | lists in `AlphaSimR`’s internal format | another function has produced that format already |

All of them need a genetic map, which `importGenMap` formats. Each
returns a `MapPop`, or a `NamedMapPop` when a pedigree is supplied, that
is passed to `SimParam$new` like any other founder population.

So that the article can run anywhere, its examples make their own
stand-in for external data instead of reading files from disk.

## The genetic map

A genetic map is a `data.frame` whose first three columns are the marker
name, the chromosome and the map position. Here is a small map, in
centimorgans as it would usually come from a linkage study:

``` r

mapCM = data.frame(
  marker = paste0("snp", 1:8),
  chr = rep(c("1", "2"), each = 4),
  posCM = c(0, 35, 80, 115, 5, 30, 60, 85)
)
mapCM
#>   marker chr posCM
#> 1   snp1   1     0
#> 2   snp2   1    35
#> 3   snp3   1    80
#> 4   snp4   1   115
#> 5   snp5   2     5
#> 6   snp6   2    30
#> 7   snp7   2    60
#> 8   snp8   2    85
```

`AlphaSimR` measures map positions in Morgans, so positions in
centimorgans are divided by 100. Positions are absolute, measured from
the start of the chromosome. They are kept as supplied, so they must not
be negative, and a map that starts at 5 cM leaves 5 cM before its first
marker in which crossovers can still occur.

``` r

genMap = data.frame(
  marker = mapCM$marker,
  chr = mapCM$chr,
  pos = mapCM$posCM / 100
)
str(importGenMap(genMap))
#> List of 2
#>  $ 1: Named num [1:4] 0 0.35 0.8 1.15
#>   ..- attr(*, "names")= chr [1:4] "snp1" "snp2" "snp3" "snp4"
#>  $ 2: Named num [1:4] 0.05 0.3 0.6 0.85
#>   ..- attr(*, "names")= chr [1:4] "snp5" "snp6" "snp7" "snp8"
```

By default each chromosome ends at its last marker. When the full length
of a chromosome is known, give it with `genLen`, one value per
chromosome in Morgans, so that crossovers beyond the last marker are
simulated too. Each length must be at least the position of the
chromosome’s last marker.

``` r

genLen = c(1.25, 0.95)
```

## Phased haplotypes

`importHaplo` takes a matrix with one row per haplotype and one column
per marker. The haplotypes of an individual are in consecutive rows, so
for a diploid the first two rows are the two haplotypes of the first
individual. Alleles are coded 0 and 1, and the column names are the
marker names used in the genetic map.

Here we stand in for real data by drawing haplotypes for six diploid
individuals at random.

``` r

nInd = 6
haplo = matrix(rbinom(2 * nInd * nrow(genMap), size = 1, prob = 0.5),
               nrow = 2 * nInd)
colnames(haplo) = genMap$marker
head(haplo, 4)
#>      snp1 snp2 snp3 snp4 snp5 snp6 snp7 snp8
#> [1,]    0    1    0    0    0    0    1    1
#> [2,]    0    1    0    1    0    0    1    1
#> [3,]    1    0    1    0    0    0    1    1
#> [4,]    0    0    0    0    1    0    0    0
```

A pedigree is optional. With one, the individuals keep their own IDs and
parents, and the result is a `NamedMapPop`. It can be a vector of IDs,
or a `data.frame` whose first three columns are the ID, mother and
father.

``` r

ped = data.frame(id = paste0("ind", 1:nInd),
                 mother = "0",
                 father = "0")

founderPop = importHaplo(haplo = haplo,
                         genMap = genMap,
                         ploidy = 2L,
                         ped = ped,
                         genLen = genLen)
founderPop
#> An object of class "NamedMapPop" 
#> Ploidy: 2 
#> Individuals: 6 
#> Chromosomes: 2 
#> Loci: 8
```

The imported haplotypes come back unchanged:

``` r

all(pullSegSiteHaplo(founderPop) == haplo)
#> [1] TRUE
```

For large data sets the haplotype matrix can be stored as `raw`, which
uses one byte per allele instead of the four of an integer matrix or the
eight of a numeric one. `pullSegSiteHaplo`, `pullSnpHaplo` and
`pullMarkerHaplo` return this format with `asRaw = TRUE`, which makes it
easy to keep a subset of a population’s markers, as when a sequence is
thinned to the density of a SNP array:

``` r

keep = genMap[c(1, 3, 5, 7), ]
rawHaplo = pullMarkerHaplo(founderPop, markers = keep$marker,
                           asRaw = TRUE)
thinnedPop = importHaplo(haplo = rawHaplo, genMap = keep)
thinnedPop
#> An object of class "MapPop" 
#> Ploidy: 2 
#> Individuals: 6 
#> Chromosomes: 2 
#> Loci: 4
```

## Genotypes of inbred lines

Genotyping usually gives unphased genotypes rather than haplotypes. For
fully inbred lines that loses nothing, because both haplotypes are the
same. `importInbredGeno` takes genotypes with one row per individual,
coded either 0, 1, 2 or -1, 0, 1; it detects which. Fractional values
are rounded to the nearest homozygote. A heterozygote is equally far
from both, and R rounds a half to the even number, so it becomes
homozygous for the “0” allele.

``` r

geno = 2 * matrix(rbinom(nInd * nrow(genMap), size = 1, prob = 0.5),
                  nrow = nInd)
colnames(geno) = genMap$marker

inbredPop = importInbredGeno(geno = geno, genMap = genMap,
                             ped = paste0("line", 1:nInd))
pullSegSiteGeno(inbredPop)
#>       snp1 snp2 snp3 snp4 snp5 snp6 snp7 snp8
#> line1    0    0    0    0    2    0    0    2
#> line2    0    0    0    0    2    2    0    2
#> line3    2    0    0    0    2    2    2    0
#> line4    2    2    0    0    2    2    0    0
#> line5    0    2    0    2    0    0    2    0
#> line6    0    2    2    2    2    0    2    2
```

## PLINK files

PLINK’s (Purcell et al. 2007) text format stores a pedigree and
genotypes in a `.ped` file and the map in a `.map` file. The `.ped` file
has six columns describing each individual (family, ID, father, mother,
sex and phenotype) followed by two allele columns per marker. The `.map`
file has four columns: chromosome, marker name, position in centimorgans
and position in base pairs.

Both are plain text and can be read with `read.table`. To make a pair to
read, we write one with `writePlink`, which needs a simulation with a
trait and a SNP chip.

``` r

SP = SimParam$new(founderPop)
SP$nThreads = 1L
SP$addTraitA(nQtlPerChr = 2)
SP$setVarE(h2 = 0.5)
SP$addSnpChip(nSnpPerChr = 2)
pop = newPop(founderPop, simParam = SP)

baseName = file.path(tempdir(), "example")
writePlink(pop, baseName = baseName, simParam = SP)
```

Read the two files back, keeping the alleles as text. `AlphaSimR` has no
physical map, so `writePlink` fills the base pair column with each
site’s index on its chromosome.

``` r

pedFile = read.table(paste0(baseName, ".ped"), colClasses = "character")
mapFile = read.table(paste0(baseName, ".map"), colClasses = "character")
mapFile
#>   V1   V2  V3 V4
#> 1  1 snp3  80  3
#> 2  1 snp4 115  4
#> 3  2 snp6  30  2
#> 4  2 snp8  85  4
```

`writePlink` codes the alleles as “1” and “2”. Each marker’s two allele
columns are split into the individual’s first and second haplotype,
recoded to 0 and 1, and interleaved so that each individual’s two
haplotypes are in consecutive rows. The map positions are converted from
centimorgans to Morgans.

``` r

alleles = as.matrix(pedFile[, -(1:6)])
allele1 = alleles[, seq(1, ncol(alleles), by = 2), drop = FALSE]
allele2 = alleles[, seq(2, ncol(alleles), by = 2), drop = FALSE]

plinkHaplo = matrix(0L, nrow = 2 * nrow(alleles), ncol = ncol(allele1))
plinkHaplo[seq(1, nrow(plinkHaplo), by = 2), ] = (allele1 == "2") * 1L
plinkHaplo[seq(2, nrow(plinkHaplo), by = 2), ] = (allele2 == "2") * 1L
colnames(plinkHaplo) = mapFile$V2

plinkMap = data.frame(marker = mapFile$V2,
                      chr = mapFile$V1,
                      pos = as.numeric(mapFile$V3) / 100)

# PLINK lists the father before the mother
plinkPed = data.frame(id = pedFile$V2,
                      mother = pedFile$V4,
                      father = pedFile$V3)

plinkPop = importHaplo(haplo = plinkHaplo, genMap = plinkMap,
                       ped = plinkPed)
all(pullSegSiteHaplo(plinkPop) == pullSnpHaplo(pop, simParam = SP))
#> [1] TRUE
```

This round trip keeps the phase only because `writePlink` writes each
individual’s haplotypes in order. Genotypes from a SNP array or from
sequencing are not phased: PLINK does not record which allele of a
heterozygote is on which haplotype. Treating the first allele column as
one haplotype would then pair alleles at random, which breaks up the
linkage disequilibrium in the data. Inbred lines can be imported with
`importInbredGeno`, but outbred individuals, such as most animals,
should be phased with dedicated phasing software before their haplotypes
are imported. Real PLINK files also tend to code alleles as nucleotides
and to mark missing genotypes with “0”, so each marker needs recoding to
0 and 1 against a chosen reference allele, and missing genotypes need
imputing first.

PLINK’s binary `.bed` format is not plain text. Packages that read it,
such as `genio` and `BEDMatrix`, return a genotype matrix that can be
handled as above.

## Starting a simulation

An imported founder population starts a simulation in the usual way.
When the causal loci and their effects are known, for example from a
mapping study, `SimParam$importTrait` adds a trait from marker names and
effects instead of sampling them. Here two markers on each chromosome
are given additive effects:

``` r

SP = SimParam$new(founderPop)
SP$nThreads = 1L
SP$importTrait(markerNames = c("snp1", "snp3", "snp6", "snp8"),
               addEff = c(0.5, -0.25, 0.4, 0.1),
               name = "Yield")
```

`domEff` adds dominance effects. Additive-by-additive epistasis is added
with `epiPairs`, a two-column matrix naming the interacting pairs of
markers, and `epiEff`, their effects. Every marker must then be in
exactly one pair, and a pair may span two chromosomes.

``` r

SP$importTrait(markerNames = c("snp2", "snp4", "snp5", "snp7"),
               addEff = c(0.3, 0.2, -0.1, 0.4),
               epiPairs = rbind(c("snp2", "snp5"),
                                c("snp4", "snp7")),
               epiEff = c(0.2, -0.3),
               name = "Height")
```

A SNP chip whose markers are known, such as a commercial array, is added
by marker name with `addSnpChipByName`:

``` r

SP$addSnpChipByName(markers = c("snp1", "snp2", "snp5", "snp6"),
                    name = "Array")
```

The founders then carry their own IDs into the simulation, and every
function works as usual:

``` r

pop = newPop(founderPop, simParam = SP)
pop@id
#> [1] "ind1" "ind2" "ind3" "ind4" "ind5" "ind6"
gv(pop)
#>      Yield Height
#> [1,] -0.55    0.6
#> [2,] -0.40   -0.5
#> [3,] -0.60    0.3
#> [4,] -0.10   -0.3
#> [5,] -0.50   -0.6
#> [6,]  0.80    0.1
pullSnpGeno(pop, snpChip = "Array", simParam = SP)
#>      snp1 snp2 snp5 snp6
#> ind1    0    2    0    0
#> ind2    1    0    1    0
#> ind3    0    2    1    1
#> ind4    1    1    0    1
#> ind5    1    2    1    0
#> ind6    2    0    1    2
```

## Further reading

The [Demographic
Models](https://gaynorr.github.io/AlphaSimR/articles/DemographicModels.md)
article shows how to simulate and import founder genomes simulated by
`msprime` and `stdpopsim`, and the [Gene Drop
Simulations](https://gaynorr.github.io/AlphaSimR/articles/GeneDropSimulations.md)
article shows how to simulate genomes through a known pedigree, starting
from imported founders.

## References

Purcell, Shaun, Benjamin Neale, Kathe Todd-Brown, et al. 2007. “PLINK: A
Tool Set for Whole-Genome Association and Population-Based Linkage
Analyses.” *The American Journal of Human Genetics* 81 (3): 559–75.
<https://doi.org/10.1086/519795>.
