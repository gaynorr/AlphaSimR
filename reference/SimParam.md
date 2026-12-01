# Simulation parameters

Container for global simulation parameters. Saving this object as SP
will allow it to be accessed by function defaults.

A simulation starts by creating a new `SimParam` object with
`SimParam$new()` and a founder population. It is recommended that you
save the object with the name `SP`, because subsequent functions will
check your global environment for an object of this name if their
`simParam` arguments are `NULL`. This allows you to call these functions
without explicitly supplying a `simParam` argument with every call.

The object is then changed through its methods, such as
`SP$addTraitA()`, each of which has its own help page.

## Details

### Methods by task

- Starting a simulation:

  [`setSexes()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setSexes.md),
  [`setTrackPed()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackPed.md),
  [`setTrackRec()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackRec.md),
  [`resetPed()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-resetPed.md)

- Adding traits:

  [`addTraitA()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitA.md),
  [`addTraitAD()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAD.md),
  [`addTraitAE()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAE.md),
  [`addTraitADE()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADE.md),
  [`addTraitAG()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAG.md),
  [`addTraitADG()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADG.md),
  [`addTraitAEG()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAEG.md),
  [`addTraitADEG()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADEG.md),
  [`altAddTraitAD()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-altAddTraitAD.md),
  [`manAddTrait()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-manAddTrait.md),
  [`importTrait()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-importTrait.md).
  Each `addTrait` method models additive effects plus the effects named
  in its suffix: D for dominance, E for epistasis and G for
  genotype-by-environment interaction.

- Phenotypes:

  [`setVarE()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setVarE.md),
  [`setCorE()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setCorE.md)
  (deprecated)

- Choosing loci and SNP chips:

  [`restrSegSites()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-restrSegSites.md),
  [`addSnpChip()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChip.md),
  [`addSnpChipByName()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChipByName.md),
  [`addStructuredSnpChip()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addStructuredSnpChip.md),
  [`setFounderHap()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setFounderHap.md)

- Genetic maps and recombination:

  [`setRecombRatio()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setRecombRatio.md),
  [`switchGenMap()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchGenMap.md),
  [`switchFemaleMap()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchFemaleMap.md),
  [`switchMaleMap()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchMaleMap.md)

- Changing traits:

  [`switchTrait()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchTrait.md),
  [`removeTrait()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-removeTrait.md),
  [`rescaleTraits()`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-rescaleTraits.md)

The methods `addToRec()`, `ibdHaplo()`, `updateLastId()` and
`addToPed()` are for use by AlphaSimR itself and are not documented.

## Fields

- `snpChips`:

  list of SNP chips

- `invalidQtl`:

  list of segregating sites that aren't valid QTL

- `invalidSnp`:

  list of segregating sites that aren't valid SNP

- `founderPop`:

  reference population used for variance scaling. It starts as the
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  the SimParam was created with, and new traits are scaled against it.
  It can be replaced by a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  from the same simulation, such as the population at the end of a
  burn-in, and
  [`rescaleTraits`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-rescaleTraits.md)
  then scales the traits against that population. This is for advanced
  use: every existing population must then be updated with
  [`resetPop`](https://gaynorr.github.io/AlphaSimR/reference/resetPop.md),
  which clears phenotypes and EBVs, and the error variances must be set
  again with
  [`setVarE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setVarE.md).

- `finalizePop`:

  function applied to newly created populations. It is run as the last
  step of creating a new population and provides a way to automatically
  modify populations. The function must satisfy these four
  requirements: 1) The first argument is a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  object which will be used in this function; 2) The second argument is
  a SimParam object to provide access to global parameters; 3) The
  remaining arguments are passed via `...`; and 4) The return is a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  object. See
  [`asCategorical`](https://gaynorr.github.io/AlphaSimR/reference/asCategorical.md)
  for an example.

- `allowEmptyPop`:

  if true, population arguments with nInd=0 will return an empty
  population with a warning instead of an error.

- `finalizePheno`:

  function applied to newly generated phenotype values. It is run as the
  last step of generating new phenotype values and provides a way to
  automatically modify phenotype values. While `finalizePop` function
  can be used to a similar effect, `finalizePheno` function provides
  more granular support over finalizing phenotype values in new and
  existing populations, say, when we repeatedly call
  [`setPheno`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md)
  on the existing population (which would not trigger use of
  `finalizePop`). The function must satisfy these five requirements: 1)
  The first argument is a matrix of phenotype values, which will be used
  in this function and should have dimensions as `pop@pheno`; 2) The
  second argument is a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  object to provide access to population specific values; 3) The third
  argument must be a SimParam object to provide access to global
  parameters; 4) The remaining arguments must be passed via `...`;
  and 5) The return is a matrix of phenotype values that will form the
  new `pop@pheno`, so the function should not change column or row
  order. See
  [`asCategorical`](https://gaynorr.github.io/AlphaSimR/reference/asCategorical.md)
  for an example.

- `v`:

  the crossover interference parameter for a gamma model of
  recombination. A value of 1 indicates no crossover interference (e.g.
  Haldane mapping function). A value of 2.6 approximates the degree of
  crossover interference implied by the Kosambi mapping function.
  (default is 2.6)

- `p`:

  the proportion of crossovers coming from a non-interfering pathway.
  (default is 0)

- `quadProb`:

  the probability of quadrivalent pairing in an autopolyploid. (default
  is 0)

- `nThreads`:

  number of threads used with OpenMP (when available). Assign `NULL` to
  reset to
  [`getNumThreads()`](https://gaynorr.github.io/AlphaSimR/reference/getNumThreads.md).
  See
  [`vignette("parallelization", package="AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/parallelization.md)
  for setup details.

- `traitNames`:

  vector of trait names

- `snpChipNames`:

  vector of chip names

- `traits`:

  list of traits

- `nChr`:

  number of chromosomes

- `nTraits`:

  number of traits

- `nSnpChips`:

  number of SNP chips

- `segSites`:

  segregating sites per chromosome

- `sexes`:

  sexes used for mating

- `sepMap`:

  are there separate genetic maps for males and females

- `genMap`:

  list of chromosome genetic maps

- `femaleMap`:

  list of chromosome genetic maps for females

- `maleMap`:

  list of chromosome genetic maps for males

- `centromere`:

  position of centromeres on genetic map

- `femaleCentromere`:

  position of centromeres on female genetic map

- `maleCentromere`:

  position of centromeres on male genetic map

- `genLen`:

  genetic length of each chromosome. A chromosome runs from position 0
  to its genetic length, which can lie past its last locus.

- `femaleGenLen`:

  genetic length of each chromosome on the female genetic map

- `maleGenLen`:

  genetic length of each chromosome on the male genetic map

- `lastId`:

  last ID number assigned

- `isTrackPed`:

  is pedigree being tracked

- `pedigree`:

  pedigree matrix for all individuals

- `isTrackRec`:

  is recombination being tracked

- `recHist`:

  list of historic recombination events

- `haplotypes`:

  list of computed IBD haplotypes, named by internal ID

- `varA`:

  additive genetic variance in founderPop

- `varG`:

  total genetic variance in founderPop

- `varE`:

  default error variance

- `version`:

  the version of AlphaSimR used to generate this object

- `activeQtl`:

  a LociMap representing all active QTL in simulation

- `qtlIndex`:

  a list of vectors giving trait specific QTL indices relative to all
  active QTL

## Usage

    SimParam$new(
      founderPop
    )

## Arguments

- `founderPop`:

  an object of
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Settings for how individuals are created and recorded. Make these
#before creating any populations.
SP$setTrackPed(TRUE) #Record the pedigree
SP$setTrackRec(TRUE) #Also record recombination
SP$setSexes("yes_sys") #Assign sexes systematically
SP$setRecombRatio(2) #Twice as much recombination in females

#Keep SNPs and QTL on different segregating sites
SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10)

#Add SNP chips, chosen at random or by marker name
SP$addSnpChip(5)
SP$addSnpChipByName(getSnpMap(snpChip=1, simParam=SP)$id[1:2])

#Add traits, one for each trait model
SP$addTraitA(10)
SP$addTraitAD(10, meanDD=0.5)
SP$addTraitAE(10, relAA=0.1)
SP$addTraitADE(10)
SP$addTraitAG(10, varGxE=2)
SP$addTraitADG(10, meanDD=0.5, varGxE=2)
SP$addTraitAEG(10, varGxE=2)
SP$addTraitADEG(10, meanDD=0.5, varGxE=2)

#Set default error variances from heritabilities, used by setPheno
SP$setVarE(h2=rep(0.5, SP$nTraits))

#Create a population
pop = newPop(founderPop, simParam=SP)
meanP(pop)
#>      Trait1      Trait2      Trait3      Trait4      Trait5      Trait6 
#>  0.03888549 -0.28864439 -0.07972647 -0.14036235  0.60059060  0.21471025 
#>      Trait7      Trait8 
#> -0.05114985  0.11975339 
```
