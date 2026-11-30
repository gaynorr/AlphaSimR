# Package index

## Simulation parameters

The global settings object that holds the genetic map, traits and the
simulation’s bookkeeping.

- [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
  : Simulation parameters
- [`getNumThreads()`](https://gaynorr.github.io/AlphaSimR/reference/getNumThreads.md)
  : Number of available threads
- [`isOpenMPAvailable()`](https://gaynorr.github.io/AlphaSimR/reference/isOpenMPAvailable.md)
  : Check if OpenMP is available

## SimParam methods

Methods called on a SimParam object, as in `SP$addTraitA()`, in the
order of the overview on the SimParam page.

- [`SimParam-setSexes`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setSexes.md)
  [`SimParam$setSexes`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setSexes.md)
  : Set how sexes are assigned
- [`SimParam-setTrackPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackPed.md)
  [`SimParam$setTrackPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackPed.md)
  : Turn pedigree tracking on or off
- [`SimParam-setTrackRec`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackRec.md)
  [`SimParam$setTrackRec`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setTrackRec.md)
  : Turn recombination tracking on or off
- [`SimParam-resetPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-resetPed.md)
  [`SimParam$resetPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-resetPed.md)
  : Reset the pedigree
- [`SimParam-addTraitA`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitA.md)
  [`SimParam$addTraitA`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitA.md)
  : Add additive traits
- [`SimParam-addTraitAD`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAD.md)
  [`SimParam$addTraitAD`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAD.md)
  : Add additive and dominance traits
- [`SimParam-addTraitAE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAE.md)
  [`SimParam$addTraitAE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAE.md)
  : Add additive and epistatic traits
- [`SimParam-addTraitADE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADE.md)
  [`SimParam$addTraitADE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADE.md)
  : Add additive, dominance and epistatic traits
- [`SimParam-addTraitAG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAG.md)
  [`SimParam$addTraitAG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAG.md)
  : Add additive traits with GxE
- [`SimParam-addTraitADG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADG.md)
  [`SimParam$addTraitADG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADG.md)
  : Add additive and dominance traits with GxE
- [`SimParam-addTraitAEG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAEG.md)
  [`SimParam$addTraitAEG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitAEG.md)
  : Add additive and epistatic traits with GxE
- [`SimParam-addTraitADEG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADEG.md)
  [`SimParam$addTraitADEG`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addTraitADEG.md)
  : Add additive, dominance and epistatic traits with GxE
- [`SimParam-altAddTraitAD`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-altAddTraitAD.md)
  [`SimParam$altAddTraitAD`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-altAddTraitAD.md)
  : Add an additive and dominance trait by an alternative method
- [`SimParam-manAddTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-manAddTrait.md)
  [`SimParam$manAddTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-manAddTrait.md)
  : Add a trait from a LociMap
- [`SimParam-importTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-importTrait.md)
  [`SimParam$importTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-importTrait.md)
  : Import traits from QTL effects
- [`SimParam-setVarE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setVarE.md)
  [`SimParam$setVarE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setVarE.md)
  : Set default error variances
- [`SimParam-setCorE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setCorE.md)
  [`SimParam$setCorE`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setCorE.md)
  : Set default error correlations
- [`SimParam-restrSegSites`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-restrSegSites.md)
  [`SimParam$restrSegSites`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-restrSegSites.md)
  : Restrict which segregating sites can be SNPs or QTL
- [`SimParam-addSnpChip`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChip.md)
  [`SimParam$addSnpChip`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChip.md)
  : Add a SNP chip
- [`SimParam-addSnpChipByName`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChipByName.md)
  [`SimParam$addSnpChipByName`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addSnpChipByName.md)
  : Add a SNP chip by marker name
- [`SimParam-addStructuredSnpChip`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addStructuredSnpChip.md)
  [`SimParam$addStructuredSnpChip`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-addStructuredSnpChip.md)
  : Add structured SNP chips
- [`SimParam-setFounderHap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setFounderHap.md)
  [`SimParam$setFounderHap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setFounderHap.md)
  : Set founder haplotypes
- [`SimParam-setRecombRatio`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setRecombRatio.md)
  [`SimParam$setRecombRatio`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-setRecombRatio.md)
  : Set the female to male recombination ratio
- [`SimParam-switchGenMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchGenMap.md)
  [`SimParam$switchGenMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchGenMap.md)
  : Replace the genetic map
- [`SimParam-switchFemaleMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchFemaleMap.md)
  [`SimParam$switchFemaleMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchFemaleMap.md)
  : Replace the female genetic map
- [`SimParam-switchMaleMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchMaleMap.md)
  [`SimParam$switchMaleMap`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchMaleMap.md)
  : Replace the male genetic map
- [`SimParam-switchTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchTrait.md)
  [`SimParam$switchTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-switchTrait.md)
  : Replace a trait
- [`SimParam-removeTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-removeTrait.md)
  [`SimParam$removeTrait`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-removeTrait.md)
  : Remove a trait
- [`SimParam-rescaleTraits`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-rescaleTraits.md)
  [`SimParam$rescaleTraits`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-rescaleTraits.md)
  : Rescale traits

## Founder genomes

Create or import the founder haplotypes and genetic map that start a
simulation.

- [`runMacs()`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md)
  : Create founder haplotypes using MaCS
- [`runMacs2()`](https://gaynorr.github.io/AlphaSimR/reference/runMacs2.md)
  : Alternative wrapper for MaCS
- [`quickHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/quickHaplo.md)
  : Quick founder haplotype simulation
- [`newMapPop()`](https://gaynorr.github.io/AlphaSimR/reference/newMapPop.md)
  : New MapPop
- [`importHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/importHaplo.md)
  : Import haplotypes
- [`importInbredGeno()`](https://gaynorr.github.io/AlphaSimR/reference/importInbredGeno.md)
  : Import inbred, diploid genotypes
- [`importGenMap()`](https://gaynorr.github.io/AlphaSimR/reference/importGenMap.md)
  : Import genetic map
- [`sampleHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/sampleHaplo.md)
  : Sample haplotypes from a MapPop
- [`addSegSite()`](https://gaynorr.github.io/AlphaSimR/reference/addSegSite.md)
  : Add segregating site to MapPop
- [`cChr()`](https://gaynorr.github.io/AlphaSimR/reference/cChr.md) :
  Combine MapPop chromosomes
- [`predictSegSitesMoments()`](https://gaynorr.github.io/AlphaSimR/reference/predictSegSitesMoments.md)
  : Predict moments of segregating-site counts

## Creating and managing populations

Build populations, combine and split them, and query their size and
composition.

- [`newPop()`](https://gaynorr.github.io/AlphaSimR/reference/newPop.md)
  : Create new population
- [`newEmptyPop()`](https://gaynorr.github.io/AlphaSimR/reference/newEmptyPop.md)
  : Creates an empty population
- [`newMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/newMultiPop.md)
  : Create new Multi Population
- [`newEmptyMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/newEmptyMultiPop.md)
  : Creates an empty Multi Population
- [`mergePops()`](https://gaynorr.github.io/AlphaSimR/reference/mergePops.md)
  : Merge list of populations
- [`mergeMultiPops()`](https://gaynorr.github.io/AlphaSimR/reference/mergeMultiPops.md)
  : Merge Pop and MultiPop objects
- [`splitPop()`](https://gaynorr.github.io/AlphaSimR/reference/splitPop.md)
  : Split Pop or MultiPop
- [`flattenMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md)
  : Flatten a MultiPop object to a specified depth
- [`unnameMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/unnameMultiPop.md)
  : Remove names from a MultiPop
- [`resetPop()`](https://gaynorr.github.io/AlphaSimR/reference/resetPop.md)
  : Reset population
- [`attrition()`](https://gaynorr.github.io/AlphaSimR/reference/attrition.md)
  : Lose individuals at random
- [`isPop()`](https://gaynorr.github.io/AlphaSimR/reference/isPop.md) :
  Test if object is of a Population class
- [`nInd()`](https://gaynorr.github.io/AlphaSimR/reference/nInd.md) :
  Number of individuals
- [`nPop()`](https://gaynorr.github.io/AlphaSimR/reference/nPop.md) :
  Number of populations
- [`isFemale()`](https://gaynorr.github.io/AlphaSimR/reference/isFemale.md)
  [`isMale()`](https://gaynorr.github.io/AlphaSimR/reference/isFemale.md)
  : Test if individuals of a population are female or male

## Crossing and reproduction

- [`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md)
  : Make designed crosses
- [`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md)
  : Make designed crosses
- [`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md)
  : Make random crosses
- [`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md)
  : Make random crosses
- [`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md)
  : Select and randomly cross
- [`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md)
  : Pedigree cross
- [`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md) :
  Self individuals
- [`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md)
  : Generates DH lines
- [`hybridCross()`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md)
  : Hybrid crossing

## Ploidy, mutation and genome editing

- [`reduceGenome()`](https://gaynorr.github.io/AlphaSimR/reference/reduceGenome.md)
  : Create individuals with reduced ploidy
- [`doubleGenome()`](https://gaynorr.github.io/AlphaSimR/reference/doubleGenome.md)
  : Double the ploidy of individuals
- [`mergeGenome()`](https://gaynorr.github.io/AlphaSimR/reference/mergeGenome.md)
  : Combine genomes of individuals
- [`mutate()`](https://gaynorr.github.io/AlphaSimR/reference/mutate.md)
  : Add Random Mutations
- [`editGenome()`](https://gaynorr.github.io/AlphaSimR/reference/editGenome.md)
  : Edit genome
- [`editGenomeTopQtl()`](https://gaynorr.github.io/AlphaSimR/reference/editGenomeTopQtl.md)
  : Edit genome - the top QTL

## Phenotypes

- [`setPheno()`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md)
  : Set phenotypes
- [`asCategorical()`](https://gaynorr.github.io/AlphaSimR/reference/asCategorical.md)
  : Convert a normal (Gaussian) trait to an ordered categorical
  (threshold) trait
- [`asLogNormal()`](https://gaynorr.github.io/AlphaSimR/reference/asLogNormal.md)
  : Convert a normal (Gaussian) trait to a log-normal trait
- [`asPoisson()`](https://gaynorr.github.io/AlphaSimR/reference/asPoisson.md)
  : Convert a normal (Gaussian) trait to a count (Poisson) trait
- [`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md)
  : Set GCA as phenotype
- [`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)
  : Set progeny test as phenotype
- [`calcGCA()`](https://gaynorr.github.io/AlphaSimR/reference/calcGCA.md)
  : Calculate GCA

## Selection

- [`selectInd()`](https://gaynorr.github.io/AlphaSimR/reference/selectInd.md)
  : Select individuals
- [`selectFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectFam.md)
  : Select families
- [`selectWithinFam()`](https://gaynorr.github.io/AlphaSimR/reference/selectWithinFam.md)
  : Select individuals within families
- [`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md)
  : Select open pollinating plants
- [`selectPop()`](https://gaynorr.github.io/AlphaSimR/reference/selectPop.md)
  : Select populations
- [`selectMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/selectMultiPop.md)
  : Select units from a MultiPop hierarchy
- [`selectOC()`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md)
  : Select individuals with restricted inbreeding
- [`selIndex()`](https://gaynorr.github.io/AlphaSimR/reference/selIndex.md)
  : Selection index
- [`smithHazel()`](https://gaynorr.github.io/AlphaSimR/reference/smithHazel.md)
  : Calculate Smith-Hazel weights
- [`selInt()`](https://gaynorr.github.io/AlphaSimR/reference/selInt.md)
  : Selection intensity
- [`usefulness()`](https://gaynorr.github.io/AlphaSimR/reference/usefulness.md)
  : Usefulness criterion
- [`calcPopValue()`](https://gaynorr.github.io/AlphaSimR/reference/calcPopValue.md)
  : Calculate values from Pop or MultiPop objects
- [`calcPopSummary()`](https://gaynorr.github.io/AlphaSimR/reference/calcPopSummary.md)
  : Calculate summaries across a population hierarchy

## Genomic and pedigree prediction

Fit RR-BLUP or pedigree BLUP models to a training population and use
them to set estimated breeding values.

- [`RRBLUP()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md)
  : RR-BLUP Model
- [`RRBLUP_D()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
  : RR-BLUP Model with Dominance
- [`RRBLUP_GCA()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
  : RR-BLUP GCA Model
- [`RRBLUP_SCA()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md)
  : RR-BLUP SCA Model
- [`RRBLUPMemUse()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUPMemUse.md)
  : RRBLUP Memory Usage
- [`pedBLUP()`](https://gaynorr.github.io/AlphaSimR/reference/pedBLUP.md)
  : Pedigree BLUP
- [`setEBV()`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md)
  : Set estimated breeding values (EBV)
- [`RRsol-class`](https://gaynorr.github.io/AlphaSimR/reference/RRsol-class.md)
  : RR-BLUP Solution
- [`PedSol-class`](https://gaynorr.github.io/AlphaSimR/reference/PedSol-class.md)
  : Pedigree BLUP solution

## Mixed model solvers

Lower-level solvers that work on matrices rather than populations.

- [`solveUVM()`](https://gaynorr.github.io/AlphaSimR/reference/solveUVM.md)
  : Solve Univariate Model
- [`solveMVM()`](https://gaynorr.github.io/AlphaSimR/reference/solveMVM.md)
  : Solve Multivariate Model
- [`solveMKM()`](https://gaynorr.github.io/AlphaSimR/reference/solveMKM.md)
  : Solve Multikernel Model
- [`solveRRBLUP()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUP.md)
  : Solve RR-BLUP
- [`solveRRBLUPMV()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUPMV.md)
  : Solve Multivariate RR-BLUP
- [`solveRRBLUPMK()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUPMK.md)
  : Solve Multikernel RR-BLUP
- [`solveRRBLUP_EM()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUP_EM.md)
  : Solve RR-BLUP with EM
- [`solveRRBLUP_EM2()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUP_EM2.md)
  : Solve RR-BLUP with EM and 2 random effects
- [`solveRRBLUP_EM3()`](https://gaynorr.github.io/AlphaSimR/reference/solveRRBLUP_EM3.md)
  : Solve RR-BLUP with EM and 3 random effects

## Values of individuals

Genetic values, phenotypes, estimated breeding values and their
decomposition for each individual.

- [`gv()`](https://gaynorr.github.io/AlphaSimR/reference/gv.md) : Get
  genetic values from a population
- [`pheno()`](https://gaynorr.github.io/AlphaSimR/reference/pheno.md) :
  Get phenotype values from a population
- [`ebv()`](https://gaynorr.github.io/AlphaSimR/reference/ebv.md) : Get
  estimated breeding values from a population
- [`bv()`](https://gaynorr.github.io/AlphaSimR/reference/bv.md) :
  Breeding value
- [`dd()`](https://gaynorr.github.io/AlphaSimR/reference/dd.md) :
  Dominance deviations
- [`aa()`](https://gaynorr.github.io/AlphaSimR/reference/aa.md) :
  Additive-by-additive epistatic deviations
- [`nd()`](https://gaynorr.github.io/AlphaSimR/reference/nd.md) :
  Non-additive deviations
- [`genParam()`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md)
  : Calculate quantitative genetic quantities
- [`mendelianSampling()`](https://gaynorr.github.io/AlphaSimR/reference/mendelianSampling.md)
  : Calculate Mendelian sampling
- [`parentAverage()`](https://gaynorr.github.io/AlphaSimR/reference/parentAverage.md)
  : Calculate parent average

## Population means and variances

- [`meanG()`](https://gaynorr.github.io/AlphaSimR/reference/meanG.md) :
  Mean genetic values

- [`meanP()`](https://gaynorr.github.io/AlphaSimR/reference/meanP.md) :
  Mean phenotype values

- [`meanEBV()`](https://gaynorr.github.io/AlphaSimR/reference/meanEBV.md)
  : Mean estimated breeding values

- [`meanGPop()`](https://gaynorr.github.io/AlphaSimR/reference/meanGPop.md)
  :

  Mean genetic values between `Pops` in a `MultiPop`

- [`meanPPop()`](https://gaynorr.github.io/AlphaSimR/reference/meanPPop.md)
  :

  Mean phenotype values between `Pops` in a `MultiPop`

- [`varG()`](https://gaynorr.github.io/AlphaSimR/reference/varG.md) :

  Total genetic variance within a `Pop`

- [`varP()`](https://gaynorr.github.io/AlphaSimR/reference/varP.md) :

  Phenotypic variance within a `Pop`

- [`varA()`](https://gaynorr.github.io/AlphaSimR/reference/varA.md) :
  Additive genetic variance

- [`varD()`](https://gaynorr.github.io/AlphaSimR/reference/varD.md) :
  Dominance genetic variance

- [`varAA()`](https://gaynorr.github.io/AlphaSimR/reference/varAA.md) :
  Additive-by-additive epistatic genetic variance

- [`varN()`](https://gaynorr.github.io/AlphaSimR/reference/varN.md) :
  Non-additive genetic variance

- [`varEBV()`](https://gaynorr.github.io/AlphaSimR/reference/varEBV.md)
  :

  Variance of estimated breeding values within a `Pop`

- [`varGPop()`](https://gaynorr.github.io/AlphaSimR/reference/varGPop.md)
  : Total genetic variance between populations

- [`varPPop()`](https://gaynorr.github.io/AlphaSimR/reference/varPPop.md)
  : Phenotypic variance between populations

- [`genicVarG()`](https://gaynorr.github.io/AlphaSimR/reference/genicVarG.md)
  : Total genic variance

- [`genicVarA()`](https://gaynorr.github.io/AlphaSimR/reference/genicVarA.md)
  : Additive genic variance

- [`genicVarD()`](https://gaynorr.github.io/AlphaSimR/reference/genicVarD.md)
  : Dominance genic variance

- [`genicVarAA()`](https://gaynorr.github.io/AlphaSimR/reference/genicVarAA.md)
  : Additive-by-additive epistatic genic variance

- [`genicVarN()`](https://gaynorr.github.io/AlphaSimR/reference/genicVarN.md)
  : Non-additive genic variance

- [`popVar()`](https://gaynorr.github.io/AlphaSimR/reference/popVar.md)
  : Population variance

## Genotypes, haplotypes, allele frequencies and maps

- [`pullSegSiteGeno()`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md)
  [`pullQtlGeno()`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md)
  [`pullSnpGeno()`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md)
  [`pullMarkerGeno()`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md)
  : Pull genotypes
- [`pullSegSiteHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
  [`pullQtlHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
  [`pullSnpHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
  [`pullMarkerHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
  [`pullIbdHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
  : Pull haplotypes
- [`pullSegSiteAf()`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)
  [`pullQtlAf()`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)
  [`pullSnpAf()`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)
  [`pullMarkerAf()`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)
  : Pull allele frequencies
- [`setMarkerHaplo()`](https://gaynorr.github.io/AlphaSimR/reference/setMarkerHaplo.md)
  : Set marker haplotypes
- [`getGenMap()`](https://gaynorr.github.io/AlphaSimR/reference/getGenMap.md)
  : Get genetic map
- [`getQtlMap()`](https://gaynorr.github.io/AlphaSimR/reference/getQtlMap.md)
  : Get QTL genetic map
- [`getSnpMap()`](https://gaynorr.github.io/AlphaSimR/reference/getSnpMap.md)
  : Get SNP genetic map

## Pedigree relationships

Relationships and inbreeding calculated from the recorded pedigree.

- [`pedigreeA()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeA.md)
  : Pedigree relationship matrix
- [`pedigreeInbreeding()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeInbreeding.md)
  : Pedigree inbreeding coefficients

## Records and export

- [`getPed()`](https://gaynorr.github.io/AlphaSimR/reference/getPed.md)
  : Get pedigree
- [`writeRecords()`](https://gaynorr.github.io/AlphaSimR/reference/writeRecords.md)
  : Write data records
- [`writePlink()`](https://gaynorr.github.io/AlphaSimR/reference/writePlink.md)
  : Writes a Pop-class as PLINK files

## Population classes

- [`` `[`( ``*`<RawPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  [`c(`*`<RawPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  [`show(`*`<RawPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  [`isRawPop()`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  : Raw Population
- [`` `[`( ``*`<MapPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  [`c(`*`<MapPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  [`isMapPop()`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  : Raw population with genetic map
- [`` `[`( ``*`<NamedMapPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
  [`c(`*`<NamedMapPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
  [`isNamedMapPop()`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)
  : Raw population with genetic map and id
- [`` `[`( ``*`<Pop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  [`c(`*`<Pop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  [`show(`*`<Pop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  [`length(`*`<Pop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  : Population
- [`show(`*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `[`( ``*`<MultiPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `[[`( ``*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `$`( ``*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`names(`*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `[<-`( ``*`<MultiPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `[[<-`( ``*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `$<-`( ``*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`` `names<-`( ``*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`c(`*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`length(`*`<MultiPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  [`isMultiPop()`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  : Multi-Population
- [`` `[`( ``*`<HybridPop>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
  [`c(`*`<HybridPop>`*`)`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
  [`isHybridPop()`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md)
  : Hybrid population

## Trait classes

- [`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md)
  : Loci metadata
- [`TraitA-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitA-class.md)
  : Additive trait
- [`TraitAD-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitAD-class.md)
  : Additive and dominance trait
- [`TraitAE-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitAE-class.md)
  : Additive and epistatic trait
- [`TraitADE-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitADE-class.md)
  : Additive, dominance, and epistatic trait
- [`TraitAG-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitAG-class.md)
  : Additive and GxE trait
- [`TraitADG-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitADG-class.md)
  : Additive, dominance and GxE trait
- [`TraitAEG-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitAEG-class.md)
  : Additive, epistasis and GxE trait
- [`TraitADEG-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitADEG-class.md)
  : Additive, dominance, epistasis, and GxE trait
- [`TraitA2-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitA2-class.md)
  : Sex specific additive trait
- [`TraitA2D-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitA2D-class.md)
  : Sex specific additive and dominance trait

## Deprecated

- [`RRBLUP2()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP2.md)
  : RR-BLUP Model 2
- [`RRBLUP_D2()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D2.md)
  : RR-BLUP with Dominance Model 2
- [`RRBLUP_GCA2()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA2.md)
  : RR-BLUP GCA Model 2
- [`RRBLUP_SCA2()`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA2.md)
  : RR-BLUP SCA Model 2
