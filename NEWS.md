# AlphaSimR 3.0.3.9003

## Changes to results from a seed

* Every simulation that makes crosses, doubled haploids or other progeny gives different results, because the positions of crossovers are sampled with a faster method, as is the first crossover on each arm of a quadrivalent after the first. Their distribution has not changed.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` give different estimates when they estimate the variance components, because their REML simulates records from deviates of -1 or 1 rather than normal deviates, simulates more of them for training populations of fewer than 1,000 individuals (see Genomic selection), and because of a bug fix below.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` give slightly different results when individuals in the training population share a genotype, and for hexaploids and octoploids. So does `RRBLUP_GCA` when hybrids share inbred parents. The differences start at the level of rounding, and estimated variance components stay well within their Monte Carlo error.
* `pedigreeCross` with `nSelf` gives different results when an individual is selfed more than once or individuals are selfed different numbers of times, because it uses the new `nGen` argument of `self`.
* `quickHaplo` gives different founders, because their alleles are sampled with a faster method. Their distribution has not changed.
* Simulations that make crosses, doubled haploids or other progeny give different results on macOS, because the chromosomes of a parent are now put in random order in the same way on every platform. A seed now gives the same genotypes on macOS, Windows and Linux, except that founders from `runMacs` and `runMacs2` can still differ.

## Founder genomes

* New `simFounders` simulates founder haplotypes from a demographic history, as `runMacs` does. It is much faster with many founders, and its recombination can vary along the chromosomes. It has presets for maize, wheat, soybean, rice, barley, oat, rapeseed, cotton, potato, pig, sheep and chicken, along with the generic model of `runMacs`. It is now recommended over `runMacs`, which stays available and unchanged.
* New `founderModel` describes other histories and genomes for `simFounders`, including a history of selfing.
* New `founderPreset` returns a preset with the actual chromosomes of the species, each with its own length and centromere, for use in `simFounders`. Its help page describes the presets and their sources.
* The article on [demographic models](https://gaynorr.github.io/AlphaSimR/articles/DemographicModels.html) now starts with `simFounders`.

## Genotype storage

* New experimental `genoStorage = "founder"` argument of `SimParam$new()`. The `SimParam` then keeps the founders' haplotypes and, for each individual, the founder haplotype segments its chromosomes are made of, and a population holds only a key to each of its individuals, so populations take far less memory. A simulation gives the same results from a seed with either setting. A population stored this way can only be used with the `SimParam` that created it.
* New `SP$pruneGenomes()` frees the stored genotypes of every population except those given to it, and new `densifyPop()` gives a population its own genotypes, so that it can be saved or used on its own.
* Added an article to the package website on [genotype storage](https://gaynorr.github.io/AlphaSimR/articles/GenotypeStorage.html), which explains when to use each setting and how to free memory.

## Adding traits

* New `SP$addTrait` adds traits with any combination of effects. A trait has only additive effects unless the arguments of others are set: `meanDD` or `varDD` for dominance, `relAA` for epistasis, `meanID` or `varID` for imprinting, and `varGxE` for genotype-by-environment effects.
* Deprecated `SP$addTraitA`, `SP$addTraitAD`, `SP$addTraitAE`, `SP$addTraitADE`, `SP$addTraitAG`, `SP$addTraitADG`, `SP$addTraitAEG` and `SP$addTraitADEG`. They still work, with a warning, and give the same results from a seed. `SP$addTraitAD(10, meanDD=0.5)` becomes `SP$addTrait(10, meanDD=0.5)`. The arguments after `var` are in a different order, so give them by name.
* A single `varGxE` applies to every trait, so the functions that add GxE no longer need one value per trait. A `meanDD` or `varDD` with the wrong number of values is an error, where it was recycled across traits before.

## Imprinting

* `SP$addTrait` can add imprinting, in which an allele's effect depends on the parent it came from, to a trait with any other effects. Its GxE effects do not depend on the parent. `SP$importTrait` takes imprinting effects in its new `impEff` argument. Based on work by David López-Carbonell.
* New `splitImp` argument of `genParam`, `dd`, `varD` and `genicVarD` separates imprinting deviations from dominance deviations, which include them by default. New `id`, `varI` and `genicVarI` return the imprinting deviations and their genetic and genic variances. `genParam` also returns `gv_i`, what imprinting effects contribute to genetic values.
* Added an article to the package website on [imprinting](https://gaynorr.github.io/AlphaSimR/articles/Imprinting.html), and a section on imprinting effects to the traits vignette.

## Genomic selection

* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` can fit several traits when some are missing on some individuals, such as a trait measured only at a later stage of testing, with either solver. They use every recorded value when `onMissing` is `"warning"` or `"none"`.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` predict as accurately as `solver="direct"` on small training populations. Their Monte Carlo estimates of the variance components were noisy enough with 100 to 200 individuals to cost up to 0.017 in the correlation of predictions with true genetic values, and occasionally far more in a single fit. They now use more Monte Carlo samples below 1,000 individuals, up to 50 at 100 or fewer, and samples that vary less, which takes little extra time at those sizes.
* `solveMKM` fits multiple trait models, and `solveMKM`, `solveMVM`, `solveRRBLUPMK` and `solveRRBLUPMV` accept missing values in a multiple trait response.
* `solveRRBLUPMK` takes `Vu` and `Ve` to hold the variance components of one trait fixed rather than estimating them.
* Deprecated `solveRRBLUP_EM`, `solveRRBLUP_EM2` and `solveRRBLUP_EM3`. Use `solveRRBLUP` or `solveRRBLUPMK`, which estimate the variance components far faster, or `solveRRBLUPMK` with `Vu` and `Ve` in place of `useEM = FALSE`.
* The `useEM` argument of `RRBLUPMemUse` is now `estVarComp`, the name the models use. The old name still works, with a deprecation warning.
* New `nRecords` argument of `RRBLUPMemUse` estimates the memory of a fit with missing records.
* Calling `fastRRBLUP`, which was removed in 3.0.1, gives an error naming its replacement, `RRBLUP(..., solver="cg")`, rather than saying the function does not exist.

## Selection and crossing

* New `gca` calculates the true general combining ability of individuals for crosses to a given population of mates, from the trait's effects and without making crosses. By default each individual is a parent of its own sex, and hermaphrodites are used equally as mothers and fathers; other roles evaluate every individual as a mother, as a father or as the average of the two. Selfing can be included or left out. It accounts for dominance, imprinting, and epistasis with linkage, and can return the expected means of progeny instead. In polyploids simulated with quadrivalents it also accounts for double reduction and for how quadrivalents change the inheritance of linked loci. New `sca` calculates the true specific combining ability of each cross between a set of females and a set of males, using the same approach as `gca`. With `center = FALSE` it instead returns the expected genetic value of the progeny of each cross, including crosses not yet made. `calcGCA` still estimates combining ability from crosses that were made.
* `selectInd`, `selectFam`, `selectWithinFam`, and so `selectCross` and `selectOP`, check for missing values only among the individuals left after the `sex` and `candidates` filters, so an individual those filters exclude, such as a male on a trait recorded only on females, no longer needs a value.
* New `onMissing` argument of `selectInd`, `selectFam`, `selectWithinFam`, `selectOP`, `selectCross`, `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA`, `RRBLUP_SCA`, `pedBLUP` and `writePlink` says what to do with individuals that have no value for the trait. The default, `"error"`, stops as before, because a missing value usually means phenotypes were never set. `"warning"` and `"none"` leave those individuals out, with or without a warning, for simulations with a sex-limited trait or a cohort that has not been phenotyped yet. Selection then ranks only individuals with a value and counts the rest toward `onShortfall`, the models fit only the individuals with a record and `setEBV` still predicts the others, and `writePlink` writes the missing phenotype code -9.
* New `SP$onShortfall` and `SP$onMissing` set the defaults of the `onShortfall` and `onMissing` arguments for a whole simulation, as `SP$nThreads` does for `nThreads`. A value given in a call still takes precedence.
* New `nGen` argument of `self` simulates several generations of selfing by single seed descent in one call, which is faster than one call per generation. The generations in between are still added to the pedigree and recombination history when those are tracked.
* `writePlink` stops when a recorded phenotype would be written as -9, which PLINK reads as missing.
* `pedigreeCross` with `matchID=FALSE` warns when `"0"` is used as a parent, is not in `id` and is added as an individual, which makes the individuals using it related through one shared founder. Many pedigree files write an unknown parent as 0, which needs `unknownParent = "0"`.

## Performance

* Tracking recombination adds much less time to making progeny.
* Making individuals no longer slows down as a simulation grows when the pedigree or recombination is tracked.
* Meiosis is much faster, and so is making progeny. The gain is greatest with few loci per chromosome.
* `writePlink` is about a hundred times faster.
* Meiosis with quadrivalents is about five times faster.
* `runMacs` and `runMacs2` take about 15 percent less time, with the same results.
* `quickHaplo` is about twenty times faster with many sites.
* Making a few individuals, as code that loops over families does, takes about 40 percent less time, and combining small populations about half as long.
* Taking individuals from a population, as in `pop[1:10]`, is much faster with many loci, and so is selection.
* Genetic values of diploids are calculated up to about twice as fast for traits without epistasis. The gain is greatest with many QTL.
* `selectWithinFam` is much faster when there are many families, and `selectOP` when many plants are selected from a large population.
* `randCross`, `randCross2` and `selectCross` are faster when a few males are used in very many balanced crosses.
* `calcGCA` is much faster when the crosses are unbalanced, with the same results.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` are faster and use less memory when individuals in the training population share a genotype, as when a line is recorded in several trials or environments: most of their work grows with the number of distinct genotypes rather than of records. With every genotype recorded four times they take about half as long. They also start faster on large training populations.
* `RRBLUP_GCA` with `solver="cg"` is faster when many hybrids share inbred parents, as in a testcross. With 5,000 lines from each of two pools crossed to 3 testers it takes about 40 percent less time.
* `RRBLUP` with `solver="cg"` takes 3 to 5 percent less time on training populations of 20,000 or more records, with the same results.
* `solveUVM`, `solveMVM` and `solveMKM` are up to about 2.5 times faster with a singular `K`, such as a genomic relationship matrix with more individuals than markers.

## Other changes

* Removed `SP$allowEmptyPop`, which had no effect.
* All traits are now of one class, `Trait`, which replaces `TraitA`, `TraitAD`, `TraitADG` and the other classes named after a trait's effects. The slots of effects a trait does not have are empty, so `length(trait@domEff) > 0` tells whether a trait has dominance. Code that builds a trait with `new("TraitAD", ...)` needs `new("Trait", ...)` instead, with the same slots, and code that looks at the class of a trait needs to look at its slots.
* `getPed` returns each individual's internal ID and its parents' internal IDs, as columns `iid`, `motherIid` and `fatherIid`, after the names in `id`, `mother` and `father`. With `nGen` greater than 1, the individuals in `pop` are named as they are in `pop`, and their ancestors, whose names are not known, have `NA` names and are identified by internal ID. Before, every individual was given the name it was created with, which differs from its name in `pop` after `pedigreeCross` or after renaming.
* Functions that work on the individuals of one population, such as `genParam`, `randCross`, `RRBLUP` and the `pull*` functions, stop with an error saying that a `MultiPop` or a `HybridPop` is not accepted, rather than an error about a missing slot.
* Changing a setting of `SP` that must be set before individuals are made, such as `SP$setSexes`, now explains that `force=TRUE` makes the change anyway.
* The help of `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA`, and the genomic selection vignette, no longer say that solver "direct" is the more accurate on a few thousand records or fewer, which further testing did not bear out, and describe when each solver is the faster.
* The help of `calcGCA` describes what it returns, that of `mergePops` recommends one call over adding populations one at a time, and the parallelization vignette shows how to run replicates in parallel.
* The parallelization vignette notes that on processors with hyperthreading a number of threads between the physical and logical cores can be fastest, and that a multithreaded BLAS has its own thread setting. The genomic selection vignette points to it.
* When the REML of `RRBLUP_D`, `RRBLUP_GCA`, `RRBLUP_SCA`, `solveRRBLUPMK` or `solveMKM` cannot evaluate its likelihood at the starting values, or at supplied `Vu` and `Ve`, the error now names the step that failed, such as the factorization of V on the record side, and gives the smallest eigenvalue of Ve.

## Bug fixes

* `pullSegSiteGeno`, `pullSegSiteHaplo` and other functions that access all segregating sites work when a chromosome has no sites.
* `genParam` returns zero in `alpha` and `alpha_HW` at loci where every individual has the same genotype. For traits with epistasis it sometimes gave an arbitrary value there. Breeding values, deviations and variances are not affected.
* `setEBV` with `value="female"` or `value="male"` and a `targetPop` gives the correct values for solutions of `RRBLUP_GCA` and `RRBLUP_SCA`. The additive effects were halved, so `RRBLUP_GCA` values had half the spread they should have, without a change in ranking, and the dominance in `RRBLUP_SCA` values had twice the weight it should have, which could change the ranking.
* `RRBLUP_SCA` gives each parent its own additive effects in the predictions `setEBV` returns for `value="female"` and `value="male"`. The additive effects of the two parents were averaged, which could change the ranking of parents considerably. Predicted genetic values and variance components are not affected.
* `setEBV` with a `targetPop` gives the correct values for polyploids, which used the formula for diploids. With `value="bv"` it uses the target's observed genotype frequencies, as `genParam` and `RRBLUP_D` do, rather than Hardy-Weinberg frequencies, so supplying the training population as `targetPop` gives the same breeding values as leaving it out. With `value="female"` or `value="male"` it gives the general combining abilities that `gca` gives with `targetPop` as the mates. When `pop` and `targetPop` differ in ploidy, the values are centered on an individual of `pop`'s ploidy with Hardy-Weinberg genotype frequencies at the target's allele frequencies.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` warn more reliably that rounding limits the accuracy of a fit. The warning could be missed when the error variance was many orders of magnitude below the genetic variance.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` fitted to several traits with `solver="cg"` no longer stop short of the REML estimates when the error covariance is estimated as close to singular, as it can be for a trait with few records.
* `selectWithinFam` with `returnPop=FALSE` always returns a plain vector of indices. It returned a matrix when every family gave the same number of individuals, if more than one, and otherwise a vector named by family.
* The deprecated `solveRRBLUP_EM`, `solveRRBLUP_EM2` and `solveRRBLUP_EM3` stop with an error when given missing values, instead of returning `NaN`.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` fitted to several traits no longer refuse a valid earlier fit as `varComp` when the traits are recorded on very different scales, or when the fit's error correlations are close to one, and solver `"cg"` with `estVarComp=FALSE` no longer loses accuracy for traits on extremely different scales.
* `getPed` with `nGen` greater than 1 no longer drops an ancestor, reporting it as "0" with a warning about object lengths, when a generation of the search reaches both founders and individuals with known parents.
* `SP$resetPed()` no longer fails when the pedigree is not tracked, and a `lastId` given as an ordinary number, such as `SP$resetPed(100)`, no longer breaks the next population made. A `lastId` greater than the current one, or one that is not a whole number of zero or more, is now refused with an error.
* `runMacs` and `runMacs2` stop with a clear error for invalid inputs, several of which made MaCS hang or crash R, such as one inbred individual (`nInd = 1` with `inbred = TRUE`), no individuals, a negative `split`, or a negative population size. `runMacs2` also refuses a `genLen` of more than one value, because only the first was used to simulate recombination.
* `c()` and `mergePops` stop with an error when a trait has GxE effects in some populations but not in others, as happens with populations from different simulations. Before, the result had a `gxe` slot shorter than the population. `c()` of `HybridPop`s does the same, and also stops when the populations have different numbers of traits. The validity checks of `Pop` and `HybridPop` now catch a `gxe` slot of the wrong length.
* `setPheno` with `traits` no longer applies `SP$finalizePheno` a second time to the phenotypes of the traits it does not set, and with a `MultiPop` it now passes `...` on to `SP$finalizePheno`.
* `setPheno` stops with an error for a population made with different traits from those the `SimParam` now has, such as one made before `SP$removeTrait`, instead of giving it another trait's error variance.
* `setPheno` accepts `h2 = 1` or a zero error variance together with `corE`, giving that trait no error.
* A single `mean` or `var` in `SP$rescaleTraits` serves every trait.
* `calcGCA` estimates each trait from its own records, so a missing value in one trait no longer changes the GCA and SCA of the others.
* `setPhenoGCA` and `setPhenoProgTest` keep candidates whose progeny have missing phenotypes and keep the trait names of the phenotypes.
* `hybridCross` with `returnHybridPop = TRUE` warns when a parent is not fully inbred at the QTL, because the hybrids' genetic values are then wrong.
* `newMapPop` stops with an error for haplotypes with values other than 0 and 1, which it turned into 0 or 1 without one.
* `cChr` renames chromosomes and loci when their names would be repeated, as they were when combining populations from `quickHaplo`.
* Recombination settings out of range, such as `SP$v = -1`, give an error at the next cross, and a negative `nCrosses` in `randCross` or `randCross2` gives an error instead of making the call run forever.
* `SP$addTraitA` and the other trait functions refuse negative variances, and `SP$setVarE` and `setPheno` refuse heritabilities that are not greater than zero and at most one and negative error variances, instead of producing `NaN` or infinite values.
* `selectOP` explains that one plant cannot be outcrossed when only one is selected, or the population has only one, instead of failing with an unclear error.
* `selectOP` stops with an error in a simulation with sexes, which it ignored.
* Taking individuals from a population by ID, as in `pop[c("1", "2")]`, and giving `candidates` by ID to the selection functions, select every individual with a requested ID when IDs are repeated, rather than only the first.
* `pedigreeCross` gives an unknown parent as `"0"`, as `newPop` does, rather than `NA`.
* `pedBLUP` no longer warns when given `Vu` and `Ve` taken from the slots of an earlier fit.
* The `chr` argument of the `pull*` functions accepts chromosome names, as `getGenMap` gives them.
* `mergeMultiPops` of named `MultiPop`s no longer names the ids and other slots of the merged population, and neither does `mergePops` of a named list.
* The deprecated `solveRRBLUP_EM2` and `solveRRBLUP_EM3` explain that the marker matrices must have the same number of columns.
* `genParam` and the functions that use it, such as `varA` and `bv`, and `varG`, `varP` and `varEBV`, stop with an error saying the population has no individuals when it is empty, rather than an unclear one. `randCross` of an empty population gives its usual error for too few individuals, and `self` returns an empty population, as `makeDH` does.
* `SP$setFounderHap` stops with an error unless recombination is tracked and the founders, and only they, have been created. Called before them, it left the IBD haplotypes of their progeny unreadable.
* The help pages of `self` and `makeDH` say that sexes are ignored rather than that sexes must be off, and that of `parentAverage` explains which parents it uses for selfed and doubled haploid individuals.

# AlphaSimR 3.0.3

## Changes to results from a seed

* `SP$altAddTraitAD` samples different effects, because normal deviates are drawn in a way that does not depend on the installed version of dqrng. Their distribution has not changed.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` give different estimates when they estimate the variance components, because of the same change to normal deviates.
* Simulations that make progeny give different results when `SP$p` is greater than zero or `SP$v` is one or less, because exponential deviates are affected in the same way. Results with the default recombination settings do not change.
* A simulation with GxE traits that calls `SP$rescaleTraits` without `varEnv` or `varGxE` gives different results, because the GxE effects are now kept rather than rescaled to a GxE variance of 1e-6 (see Bug fixes).

## Bug fixes

* `SP$rescaleTraits` leaves GxE effects as they are unless `varEnv` or `varGxE` is given. Before, a call such as `SP$rescaleTraits(mean = 1)` reduced the GxE variance of the trait to 1e-6.
* `SP$addStructuredSnpChip` reads a `structure` matrix of 0 and 1 correctly. Before, each 1 selected the first SNP, so the chips held duplicates.

## Other changes

* The package is ready for the next release of dqrng, with which earlier versions do not compile.

# AlphaSimR 3.0.2

## Changes to results from a seed

* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` give slightly different estimates of the variance components, and so of the marker effects, when they estimate the components, because the simulated records of each REML iteration are solved to a looser tolerance and its step to one that follows the size of the step. The estimates move by less than 0.05 percent, well within their Monte Carlo error.

## Performance

* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="cg"` estimate the variance components about 20 percent faster.

## Bug fixes

* Fixed help page examples that relied on finding `SP` without passing it as `simParam`, and so failed when run outside the global environment, as on the package website.
* Removed tests that passed negative or missing values to unsigned arguments of the C++ code, which the undefined behavior sanitizer reports.

# AlphaSimR 3.0.1

* Fixed the help pages of the `SimParam` methods, which the development version of R reports for documenting arguments without a usage section.

# AlphaSimR 3.0.0

## Changes to results from a seed

Seeded simulations run with earlier versions will not be reproduced exactly in these cases:

* `runMacs` and `runMacs2` draw random numbers in a different order, and now place each chromosome on absolute positions with its requested genetic length, so every MaCS founder population differs from earlier versions.
* Genetic maps whose first locus is not at position 0 now give different crossovers, because maps are no longer shifted to start at 0.
* `pedigreeCross` makes each generation's crosses in one call, which changes the order of random numbers.
* `addTrait` functions with `gamma=TRUE` now sample effects at the requested correlation.
* Genetic values, `genParam` output and new traits' effects can differ in the last few digits (around 1e-13), which can change results that depend on exact ties.
* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` now solve the model by conjugate gradient by default (see `solver` below), which gives slightly different estimates from the direct fit and, when it estimates the variance components, draws from the random number stream, so every later random draw of the simulation changes too. `solver="direct"` gives the direct fit, which draws no random numbers.
* `RRBLUP` with `solver="cg"`, which replaces `fastRRBLUP`, estimates the variance components by REML unless they are supplied with `estVarComp=FALSE`. With them held fixed that way, it agrees with `fastRRBLUP` to about one part in a million.
* `editGenomeTopQtl` edits different QTL with `increase=FALSE`, in polyploids, and when the trait has QTL with no effect (see Bug fixes).
* The reimplemented mixed model solvers (see below) give estimates that differ from earlier versions, so `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` can too.

## Breaking changes

* `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA`, `RRBLUP_SCA` and `RRBLUPMemUse` now default to `solver="cg"`, the conjugate gradient fit. Use `solver="direct"` for the direct fit of earlier versions.
* Removed `fastRRBLUP`. Use `RRBLUP(..., solver="cg")` in its place, which is faster and holds `Vu` and `Ve` fixed, as `fastRRBLUP` did, when given them with `estVarComp=FALSE`. Otherwise it estimates them by REML on every record, where `fastRRBLUP` took them from the simulation's settings.
* Deprecated `RRBLUP2`, `RRBLUP_D2`, `RRBLUP_GCA2` and `RRBLUP_SCA2`. Their unnumbered counterparts now accept `Vu` and `Ve`, or an earlier fit as `varComp`, so `RRBLUP_D2(pop, Va=a, Vd=d, Ve=e, useEM=FALSE)` becomes `RRBLUP_D(pop, Vu=c(a, d), Ve=e, estVarComp=FALSE, solver="direct")`.
* `RRBLUP_SCA` and `RRBLUP_SCA2` give an error for a population that is not diploid.
* The default `maxIter` of `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA` with `solver="direct"` is now 100 REML iterations, up from 40.
* `SP` is now looked for only in the global environment, and a missing or invalid `simParam` gives a clear error.
* `pedigreeCross` no longer treats every parent missing from `id` as unknown. `NA`, and any values given in the new `unknownParent` argument, such as `"0"`, mean an unknown parent. Other missing parents are added as founders; with `matchID=FALSE`, only those named as a parent more than once.
* `pedigreeCross` with `matchID=TRUE` returns only the matched individuals and their descendants.
* `SimParam$importTrait` gives an error for duplicated `markerNames`, which were silently ignored.
* `addTrait` correlation arguments and `corE` must be valid correlation matrices; a covariance matrix is now refused.
* `addSegSite` gives an error for a site past the end of the chromosome unless `extendGenLen=TRUE`.
* Maps with negative, unsorted or non-finite positions are now an error instead of being shifted.
* A `SimParam` with recombination tracking that was saved by an earlier version can no longer track recombination or pull IBD haplotypes.
* The methods `addToRec`, `ibdHaplo`, `updateLastId` and `addToPed` are no longer documented, as they are for internal use.
* AlphaSimR now imports the Matrix package, a recommended package that ships with R.
* AlphaSimR now requires R 4.4.0 or later. Pedigree BLUP needs Matrix 1.6, which current versions of Matrix on CRAN install only on R 4.4.0 or later.

## Pedigree analysis

* Added `pedigreeA` and `pedigreeInbreeding`, which calculate the numerator relationship matrix and inbreeding coefficients from the pedigree recorded with `setTrackPed`, for any even ploidy level.
* Added `pedBLUP`, which fits a single trait pedigree BLUP (animal) model with REML, or with `Vu` and `Ve`, or an earlier fit as `varComp`, held fixed by `estVarComp=FALSE`, as in the `RRBLUP` models. Its result, a new `PedSol` class, is used with `setEBV`, including for individuals created after the fit.
* Added `usePed` to `selectCross` and the new `selectOC`, which measures expected fixation with the pedigree relationship matrix in place of genotypes.
* Added `nGen` to `getPed`, which returns the pedigree for more than one generation.

## Genomic selection

* Added `solver` to `RRBLUP`, `RRBLUP_D`, `RRBLUP_GCA` and `RRBLUP_SCA`. `solver="cg"`, the default, solves the model by conjugate gradient on the genotypes, with much less memory and, on all but small training populations or few markers, in less time. `solver="direct"` fits it directly, with the exact REML estimates. With `solver="cg"`, the variance components of one trait or several are estimated by REML on every record with Monte Carlo traces, repeatable from a seed whatever the number of threads. To estimate them on a subset of the records instead, fit the model to the subset and pass that fit to a fit on every record as `varComp`, with `estVarComp=FALSE`.
* Added multiple trait models to `RRBLUP` with `solver="cg"` and to `RRBLUP_D`, `RRBLUP_GCA`, `RRBLUP_SCA` and `solveRRBLUPMK`.
* Added `varComp` and `estVarComp` to the `RRBLUP` models. An earlier fit passed as `varComp`, or supplied `Vu` and `Ve`, is where REML starts, which saves iterations when a model is refitted to a population much like the last, as in the next cycle of a breeding program. With `estVarComp=FALSE` they are held fixed instead, and only the marker effects are solved for. Fits now record their model in a new `model` slot of `RRsol`.
* `RRBLUPMemUse` takes `solver` and `nTraits`, and estimates the memory of the reimplemented solvers.
* Reimplemented the mixed model solvers `solveUVM`, `solveRRBLUP`, `solveMVM`, `solveRRBLUPMV`, `solveMKM` and `solveRRBLUPMK` from published methods, replacing code derived from packages with licenses incompatible with AlphaSimR's. Arguments and return values are unchanged, except that `LL` is now the restricted log-likelihood documented on each help page. The solvers drop linearly dependent columns of `X`, reject non-finite inputs, and are faster, in some cases by an order of magnitude or more.
* Added `onlyValues` to `setEBV`, which returns the estimates without changing the population.

## Selection and crossing

* Added `selectOC`, and `restrInbr` to `selectCross`, for selection with a restriction on the expected increase in fixation.
* Added `onShortfall` to the selection functions, to warn, stop or stay silent when fewer candidates are available than requested.
* The selection functions give a clear error when asked to select from an empty population. Asking an empty population for no individuals still returns an empty result.
* Added vector support for `nProgeny` in `self`, `randCross`, `randCross2`, `makeCross` and `makeCross2`.
* `makeDH`, `self`, `randCross` and `randCross2` return an empty population when asked for no DH lines, progeny or crosses, where they gave an error. `makeCross` and `makeCross2` with `nProgeny=0` make no progeny, where they made one per cross.
* `pedigreeCross` adds a founder row for any individual named as a parent without a row of its own, and its default `maxCycle` is now the number of individuals in the pedigree.
* `pedigreeCross` and `hybridCross` accept `MapPop` or `NamedMapPop` objects to make founders before a simulation is set up.
* `hybridCross` accepts a `crossPlan` of IDs when `returnHybridPop=TRUE`.

## Genome and traits

* Chromosomes now have a genetic length that can extend past the last locus, stored in a new `genLen` slot of `MapPop` and read with `SimParam$genLen`, `$femaleGenLen` and `$maleGenLen`.
* Genetic maps now use absolute positions measured from the start of the chromosome.
* Added additive-by-additive epistasis to `SimParam$importTrait` through `epiPairs` and `epiEff`.
* Added `mutRate` to `runMacs`, and `predictSegSitesMoments` for theoretical predictions of the number of segregating sites.
* Added `asPoisson` and `asLogNormal`.
* Added `SimParam$finalizePheno`, a user-defined function applied to new phenotypes.
* Trait names can be used to choose traits in `setPheno`, `editGenomeTopQtl`, `SimParam$removeTrait` and `SimParam$switchTrait`.
* Added covariances between traits to the genic, Hardy-Weinberg and linkage disequilibrium parts of `genParam`, and the total non-additive deviations `nd`, `varN` and `gv_n`.
* Added `mu_LE` to `genParam`, the mean genetic value with each locus's observed genotype frequencies but no linkage disequilibrium. With `mu_HW`, it splits the mean into the change from departures from Hardy-Weinberg genotype frequencies, `mu_LE - mu_HW`, and the change from linkage disequilibrium between epistatic loci, `mu - mu_LE`.
* `addTrait` functions with `gamma=TRUE` now give the requested correlation, or warn and use the attainable limit.
* Changed `mutate` into an S4 generic, so attaching AlphaSimR no longer masks `dplyr::mutate` for non-population arguments.

## MultiPop

* Added `[[`, `[`, `$` and `names` accessors and replacement methods, and a `show()` method.
* Added `mergeMultiPops`, `flattenMultiPop`, `unnameMultiPop`, `newEmptyMultiPop`, `splitPop`, `selectPop` and `nPop`.
* Added `calcPopSummary`, which summarizes the populations of a nested MultiPop and aggregates the summaries up its hierarchy, and `selectMultiPop`, which selects MultiPops by those aggregated summaries.
* `mergePops`, `meanG`, `meanP`, `meanEBV`, `varG`, `varP`, `varEBV`, `gv`, `pheno` and `ebv` accept MultiPop objects. Added `meanGPop`, `meanPPop`, `varGPop` and `varPPop` for values between populations.
* The `pull*Geno` and `pull*Haplo` functions, including `pullIbdHaplo`, accept MultiPop objects, with `simplify` and `level` arguments to combine the results. Their help is now on two pages, `?pullGeno` and `?pullHaplo`.
* Added `pullSegSiteAf`, `pullQtlAf`, `pullSnpAf` and `pullMarkerAf`, which return allele frequencies for a population or each population of a MultiPop, optionally from a random sample of individuals.
* `newPop` can create an empty population with a given ploidy.

## Threads and reproducibility

* Simulations, including `runMacs` and `runMacs2`, can now be reproduced with `set.seed()` regardless of the number of threads.
* Added `nThreads` arguments to the functions that use OpenMP. `SimParam$nThreads` now validates assignments, and `NULL` resets it to `getNumThreads()`.
* AlphaSimR reports OpenMP support and the default thread count when attached in interactive sessions; `suppressPackageStartupMessages()` silences this.

## Performance

* Faster crossing, genetic values, `genParam` and the functions built on it, often several times faster with many QTL.
* Faster `c()` and `mergePops`, and lower memory use when reading genotypes.
* `pullIbdHaplo` is much faster on large pedigrees, and recombination tracking uses about a sixteenth of the memory.
* MaCS samples the requested segregating sites while simulating, which makes `runMacs` faster and use less memory.

## Bug fixes

* Fixed `RRBLUP` failing when `traits` is a function returning a plain vector.
* Fixed multivariate `RRBLUP` and `solveMVM` failing with a rank deficient relationship matrix.
* Fixed `calcGCA` for crosses to a single tester with more than one record per cross.
* Fixed `selectFam` and `selectWithinFam` pooling every individual with an unknown parent into one family, and `selectWithinFam` ignoring `famType` for a MultiPop.
* Fixed `setMarkerHaplo` changing the genotypes of the population it was given.
* Fixed `mergePops` failing on a named list of populations whose `misc` slot holds a `Pop`.
* Fixed recombination tracking for quadrivalents in polyploids, which broke `pullIbdHaplo`.
* Fixed `SimParam$setRecombRatio` leaving the male centromeres empty and moving centromeres relative to their maps on repeated calls.
* Fixed `reduceGenome` always using the female centromeres.
* Fixed `SimParam$genMap` dropping chromosome names when sex-specific maps are in use.
* Fixed epistatic genic variances, which were wrong for unequal effects or allele frequencies, and the HWE substitution effect of a fixed locus in an epistatic pair.
* Fixed `getGvE` with multiple traits.
* Fixed `editGenomeTopQtl` with `increase=FALSE`, which skipped the QTL it should have edited and so often left genetic values unchanged, and for polyploids, where QTL with a dosage of 2 or more could not be edited toward the increasing allele. QTL with no effect are no longer edited.
* Fixed several cases where invalid input could read or write memory outside a population's genotypes, including bad `haplo` values in the `pull*Haplo` functions and out-of-range indices in `self`, `hybridCross` and `runMacs`. These now give an error.
* Epistatic trait validity checks now reject malformed locus pairs.
* MaCS messages are now passed to R safely, once, and a MaCS failure reports what MaCS said.
* Input checks across the package now say which argument is wrong and what is expected.
* `parentAverage` and `mendelianSampling` with `use="bv"` are disabled because of a bug.

## Documentation

* Split the `SimParam` help page into one page per method, such as `?"SimParam$addTraitA"`.
* Reorganized the help pages of the `RRBLUP` models around the model each fits.
* Added vignettes on genomic selection and parallelization. The genome article is now a vignette.
* Added articles to the package website, <https://gaynorr.github.io/AlphaSimR/articles/>, on selection, pedigree BLUP, optimal contribution selection, custom traits and trait distributions, quantitative genetics, combining ability, demographic models, gene drop simulations, importing data, simulating a plant breeding program, simulating fungal breeding, working with structured populations using MultiPop, and storing data in `misc` and `miscPop`, and revised the genetic recombination article.
* Corrected `citation("AlphaSimR")`, which split the authors' names into separate authors and gave the wrong page number for the AlphaSimR paper.
* Added references to the literature behind the claims in the vignettes and articles.
* The `genParam` help page now states the reference population its breeding values and deviations are defined in, and when they differ from a least squares fit to the population itself: with dominance, linkage disequilibrium and inbreeding together, and with linkage disequilibrium within an epistatic pair.

# AlphaSimR 2.1.0

* Changed R6 and methods from Depends to Imports to match current best practices for R packages

* Change order of call to `finalizePop` in `.newPop` to allow access to recombination tracking data

* Added `parentAverage` and `mendelianSampling` functions

* Fixed bug in `c` for RawPop, MapPop, and NamedMapPop

* Changed `popVar` to an R wrapper to automate casting of vectors to matrices

* Warn when misc lists don't match in length or names in `c(pop, pop2)`

* Corrected bibliography entry month from sept to sep

# AlphaSimR 2.0.0

* Added names to `SP$recHist`

* Added `asCategorical` to convert a normal (Gaussian) trait to an ordered categorical (threshold) trait

* Improved computational performance of simulations with multiple traits

* Added support for data.frames in SimParam genetic map switching functions

* Changed finalizePop function call in `.newPop` to pass simParam as an argument

* Updated version numbering to follow tidyverse format with a major version indicating backward compatibility has been broken

# AlphaSimR 1.6.1

* Fixed bug in `mergePops` and `[` (subset) methods - they were failing for populations that had a misc slot with a matrix - we now check if a misc slot element is a matrix and rbind them for `mergePops` and subset rows for `[` (assuming the first dimension represents individuals)

# AlphaSimR 1.6.0

* Exported `meanEBV` and added `varEBV` to complement `meanP`/`varP` and `meanG`/`varG`

* Changed all parameters of the CATTLE demographic model to exactly match Macleod et al. (2013) - specifically reducing the mutation rate from 2.5e-8 (from human literature) to 1.2e-8 (used in Macleod et al., 2013) and recombination rate from 1e-8 (generic) to 9.26e-9 (used in Macleod et al., 2013). These changes will reduce number of segregating sites to ~240K per chromosome for 100 samples and will run faster.

* changed misc slot in Pop class from a list organized as ind x nodes to a list organized as nodes x ind (this simplified code and increased speed)

* Removed `setMisc` and `getMisc` because the new misc slot structure makes it easy to set and get misc components with base R code

* Added `length` method for Pop class that returns number of individuals (like `nInd`)

* Added `length` method for MultiPop class that returns number of populations

* Fixed bug in quadrivalent pairing resulting in distribution of double reductions not respecting the centromere

# AlphaSimR 1.5.3

* Fixed bug in `SimParam$restrSegSites` with excluding sites at end of chromosome

# AlphaSimR 1.5.2

* Fix SimParam examples for CRAN

# AlphaSimR 1.5.1

* Deleted bad example code for `setMisc`

* Changed examples to use a single thread for CRAN testing this change is not shown in the documentation

# AlphaSimR 1.5.0

* Renamed `MegaPop` to `MultiPop`

* Fixed bug in `writePlink` to correctly export map positions in cM

* Fixed bug in `writeRecords` due to removed reps slot in pops

* Added `altAddTraitAD` for specifying traits with dominance effects using dominance variance and inbreeding depression

* Add miscPop slot to class `Pop`

# AlphaSimR 1.4.2

* Updated MaCS citation to https site

# AlphaSimR 1.4.1

* Changed citation to use `bibentry` instead of `citEntry`

# AlphaSimR 1.4.0

* Fixed a bug in IBD tracking

* Add `setFounderHap` to SimParam for applying custom haplotypes to founders

* Added `addSnpChipByName` to SimParam for defining SNP chips by marker names

# AlphaSimR 1.3.4

* Changed C++ using `sprintf` to use `snprintf`

# AlphaSimR 1.3.3

* Fixed bug in calculation of genic variance

* Fixed `importHaplo` not passing ploidy to `newMapPop`

* Fixed bug with correlated error variances

# AlphaSimR 1.3.2

* Fixed column name bug with multiple traits in `setEBV`

* Fixed CTD caused by `runMacs` when too many segSites are requested

* Fixed missing names in GV when using `resetPop`

* Fixed bug in `importTrait`

* `popVar` now deals with matrices having 1 row

# AlphaSimR 1.3.1

* Updated link to Gaynor, 2017

# AlphaSimR 1.3.0

* Added ability to exclude loci by name in `SimParam$restrSegSites`

* `pullMarkerGeno` and `pullMarkerHaplo` now work with a MapPop class

* Added `setMarkerHaplo` to manually change genotypes in a Pop or MapPop

* Added `addSegSite` for manually adding segregating sites to a MapPop class

* `simParam$setCorE` has been deprecated in favor of a corE argument in `simParam$setVarE`

* `setPheno` now takes corE as an argument

* `setPheno` now allows the user to set phenotypes for a subset of traits

* Add `newEmptyPop` to create populations with zero individuals

* Removed reps slot from populations and heterogeneous residual variance GS models

* Added h2, H2, and corE to `setPhenoGCA` and `setPhenoProgTest`

* The "EUROPEAN" species history was removed from `runMacs` due to lengthy runtime

# AlphaSimR 1.2.2

* Added `getPed` to quick extract a population's pedigree

* Added `getGenMap` to pull a genetic map in data.frame format

# AlphaSimR 1.2.1

* Fixed bugs relating to `importData` functions

* Fixed `writePlink` errors and no longer requires equal length chromosomes

# AlphaSimR 1.2.0

* Added `importGenMap` to format genetic maps for AlphaSimR

* Added `importInbredGeno` and `importHaplo` to make it easier to create a simulation from external data

* Added `importSnpChip`, `importTrait` to `SimParam` to make it easier to manually define traits

* Added `pullMarkerGeno` and `pullMarkerHaplo` to make it easier to extract genotypes and haplotypes of specific loci without defining a trait or SNP chip

* `reduceGenome`, `mergeGenome` and `doubleGenome` should really now work with pedigree and recombination tracking

# AlphaSimR 1.1.2

* Added missing #ifdef _OPENMP to OCS.cpp

# AlphaSimR 1.1.1

* Removed use of PI variable in C++ code due to it being compiler specific

# AlphaSimR 1.1.0

* Added snpChip argument to `pullIbdHaplo` for backward compatibility

* Exposed internal mixed model solvers

* All selection functions now return a warning when there are not enough individuals

* Fixed error in `pullIbdHaplo` when chr isn't NULL

* Fixed an error with assigning 1 QTL and/or SNP

* Changed geno slot from matrix to list to support future RcppArmadillo changes

* `doubleGenome` and `reduceGenome` now work with IBD tracking

# AlphaSimR 1.0.4

* Fixed errors in implementation of Gamma Sprinkling model

# AlphaSimR 1.0.3

* Fixed formatting error in genetic maps created by runMacs that broke genotype extraction functions

# AlphaSimR 1.0.2

* Added h2 and H2 to `setPhenoGCA`

* `pullGeno` and `pullHaplo` functions now report marker names from the genetic map

# AlphaSimR 1.0.1

* Removed lazyData field in DESCRIPTION

# AlphaSimR 1.0.0

* AlphaSimR manuscript has been published in G3 (citation added)

* Changed to a Gamma Sprinkling model for crossovers, default is still a Gamma model

* Change default interference parameter (v) to 2.6 to be consistent with the Kosambi mapping function (was 1, consistent with the Haldane mapping function)

* New internal id (iid) that allows user to freely change id slot in populations

* `runMacs2` now adjusts Ne for autopolyploids

* Parent populations are now passed to `finalizePop`

* Check added that throws an error when use of discontinued "gender" argument is detected

* Added experimental `MegaPop-class`

# AlphaSimR 0.13.0

* References to gender have been changed to the more appropriate terms sex or sexes

* Added misc slot to populations

* Added `finalizePop` to `SimParam`

* Added physical positions to `getSnpMap` and `getQtlMap`

* You can now use h2 and H2 to specify error variance in `setPheno`

* `SimParam$setVarE` now accepts a matrix for varE

* Fixed a bug in `editGenome` when making multiple edits

* Adding merging of centromere vector in `cChr`

# AlphaSimR 0.12.2

* GxE traits now default to random sampling of p-values

* Fixed a bug in `restrSegSites`

# AlphaSimR 0.12.1

* Fixed a bug in selection of segSites

# AlphaSimR 0.12.0

* Changed output of `genParam` to match Bulmer, 1976

* `nProgeny` added to `makeCross` and `makeCross2`

* All `SimParam` documentation is now in `?SimParam`

* Non-overlapping QTL and SNP is now the default

* New interface for `restrSegSites` in `SimParam`

* Fixed subset by id for populations

* Fixed major bug in `newMapPop`

# AlphaSimR 0.11.1

* Switched to a circular design for the balance option in `randCross` and `randCross2`

* Added `reduceGenome` and `doubleGenome` for changing ploidy levels

* Added minSnpFreq to SimParam_addSnpChip for any reference population

* The `c` function now merges individuals for MapPop objects (was chromosomes before)

* The `cChr` function new merges chromosomes for MapPop objects

* Fixed broken SimParam_addStructuredSnpChip

* Removed broken `pullMultipleSnpGeno` and `pullMultipleSnpHaplo`

* Fixed broken `writePlink`

# AlphaSimR 0.11.0

* Rework of `setEBV` (breaks some scripts)

* Genotype data now stored as bits (was bytes)

* Implemented a gamma model for crossover interference

* Added the mutate function to model random mutations

* Added a vignette explaining the biological model for traits

* GS models now handle polyploids

* Heterogenous error variance is now optional in GS models (default is homogeneous error)

* Improved gene drop functionality of pedigreeCross

* Added keepParents option to makeDH and self (indirectly extends `selectFam` and `selectWithinFam`)

* Added RRBLUP_SCA2

* Set methods for the "show" function when applied to populations

* Fixed a bug returning the first individual when selecting 0

* Fixed error in recombination track when using `makeDH`

* Fixed error causing epistatic effects to mask GxE effects

* Fixed an error with `pullSegSiteGeno` and `pullSegSiteHaplo` with variable number of sites per chromosome

# AlphaSimR 0.10.0

* Added traits with epistasis

* Max number of threads automatically detected

* Added RRBLUP_D2

* Added version tracking to `SimParam`

* Removed `trackHaploPop` (super-ceded by `pullIbdHaplo`)

* Added `fastRRBLUP`

* Fixed faulty double crossover logic

* Fixed broken `writePlink`

* Fixed broken `pullIbdHaplo`

* `mergePops` no longer assumes diploidy

# AlphaSimR 0.9.0

* Added support for autopolyploids

* Added `RRBLUP_GCA2`

* `randCross2` can now "balance" crossing when not using gender

* Fixed recombination tracking bug in `createDH2`

* Removed bug in `setEBV` with append=TRUE

# AlphaSimR 0.8.2

* Fixed ambiguous overloading in optimize.cpp

# AlphaSimR 0.8.1

* `setPheno` (not `setPhenoGCA`) passes the number of reps to populations

* Fixed bug in `editGenomeTopQtl`

* Fixed bug in `RRBLUP_D`

* Fixed bug in `resetPop`

* Fixed bug in SimParam_rescaleTraits

* Removed unimplemented SimParam_restrSnpSites and SimParam_restrQtlSites

* Add error message for no traits in `calcGCA`

# AlphaSimR 0.8.0

* Added GxE traits with zero environmental variance

* Faster trait scaling

* Faster calculation of genetic values

* `dsyevr` now called via arma_fortran

* Added OpenMP support

* Parallelized `cross2`

* Parallelized `runMacs`

* Parallelized calculation of genetic values

* Variance calculations now account for inbreeding

* Fixes for male selection in `selectOP`

# AlphaSimR 0.7.1

* Add fixEff to `setPhenoGCA`

# AlphaSimR 0.7.0

* Added default `runMacs` option to return all segSites

* Added ability to specify separate male and female genetic maps

* `pullGeno` and `pullHaplo` functions can now specify chromosomes

* Added `RRBLUP2` for special GS cases

* Improved speed by replacing Rcpp random number generators

* Changed available MaCS species

* GS functions now use populations directly

* Added `pullIbdHaplo`

* Added `writePlink`

* Fixed population sub-setting checks to prevent invalid selections

* Fixed slow `calcGCA`

* Fixed error in `addTraitAG` preventing multiple traits

* Fixed bug with `mergePops` when merging ebv

* Fixed bug in `setVarE` when using H2 and multiple traits

# AlphaSimR 0.6.1

* `selectFam` now handles half-sib families

* `selectWithinFam` now handles half-sib families

* Removed restriction on varE=NULL in `setPhenoGCA`

# AlphaSimR 0.6.0

* Added NEWS file

* Added `selectOP` to model selection in open pollinating plants

* Added `runMacs2` as a wrapper for `runMacs`

* Fixed error when using H2 in SimParam_setVarE
