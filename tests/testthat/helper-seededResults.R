# Scenarios for test-seededResults.R. Each one sets a seed, runs a short
# simulation with its own SimParam, and returns a named list of compact
# observations: exact checksums of genotypes and records of identifiers,
# and a few real-valued summaries. The expected values are stored in
# test-seededResults.R. When a change moves seeded results on purpose,
# regenerate them by running, from the package root with the package
# loaded,
#   testthat::source_test_helpers("tests/testthat", env = globalenv())
#   dput(lapply(seededScenarios, function(f) f()),
#        control = c("keepNA", "keepInteger", "niceNames", "digits17"))
# and copy the result over the stored values.
#
# MaCS founders are not used: the coalescent compares continuous values so
# often that a last-bit difference in a math library between platforms
# could change its output. quickHaplo draws from R's generator, and
# crossing draws from dqrng with distributions compiled from source, which
# are the same on every platform. simFounders also compares continuous
# values, but each comparison is between random numbers that are almost
# never within the last bits of each other, and its scenario is small.

# An order-sensitive checksum of an integer matrix. Every term is an
# integer below 2^53, so the sum is exact whatever the platform.
seededChecksum = function(X) {
  X = as.vector(as.matrix(X))
  sum(as.numeric(X) * seq_along(X))
}

seededScenarios = list(

  # Founders, trait effects, sexes and phenotypes
  founders = function() {
    set.seed(9101)
    founderPop = quickHaplo(nInd = 20, nChr = 2, segSites = 50)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$setSexes("yes_rand")
    SP$addTrait(10)
    SP$addTrait(10, meanDD = 0.2, varDD = 0.1)
    SP$addTrait(10, meanDD = 0.2, relAA = 0.5)
    SP$addTrait(10, varGxE = 0.5, varEnv = 0.2)
    SP$addSnpChip(10)
    SP$setVarE(h2 = c(0.5, 0.5, 0.5, 0.5))
    pop = newPop(founderPop, simParam = SP)
    list(haplo = seededChecksum(pullSegSiteHaplo(founderPop)),
         qtl = vapply(1:4, function(t)
           seededChecksum(pullQtlGeno(pop, trait = t, simParam = SP)), numeric(1)),
         snp = seededChecksum(pullSnpGeno(pop, simParam = SP)),
         sex = paste(pop@sex, collapse = ""),
         addEff = vapply(SP$traits, function(tr) sum(tr@addEff), numeric(1)),
         # The founders' genetic values sum to zero by construction, so a
         # few individuals' values are kept instead of the sum
         gv = as.vector(gv(pop)[1:3, ]),
         pheno = unname(colSums(pheno(pop))))
  },

  # Crossing, selection, doubled haploids, selfing and attrition
  crossing = function() {
    set.seed(9102)
    founderPop = quickHaplo(nInd = 20, nChr = 2, segSites = 50)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$setSexes("yes_sys")
    SP$addTrait(20, meanDD = 0.2)
    SP$setVarE(h2 = 0.4)
    pop = newPop(founderPop, simParam = SP)
    cross = randCross(pop, nCrosses = 30, nProgeny = 2, simParam = SP)
    selected = selectCross(cross, nFemale = 10, nMale = 5, nCrosses = 20,
                           simParam = SP)
    SP2 = SimParam$new(founderPop)
    SP2$nThreads = 1L
    SP2$addTrait(20)
    SP2$setVarE(h2 = 0.4)
    pop2 = newPop(founderPop, simParam = SP2)
    dh = makeDH(pop2[1:5], nDH = 2, simParam = SP2)
    selfed = self(pop2[1:5], nProgeny = 2, simParam = SP2)
    reps = setPheno(selfed, reps = 3, simParam = SP2)
    kept = attrition(dh, p = 0.3)
    selfedGen = self(pop2[1:5], nProgeny = 2, simParam = SP2, nGen = 4)
    list(cross = seededChecksum(pullSegSiteHaplo(cross, simParam = SP)),
         crossParents = paste(cross@mother, cross@father, collapse = ","),
         selected = seededChecksum(pullSegSiteHaplo(selected, simParam = SP)),
         selectedParents = paste(selected@mother, selected@father, collapse = ","),
         dh = seededChecksum(pullSegSiteHaplo(dh, simParam = SP2)),
         selfed = seededChecksum(pullSegSiteHaplo(selfed, simParam = SP2)),
         selfedGen = seededChecksum(pullSegSiteHaplo(selfedGen, simParam = SP2)),
         kept = paste(kept@id, collapse = ","),
         pheno = sum(pheno(reps)))
  },

  # Pedigrees dropped through a map population and through a population
  pedigree = function() {
    set.seed(9103)
    founderPop = quickHaplo(nInd = 6, nChr = 2, segSites = 40)
    id = as.character(1:12)
    mother = c(NA, NA, NA, NA, "1", "3", "5", "5", "7", "7", "9", "9")
    father = c(NA, NA, NA, NA, "2", "4", "6", "6", "8", "8", "10", "10")
    mapDrop = pedigreeCross(founderPop, id, mother, father)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    pop = newPop(founderPop, simParam = SP)
    popDrop = pedigreeCross(pop, id, mother, father, simParam = SP)
    list(mapDrop = seededChecksum(pullSegSiteHaplo(mapDrop)),
         popDrop = seededChecksum(pullSegSiteHaplo(popDrop, simParam = SP)))
  },

  # Recombination tracking, mutation, and an alternative AD trait, whose
  # effects come from the C++ generator
  tracking = function() {
    set.seed(9104)
    founderPop = quickHaplo(nInd = 10, nChr = 2, segSites = 40)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$setTrackRec(TRUE)
    SP$altAddTraitAD(20, varD = 0.2, inbrDepr = 0.5, silent = TRUE)
    pop = randCross(newPop(founderPop, simParam = SP), nCrosses = 10,
                    simParam = SP)
    pop2 = randCross(pop, nCrosses = 10, simParam = SP)
    mutated = mutate(pop2, mutRate = 0.02, simParam = SP)
    addEff = SP$traits[[1]]@addEff
    domDeg = SP$traits[[1]]@domEff / abs(addEff)
    list(ibd = seededChecksum(pullIbdHaplo(pop2, simParam = SP)),
         mutated = seededChecksum(pullSegSiteHaplo(mutated, simParam = SP)),
         # altAddTraitAD scales the additive effects, and the mean and spread
         # of the dominance degrees, by values optim() finds, and where
         # optim() stops differs between platforms by far more than rounding
         # error. Standardizing both leaves only the sampled deviates.
         addEff = addEff[1:3] / sd(addEff),
         domEff = ((domDeg - mean(domDeg)) / sd(domDeg))[1:3])
  },

  # Autotetraploid meiosis with quadrivalents, and changes of ploidy
  polyploid = function() {
    set.seed(9105)
    founderPop = quickHaplo(nInd = 10, nChr = 2, segSites = 40, ploidy = 4L)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$quadProb = 0.5
    pop = newPop(founderPop, simParam = SP)
    cross = randCross(pop, nCrosses = 10, nProgeny = 2, simParam = SP)
    reduced = reduceGenome(cross[1:5], simParam = SP)
    doubled = doubleGenome(reduced, simParam = SP)
    list(cross = seededChecksum(pullSegSiteHaplo(cross, simParam = SP)),
         reduced = seededChecksum(pullSegSiteHaplo(reduced, simParam = SP)),
         doubled = seededChecksum(pullSegSiteHaplo(doubled, simParam = SP)))
  },

  # A genomic selection model fitted by conjugate gradient, the default,
  # whose REML on every record draws the deviates of its simulated records
  # from the C++ generator. One more draw from R's stream before the fit
  # moves its estimates by several percent. A fit of several traits is left
  # out: its estimates differ by about 1e-6 between BLAS libraries, more than
  # the tolerance of the comparison, while those of one trait agree to about
  # 1e-14.
  prediction = function() {
    set.seed(9106)
    founderPop = quickHaplo(nInd = 300, nChr = 2, segSites = 100)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$addTrait(100, meanDD = 0.2, varDD = 0.2)
    SP$setVarE(h2 = 0.5)
    pop = newPop(founderPop, simParam = SP)
    fit = RRBLUP_D(pop, useQtl = TRUE, simParam = SP)
    list(varComp = c(unlist(fit@Vu), fit@Ve),
         addEff = sum(fit@gv[[1]]@addEff),
         domEff = sum(fit@gv[[1]]@domEff))
  },

  # Traits with imprinting, whose imprinting effects are sampled after the
  # other effects, and genetic values that depend on parental origin
  imprinting = function() {
    set.seed(9107)
    founderPop = quickHaplo(nInd = 20, nChr = 2, segSites = 50)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$addTrait(10, meanID = 0.5, varID = 0.2)
    SP$addTrait(10, meanDD = 0.2, varDD = 0.1, meanID = 0.5, varID = 0.2,
                relAA = 0.5)
    pop = newPop(founderPop, simParam = SP)
    cross = randCross(pop, nCrosses = 10, simParam = SP)
    list(qtl = vapply(1:2, function(t)
           seededChecksum(pullQtlGeno(pop, trait = t, simParam = SP)), numeric(1)),
         impEff = vapply(SP$traits, function(tr) sum(tr@impEff), numeric(1)),
         gv = as.vector(gv(cross)[1:3, ]))
  },

  # Founders from the coalescent: a split, a recombination map, selfing and a
  # history that reaches past the 1,000 generations simulated exactly
  coalescent = function() {
    set.seed(9108)
    model = founderModel(Ne = 100, histNe = c(1000, 5000),
                         histGen = c(50, 2000), bp = c(1e6, 2e6),
                         genLen = c(0.1, 0.2), mutRate = 1e-7, selfing = 2/3,
                         recMap = data.frame(phys = c(0, 0.2, 0.8, 1),
                                             gen = c(0, 0.45, 0.55, 1)))
    capped = simFounders(nInd = 10, segSites = 50, model = model, split = 30,
                         nThreads = 1L)
    model$recMap = NULL
    every = simFounders(nInd = 10, model = model, nThreads = 1L)
    list(capped = seededChecksum(pullSegSiteHaplo(capped)),
         nLoci = every@nLoci,
         every = seededChecksum(pullSegSiteHaplo(every)),
         pos = vapply(capped@genMap, sum, numeric(1), USE.NAMES = FALSE))
  }
)
