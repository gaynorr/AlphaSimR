context("hybrids")

founderPop = newMapPop(list(c(0)),
                       list(matrix(c(1,1,0,0),
                                   nrow=4,ncol=1)))

test_that("hybridCross",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTraitA(nQtlPerChr=1,mean=0,var=1)
  pop = newPop(founderPop,simParam=SP)
  #2x2
  hybrid = hybridCross(pop,pop,simParam=SP)
  expect_equal(hybrid@nInd,4L)
  hybrid = hybridCross(pop,pop,returnHybridPop=TRUE,
                       simParam=SP)
  expect_equal(hybrid@nInd,4L)
  #2x1
  hybrid = hybridCross(pop,pop[1],simParam=SP)
  expect_equal(hybrid@nInd,2L)
  hybrid = hybridCross(pop,pop[1],returnHybridPop=TRUE,
                       simParam=SP)
  expect_equal(hybrid@nInd,2L)
  #1x1
  hybrid = hybridCross(pop[1],pop[1],simParam=SP)
  expect_equal(hybrid@nInd,1L)
  hybrid = hybridCross(pop[1],pop[1],returnHybridPop=TRUE,
                       simParam=SP)
  expect_equal(hybrid@nInd,1L)
})

test_that("calcGCA",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTraitA(nQtlPerChr=1,mean=c(0,0),var=c(1,1))
  SP$setVarE(varE=c(1,1))
  pop = newPop(founderPop,simParam=SP)
  #2x2
  hybrid = hybridCross(pop,pop,returnHybridPop=TRUE,
                       simParam=SP)
  GCA = calcGCA(hybrid)
  expect_equal(nrow(GCA$GCAf),2L)
  expect_equal(nrow(GCA$GCAm),2L)
  expect_equal(nrow(GCA$SCA),4L)
  #2x1
  hybrid = hybridCross(pop,pop[1],returnHybridPop=TRUE,
                       simParam=SP)
  GCA = calcGCA(hybrid)
  expect_equal(nrow(GCA$GCAf),2L)
  expect_equal(nrow(GCA$GCAm),1L)
  expect_equal(nrow(GCA$SCA),2L)
  #1x2
  hybrid = hybridCross(pop[1],pop,returnHybridPop=TRUE,
                       simParam=SP)
  GCA = calcGCA(hybrid)
  expect_equal(nrow(GCA$GCAf),1L)
  expect_equal(nrow(GCA$GCAm),2L)
  expect_equal(nrow(GCA$SCA),2L)
  #1x1
  hybrid = hybridCross(pop[1],pop[1],returnHybridPop=TRUE,
                       simParam=SP)
  GCA = calcGCA(hybrid)
  expect_equal(nrow(GCA$GCAf),1L)
  expect_equal(nrow(GCA$GCAm),1L)
  expect_equal(nrow(GCA$SCA),1L)
})

# Phenotypes are supplied directly, so the expected means are known exactly
# and the summary is tested apart from trait simulation.
gcaPop = function(mother, father, pheno){
  pheno = as.matrix(pheno)
  nInd = length(mother)
  new("HybridPop",
      nInd=nInd, nTraits=ncol(pheno),
      id=paste0("offspring", 1:nInd),
      mother=mother, father=father,
      gv=matrix(0, nrow=nInd, ncol=ncol(pheno)),
      pheno=pheno,
      gxe=rep(list(NULL), ncol(pheno)))
}

test_that("MEANS calcGCA averages replicated crosses with a single tester",{
  pheno = c(10, 14, 20, 24, 30, 34)
  # Three females crossed with one male, two records per cross
  pop = gcaPop(mother=rep(c("F1","F2","F3"), each=2),
               father=rep("M1", 6),
               pheno=pheno)
  GCA = calcGCA(pop)
  expect_equal(GCA$GCAf$id, c("F1","F2","F3"))
  expect_equal(GCA$GCAf$Trait1, c(12, 22, 32))
  expect_equal(GCA$GCAm$id, "M1")
  expect_equal(GCA$GCAm$Trait1, mean(pheno))
  expect_equal(GCA$SCA$Trait1, c(12, 22, 32))

  # Unequal numbers of records per cross
  GCA = calcGCA(pop[1:5])
  expect_equal(GCA$GCAf$id, c("F1","F2","F3"))
  expect_equal(GCA$GCAf$Trait1, c(12, 22, 30))

  # Reordered offspring keep each mean with its own female
  GCA = calcGCA(pop[c(6, 1, 4, 3, 5, 2)])
  expect_equal(GCA$GCAf$id, c("F3","F1","F2"))
  expect_equal(GCA$GCAf$Trait1, c(32, 12, 22))

  # One record per cross
  GCA = calcGCA(pop[c(1, 3, 5)])
  expect_equal(GCA$GCAf$id, c("F1","F2","F3"))
  expect_equal(GCA$GCAf$Trait1, c(10, 20, 30))

  # One female and one male
  GCA = calcGCA(pop[1:2])
  expect_equal(GCA$GCAf$Trait1, 12)
  expect_equal(GCA$GCAm$Trait1, 12)
  expect_equal(GCA$SCA$Trait1, 12)
})

test_that("MEANS calcGCA averages replicated crosses with a single female tester",{
  # One female crossed with three males, two records per cross, two traits
  pheno = cbind(c(10, 14, 20, 24, 30, 34), 1:6)
  pop = gcaPop(mother=rep("F1", 6),
               father=rep(c("M1","M2","M3"), each=2),
               pheno=pheno)
  GCA = calcGCA(pop)
  expect_equal(dim(GCA$GCAm), c(3L, 3L))
  expect_equal(GCA$GCAm$id, c("M1","M2","M3"))
  expect_equal(GCA$GCAm$Trait1, c(12, 22, 32))
  expect_equal(GCA$GCAm$Trait2, c(1.5, 3.5, 5.5))
  expect_equal(GCA$GCAf$id, "F1")
  expect_equal(unname(unlist(GCA$GCAf[1, -1])), colMeans(pheno))

  # Unequal numbers of records per cross
  GCA = calcGCA(pop[1:5])
  expect_equal(GCA$GCAm$Trait1, c(12, 22, 30))
  expect_equal(GCA$GCAm$Trait2, c(1.5, 3.5, 5))
})

# ---------------------------------------------------------------------------
# 1. hybridCross with map populations
# ---------------------------------------------------------------------------
#
# A pair of map populations means no simulation has been set up yet, and the
# hybrids are meant to become the founders of one. The check used below
# holds exactly: a hybrid of two fully inbred diploid parents carries one
# copy of each parent's only haplotype, so its dosage at every locus is the
# mean of its parents' dosages.

# Fully inbred haplotypes, split into female and male sets
hybridMaps = function(nFemale=3, nMale=2, nChr=2, segSites=20, seed=12001){
  set.seed(seed)
  inbreds = quickHaplo(nInd=nFemale+nMale, nChr=nChr, segSites=segSites,
                       inbred=TRUE)
  return(list(females=inbreds[seq_len(nFemale)],
              males=inbreds[nFemale+seq_len(nMale)]))
}

# A NamedMapPop, which is the only map class carrying ids. Nothing exported
# builds one from a MapPop, so it is assembled from the slots here.
asNamedMapPop = function(mapPop, id){
  return(new("NamedMapPop",
             id = as.character(id),
             mother = rep(NA_character_, mapPop@nInd),
             father = rep(NA_character_, mapPop@nInd),
             nInd = mapPop@nInd,
             nChr = mapPop@nChr,
             ploidy = mapPop@ploidy,
             nLoci = mapPop@nLoci,
             geno = mapPop@geno,
             genMap = mapPop@genMap,
             centromere = mapPop@centromere,
             inbred = mapPop@inbred))
}

test_that("MAP a pair of MapPops returns a MapPop of their hybrids", {
  d = hybridMaps()
  out = hybridCross(d$females, d$males, nThreads=1L)
  expect_true(isMapPop(out))
  expect_false(isNamedMapPop(out))
  expect_equal(out@nInd, 6L)
  expect_false(out@inbred)
  expect_equal(out@genMap, d$females@genMap)
  expect_equal(out@centromere, d$females@centromere)

  # A testcross runs every male within each female
  crossPlan = cbind(rep(1:3, each=2), rep(1:2, 3))
  fGeno = pullSegSiteGeno(d$females, nThreads=1L)
  mGeno = pullSegSiteGeno(d$males, nThreads=1L)
  expected = (fGeno[crossPlan[,1],] + mGeno[crossPlan[,2],])/2
  expect_equal(unname(pullSegSiteGeno(out, nThreads=1L)), unname(expected))
})

test_that("MAP a designed crossPlan is followed", {
  d = hybridMaps()
  crossPlan = cbind(c(3,1), c(1,2))
  out = hybridCross(d$females, d$males, crossPlan=crossPlan, nThreads=1L)
  expect_equal(out@nInd, 2L)
  fGeno = pullSegSiteGeno(d$females, nThreads=1L)
  mGeno = pullSegSiteGeno(d$males, nThreads=1L)
  expected = (fGeno[crossPlan[,1],] + mGeno[crossPlan[,2],])/2
  expect_equal(unname(pullSegSiteGeno(out, nThreads=1L)), unname(expected))
})

test_that("NAMED a pair of NamedMapPops returns named hybrids", {
  d = hybridMaps()
  females = asNamedMapPop(d$females, c("F1","F2","F3"))
  males = asNamedMapPop(d$males, c("M1","M2"))
  out = hybridCross(females, males, nThreads=1L)
  expect_true(isNamedMapPop(out))
  expect_equal(out@id, c("F1_M1","F1_M2","F2_M1","F2_M2","F3_M1","F3_M2"))
  expect_equal(out@mother, rep(c("F1","F2","F3"), each=2))
  expect_equal(out@father, rep(c("M1","M2"), 3))
  expect_false(out@inbred)
})

test_that("NAMED a NamedMapPop crossed to a MapPop returns a MapPop", {
  d = hybridMaps()
  females = asNamedMapPop(d$females, c("F1","F2","F3"))
  out = hybridCross(females, d$males, nThreads=1L)
  expect_true(isMapPop(out))
  expect_false(isNamedMapPop(out))
})

test_that("MAP the returned population starts a simulation", {
  d = hybridMaps()
  females = asNamedMapPop(d$females, c("F1","F2","F3"))
  males = asNamedMapPop(d$males, c("M1","M2"))
  out = hybridCross(females, males, nThreads=1L)
  SP = SimParam$new(out)
  SP$nThreads = 1L
  SP$addTraitA(nQtlPerChr=5)
  pop = newPop(out, simParam=SP)
  expect_equal(pop@nInd, 6L)
  expect_equal(pop@id, out@id)
  expect_equal(pop@mother, out@mother)
})

# ---------------------------------------------------------------------------
# 2. Repeated hybrid ids
# ---------------------------------------------------------------------------

test_that("ID every copy of a repeated cross gets a letter code", {
  d = hybridMaps()
  females = asNamedMapPop(d$females, c("F1","F2","F3"))
  males = asNamedMapPop(d$males, c("M1","M2"))
  crossPlan = cbind(c(1,2,1,1), c(1,1,1,1))
  out = hybridCross(females, males, crossPlan=crossPlan, nThreads=1L)
  expect_equal(out@id, c("F1_M1_a","F2_M1","F1_M1_b","F1_M1_c"))
  expect_false(anyDuplicated(out@id)>0L)
  # Parentage is not altered by the renaming
  expect_equal(out@mother, c("F1","F2","F1","F1"))
  expect_equal(out@father, rep("M1", 4))
})

test_that("ID a letter code already in use is skipped", {
  id = c("A_B", "A_B", "A_B_a")
  expect_equal(AlphaSimR:::uniqueHybridId(id), c("A_B_b","A_B_c","A_B_a"))
  expect_equal(AlphaSimR:::uniqueHybridId(c("x","y")), c("x","y"))
})

test_that("ID letter codes follow z with aa", {
  letterCode = AlphaSimR:::letterCode
  expect_equal(letterCode(1L), "a")
  expect_equal(letterCode(26L), "z")
  expect_equal(letterCode(27L), "aa")
  expect_equal(letterCode(52L), "az")
  expect_equal(letterCode(53L), "ba")
  expect_equal(letterCode(702L), "zz")
  expect_equal(letterCode(703L), "aaa")
  id = AlphaSimR:::uniqueHybridId(rep("A_B", 28))
  expect_equal(id[c(1,26,27,28)], c("A_B_a","A_B_z","A_B_aa","A_B_ab"))
})

# ---------------------------------------------------------------------------
# 3. Arguments that cannot be honored
# ---------------------------------------------------------------------------

test_that("ARGS returnHybridPop=TRUE is refused for map populations", {
  d = hybridMaps()
  expect_error(hybridCross(d$females, d$males, returnHybridPop=TRUE,
                           nThreads=1L),
               "returnHybridPop")
})

test_that("ARGS a Pop cannot be crossed to a map population", {
  d = hybridMaps()
  SP = SimParam$new(d$females)
  SP$nThreads = 1L
  pop = newPop(d$females, simParam=SP)
  expect_error(hybridCross(pop, d$males, simParam=SP),
               "both be map populations")
  expect_error(hybridCross(d$females, pop, simParam=SP),
               "both be map populations")
})

test_that("ARGS map populations must share a genetic map", {
  d = hybridMaps()
  set.seed(12002)
  other = quickHaplo(nInd=2, nChr=2, segSites=20, genLen=2, inbred=TRUE)
  expect_error(hybridCross(d$females, other, nThreads=1L), "genMap")
  fewer = quickHaplo(nInd=2, nChr=2, segSites=10, inbred=TRUE)
  expect_error(hybridCross(d$females, fewer, nThreads=1L), "nLoci")
})

test_that("ARGS simParam is ignored with a warning for map populations", {
  d = hybridMaps()
  SP = SimParam$new(d$females)
  SP$nThreads = 1L
  expect_warning(out <- hybridCross(d$females, d$males, simParam=SP,
                                    nThreads=1L),
                 "simParam is ignored")
  expect_true(isMapPop(out))
  # The ids handed out come from the temporary SimParam, not the user's
  expect_equal(SP$lastId, 0L)
})

test_that("ARGS recombination settings are checked and refused for a Pop", {
  d = hybridMaps()
  out = hybridCross(d$females, d$males, v=1, p=0.5, quadProb=0,
                    nThreads=1L)
  expect_equal(out@nInd, 6L)
  # A misspelling that is a prefix of a named argument, such as nThread,
  # would be partially matched to it rather than reaching ...
  expect_error(hybridCross(d$females, d$males, quadprob=0, nThreads=1L),
               "Unused arguments")
  expect_error(hybridCross(d$females, d$males, p=2, nThreads=1L),
               "p must be between zero and one")

  SP = SimParam$new(d$females)
  SP$nThreads = 1L
  pop = newPop(d$females, simParam=SP)
  expect_error(hybridCross(pop, pop, v=1, simParam=SP),
               "can only be set when females and males")
  # Refusing them leaves the user's SimParam as it was
  expect_equal(SP$v, SimParam$new(d$females)$v)
})

test_that("REFUSE a hybrid crossPlan outside the populations",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTraitA(nQtlPerChr=1,mean=0,var=1)
  pop = newPop(founderPop,simParam=SP)
  # returnHybridPop=TRUE does not go through makeCross2, and the C++ code
  # indexes the genotypes with crossPlan directly
  bad = list(cbind(c(1,0),c(1,1)),
             cbind(c(1,5),c(1,1)),
             cbind(c(1,1),c(1,5)),
             cbind(c(1,NA),c(1,1)),
             c(1,2))
  for(returnHybridPop in c(TRUE,FALSE)){
    for(crossPlan in bad){
      expect_error(hybridCross(pop,pop,crossPlan=crossPlan,
                               returnHybridPop=returnHybridPop,
                               simParam=SP),
                   "Invalid crossPlan")
    }
    expect_error(hybridCross(pop,pop,crossPlan=cbind("1","9"),
                             returnHybridPop=returnHybridPop,
                             simParam=SP),
                 "Failed to match supplied IDs")
  }
  # A crossPlan of IDs works for a HybridPop, as it does for a Pop
  hybrid = hybridCross(pop,pop,crossPlan=cbind(c("1","2"),c("2","1")),
                       returnHybridPop=TRUE,simParam=SP)
  expect_equal(hybrid@id,c("1_2","2_1"))
  # The C++ code checks the indexes as well
  expect_error(AlphaSimR:::getHybridGv(SP$traits[[1]],pop,c(1L,0L),
                                       pop,c(1L,1L),1L),
               "Invalid parent index")
  expect_error(AlphaSimR:::getHybridGv(SP$traits[[1]],pop,c(1L,5L),
                                       pop,c(1L,1L),1L),
               "Invalid parent index")
})

# ---------------------------------------------------------------------------
# 4. Genetic values of hybrids
# ---------------------------------------------------------------------------

test_that("AGREE hybrid genetic values with their parents' merged genomes",{
  set.seed(7201)
  # A hybrid's genetic value is worked out from its parents' genotypes
  # without making the hybrid. mergeGenome makes it, as one individual
  # carrying both parents' haplotypes at the summed ploidy level, which is
  # the scale hybrid genetic values are worked out on, so the two have to
  # agree up to the order the effects are added in.
  founder = quickHaplo(nInd=40, nChr=2, segSites=50, inbred=TRUE)
  SP = SimParam$new(founder)
  SP$nThreads = 1L
  SP$addTraitAD(nQtlPerChr=20, meanDD=0.4)
  SP$addTraitAE(nQtlPerChr=20, relAA=0.5)
  SP$addTraitAG(nQtlPerChr=20, varGxE=0.5)
  pop = newPop(founder, simParam=SP)
  females = pop[1:20]
  males = pop[21:40]
  plan = cbind(c(1:20, 4L, 4L), c(20:1, 7L, 13L))
  hyb = hybridCross(females, males, crossPlan=plan, returnHybridPop=TRUE,
                    simParam=SP)
  merged = mergeGenome(females, males, plan, simParam=SP)
  expect_equal(unname(hyb@gv), unname(merged@gv), tolerance=1e-10)
  expect_equal(c(hyb@gxe[[3L]]), c(merged@gxe[[3L]]), tolerance=1e-10)
})

# ---------------------------------------------------------------------------
# 5. Combining HybridPops
# ---------------------------------------------------------------------------
#
# Hybrids made under one SimParam with a GxE trait and another without one
# stand in for populations combined by mistake, as in test-mergePops.R.

hybridPair = function(){
  founder = quickHaplo(nInd=8, nChr=1, segSites=10, inbred=TRUE)
  SPg = SimParam$new(founder)
  SPg$nThreads = 1L
  SPg$addTraitAG(5, varGxE=1)
  popG = newPop(founder, simParam=SPg)
  SPa = SimParam$new(founder)
  SPa$nThreads = 1L
  SPa$addTraitA(5)
  popA = newPop(founder, simParam=SPa)
  return(list(
    g=hybridCross(popG[1:2], popG[3:4], returnHybridPop=TRUE, simParam=SPg),
    a=hybridCross(popA[5:6], popA[7:8], returnHybridPop=TRUE, simParam=SPa)))
}

test_that("COMBINE a GxE and a non-GxE HybridPop is refused", {
  h = hybridPair()
  expect_error(c(h$g, h$a), "GxE")
  expect_error(c(h$a, h$g), "GxE")
})

test_that("COMBINE an empty HybridPop keeps the GxE values", {
  h = hybridPair()
  emptyA = h$a[integer(0)]
  for(out in list(c(h$g, emptyA), c(emptyA, h$g))){
    expect_equal(out@nInd, h$g@nInd)
    expect_equal(c(out@gxe[[1]]), c(h$g@gxe[[1]]))
    expect_true(validObject(out, test=TRUE))
  }
  # Two GxE populations join their values in order
  both = c(h$g, h$g[2:1])
  expect_equal(c(both@gxe[[1]]), c(h$g@gxe[[1]], h$g@gxe[[1]][2:1]))
})

test_that("COMBINE HybridPops with different numbers of traits is refused", {
  h = hybridPair()
  founder = quickHaplo(nInd=4, nChr=1, segSites=10, inbred=TRUE)
  SP2 = SimParam$new(founder)
  SP2$nThreads = 1L
  SP2$addTraitA(5, mean=c(0,0), var=c(1,1))
  pop2 = newPop(founder, simParam=SP2)
  two = hybridCross(pop2[1:2], pop2[3:4], returnHybridPop=TRUE, simParam=SP2)
  expect_error(c(h$a, two), "nTraits")
})

test_that("VALID a HybridPop gxe slot of the wrong length is caught", {
  h = hybridPair()
  bad = h$g
  bad@gxe[[1]] = bad@gxe[[1]][1:2]
  expect_false(isTRUE(validObject(bad, test=TRUE)))
})

test_that("MEANS calcGCA of an unbalanced design are least squares means", {
  # Four females and three males, with crosses missing and others
  # replicated unequally, and two traits
  set.seed(4211)
  cross = expand.grid(f=1:4, m=1:3)[-c(2, 7, 11),]
  cross = cross[rep(seq_len(nrow(cross)), c(1, 3, 2, 1, 2, 1, 1, 4, 2)),]
  mother = paste0("F", cross$f)
  father = paste0("M", cross$m)
  pheno = matrix(rnorm(2*nrow(cross)), ncol=2)
  gca = calcGCA(gcaPop(mother, father, pheno))

  female = factor(mother, levels=unique(mother))
  male = factor(father, levels=unique(father))
  fitF = lm(pheno ~ female + male - 1, contrasts=list(male="contr.sum"))
  fitM = lm(pheno ~ male + female - 1, contrasts=list(female="contr.sum"))
  expect_equal(gca$GCAf$id, levels(female))
  expect_equal(unname(as.matrix(gca$GCAf[,-1])),
               unname(coef(fitF)[seq_len(nlevels(female)),]))
  expect_equal(gca$GCAm$id, levels(male))
  expect_equal(unname(as.matrix(gca$GCAm[,-1])),
               unname(coef(fitM)[seq_len(nlevels(male)),]))
})

test_that("calcGCA estimates each trait from its own records", {
  founderPop = quickHaplo(nInd=8, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5, mean=c(0,0), var=c(1,1), corA=diag(2))
  SP$setVarE(varE=c(1,1))
  pop = newPop(founderPop, simParam=SP)
  f1 = setPheno(hybridCross(pop[1:4], pop[5:8], simParam=SP), simParam=SP)
  full = calcGCA(f1)
  f1@pheno[1,2] = NA
  gca = calcGCA(f1)
  # A missing value in trait 2 does not change trait 1
  expect_identical(gca$GCAf$Trait1, full$GCAf$Trait1)
  expect_identical(gca$GCAm$Trait1, full$GCAm$Trait1)
  expect_identical(gca$SCA$Trait1, full$SCA$Trait1)
  # The cross with no record for trait 2 has no SCA for it
  expect_true(is.na(gca$SCA$Trait2[1]))
  expect_false(anyNA(gca$GCAf$Trait2))
  expect_identical(gca$GCAf$id, full$GCAf$id)
})

test_that("calcGCA keeps a parent with no records for a trait", {
  founderPop = quickHaplo(nInd=8, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5, mean=c(0,0), var=c(1,1), corA=diag(2))
  SP$setVarE(varE=c(1,1))
  pop = newPop(founderPop, simParam=SP)
  f1 = setPheno(hybridCross(pop[1:4], pop[5:8], simParam=SP), simParam=SP)
  # Female 1's crosses are the first four
  f1@pheno[1:4,2] = NA
  gca = calcGCA(f1)
  expect_identical(nrow(gca$GCAf), 4L)
  expect_true(is.na(gca$GCAf$Trait2[1]))
  expect_false(anyNA(gca$GCAf$Trait2[2:4]))
})

test_that("setPhenoGCA and setPhenoProgTest keep every candidate and trait names", {
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5, mean=c(0,0), var=c(1,1), corA=diag(2),
               name=c("y1","y2"))
  SP$setVarE(varE=c(1,1))
  # The progeny made first lose their phenotype for y2
  SP$finalizePheno = function(pheno, ...){
    pheno[1:3,2] = NA
    return(pheno)
  }
  pop = newPop(founderPop, simParam=SP)
  gcaPop = setPhenoGCA(pop[1:5], pop[6:7], simParam=SP)
  expect_identical(dim(pheno(gcaPop)), c(5L,2L))
  expect_identical(colnames(pheno(gcaPop)), c("y1","y2"))
  expect_false(anyNA(pheno(gcaPop)[,1]))
  progPop = setPhenoProgTest(pop[1:5], pop[6:10], nMatePerInd=2,
                             simParam=SP)
  expect_identical(dim(pheno(progPop)), c(5L,2L))
  expect_identical(colnames(pheno(progPop)), c("y1","y2"))
  expect_false(anyNA(pheno(progPop)[,1]))
})

test_that("setPhenoGCA and setPhenoProgTest handle one candidate or one tester", {
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5, mean=c(0,0), var=c(1,1), corA=diag(2),
               name=c("y1","y2"))
  SP$setVarE(varE=c(1,1))
  # The progeny made first, up to three, lose their phenotype for y2
  SP$finalizePheno = function(pheno, ...){
    pheno[seq_len(min(3L, nrow(pheno))),2] = NA
    return(pheno)
  }
  pop = newPop(founderPop, simParam=SP)

  # One candidate: every one of its progeny is missing y2
  one = setPhenoGCA(pop[1], pop[6:7], simParam=SP)
  expect_identical(dim(pheno(one)), c(1L,2L))
  expect_identical(colnames(pheno(one)), c("y1","y2"))
  expect_false(is.na(pheno(one)[1,1]))
  expect_true(is.na(pheno(one)[1,2]))

  # One tester: each candidate has one progeny, so its value is that
  # progeny's phenotype, missing or not
  oneTester = setPhenoGCA(pop[1:5], pop[6], simParam=SP)
  expect_identical(dim(pheno(oneTester)), c(5L,2L))
  expect_identical(colnames(pheno(oneTester)), c("y1","y2"))
  expect_false(anyNA(pheno(oneTester)[,1]))
  expect_identical(unname(is.na(pheno(oneTester)[,2])),
                   rep(c(TRUE,FALSE), c(3,2)))
})

test_that("hybridCross makes a HybridPop without warning when there are no traits", {
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  expect_warning(hybrid <- hybridCross(pop[1:5], pop[6:10],
                                       returnHybridPop=TRUE, simParam=SP),
                 NA)
  expect_true(is(hybrid, "HybridPop"))
  expect_identical(nInd(hybrid), 25L)
})

test_that("THREADS hybrid genetic values do not depend on the thread count", {
  skip_if(getNumThreads() < 2L)
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitAD(5, meanDD=0.5)
  dh = makeDH(newPop(founderPop, simParam=SP), simParam=SP)
  # One hybrid makes one work block, fewer than the threads asked for
  one = hybridCross(dh[1], dh[2], returnHybridPop=TRUE, simParam=SP,
                    nThreads=1L)
  two = hybridCross(dh[1], dh[2], returnHybridPop=TRUE, simParam=SP,
                    nThreads=2L)
  expect_identical(two@gv, one@gv)
})

test_that("hybridCross warns when a HybridPop is made from heterozygous parents", {
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitAD(5, meanDD=0.5)
  pop = newPop(founderPop, simParam=SP)
  expect_warning(hybridCross(pop[1:5], pop[6:10], returnHybridPop=TRUE,
                             simParam=SP),
                 "fully inbred")
  dh = makeDH(pop[1:4], simParam=SP)
  expect_warning(hybridCross(dh[1:2], dh[3:4], returnHybridPop=TRUE,
                             simParam=SP),
                 NA)
})
