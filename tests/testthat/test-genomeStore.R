context("genomeStore")

# With genoStorage = "founder", a SimParam keeps the founders' haplotypes and
# each individual's genome as a packed record of founder haplotype segments,
# and a population's geno slot holds only a key and a batch tag for each
# individual. These tests cover the store and the populations that refer
# to it. Reading genotypes back through the store, and crossing, are
# covered once they are built.

storeSP = function(genoStorage="founder", nInd=6, nChr=2, segSites=20,
                   ploidy=2L, seed=12001){
  set.seed(seed)
  founderPop = quickHaplo(nInd=nInd, nChr=nChr, segSites=segSites,
                          ploidy=ploidy)
  SP = SimParam$new(founderPop, genoStorage=genoStorage)
  SP$nThreads = 1L
  SP$addTraitA(nQtlPerChr=5)
  SP$setVarE(h2=0.5)
  return(list(map=founderPop, SP=SP))
}

storePrivate = function(SP){
  SP$.__enclos_env__$private
}

# The genome record of a key, read without checking its tag
storeRecord = function(SP, key){
  AlphaSimR:::.getRecords(storePrivate(SP)$.genomes, key)[[1]]
}

# Reads one chromosome copy of one genome from the store, in the layout of
# a population's geno slot, for genomes whose every chromosome copy is a
# single segment, as a founder's is. It stands in for the decoder until
# that is built, and reads the store's fields directly so that it checks
# their layout.
storeCopy = function(SP, key, chr, copy){
  p = storePrivate(SP)
  rec = storeRecord(SP, key)
  nChr = -rec[1]
  ploidy = rec[2]
  nSeg = rec[2 + seq_len(nChr*ploidy)]
  block = (chr-1L)*ploidy + copy
  stopifnot(all(nSeg==1L))
  # Each block is one source and one site
  pos = 2L + nChr*ploidy + 2L*(block-1L)
  hap = rec[pos+1L]
  site = rec[pos+2L]
  stopifnot(site==1L)
  x = p$.hapChunks[[p$.hapChunk[hap]]][[chr]]
  nBytes = dim(x)[1]
  dim(x) = c(nBytes, length(x)%/%nBytes)
  x[, p$.hapCol[hap]]
}

# 1. Mode switch ---------------------------------------------------------------

test_that("MODE dense is the default and the setting is read only", {
  set.seed(12002)
  founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  expect_identical(SP$genoStorage, "dense")
  expect_error(SP$genoStorage <- "founder", "read only")
  expect_identical(SimParam$new(founderPop, genoStorage="founder")$genoStorage,
                   "founder")
  expect_error(SimParam$new(founderPop, genoStorage="sparse"))
})

test_that("MODE a SimParam saved before the setting existed reads as dense", {
  set.seed(12003)
  SP = SimParam$new(quickHaplo(nInd=2, nChr=1, segSites=10))
  # The field reads as NULL in such an object. The binding itself cannot be
  # removed, because R6 locks the environment.
  assign(".genoStorage", NULL, envir=storePrivate(SP))
  expect_identical(SP$genoStorage, "dense")
})

test_that("MODE dense populations still hold their own genotypes", {
  s = storeSP("dense")
  pop = newPop(s$map, simParam=s$SP)
  expect_false(AlphaSimR:::.isGenomeKeys(pop@geno))
  expect_identical(pop@geno, s$map@geno)
  expect_error(s$SP$pruneGenomes(pop), "only used when genoStorage")
})

# 2. Founders ------------------------------------------------------------------

test_that("FOUNDER newPop stores founders and gives the population keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_true(AlphaSimR:::.isGenomeKeys(pop@geno))
  expect_identical(pop@geno$key, 1:6)
  expect_length(unique(pop@geno$tag), 1L)
  expect_true(validObject(pop))

  # Every chromosome copy of every founder reads back as it was given
  for(ind in 1:6){
    for(chr in 1:2){
      for(copy in 1:2){
        expect_identical(storeCopy(s$SP, ind, chr, copy),
                         s$map@geno[[chr]][, copy, ind])
      }
    }
  }
})

test_that("FOUNDER polyploid founders are stored copy by copy", {
  s = storeSP(ploidy=4L, nInd=3)
  pop = newPop(s$map, simParam=s$SP)
  p = storePrivate(s$SP)
  expect_identical(length(p$.hapChunk), 12L)
  for(ind in 1:3){
    for(copy in 1:4){
      expect_identical(storeCopy(s$SP, ind, 2L, copy),
                       s$map@geno[[2]][, copy, ind])
    }
  }
})

test_that("FOUNDER storage does not change what a seed gives", {
  # Storing founders draws nothing from R's stream or the package's own
  # generator, so the two modes give the same individuals
  d = storeSP("dense")
  f = storeSP("founder")
  set.seed(12004)
  popD = newPop(d$map, simParam=d$SP)
  seedD = .Random.seed
  set.seed(12004)
  popF = newPop(f$map, simParam=f$SP)
  seedF = .Random.seed
  expect_identical(popF@gv, popD@gv)
  expect_identical(popF@pheno, popD@pheno)
  expect_identical(popF@id, popD@id)
  expect_identical(popF@iid, popD@iid)
  expect_identical(seedF, seedD)
})

test_that("FOUNDER each newPop is a new batch with new keys", {
  s = storeSP()
  pop1 = newPop(s$map, simParam=s$SP)
  pop2 = newPop(s$map, simParam=s$SP)
  expect_identical(pop2@geno$key, 7:12)
  expect_false(pop1@geno$tag[1]==pop2@geno$tag[1])
  # The second batch's founders are haplotypes of their own
  expect_identical(length(storePrivate(s$SP)$.hapChunk), 24L)
})

test_that("FOUNDER newEmptyPop holds no keys", {
  s = storeSP()
  pop = newEmptyPop(simParam=s$SP)
  expect_true(AlphaSimR:::.isGenomeKeys(pop@geno))
  expect_length(pop@geno$key, 0L)
  expect_true(validObject(pop))
})

# 3. Populations holding keys --------------------------------------------------

test_that("SUBSET subsetting a population subsets its keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  sub = pop[c(5, 2)]
  expect_identical(sub@geno$key, c(5L, 2L))
  expect_identical(sub@geno$tag, pop@geno$tag[c(5, 2)])
  expect_identical(pop[c("3","4")]@geno$key, 3:4)
  expect_identical(pop[-1]@geno$key, 2:6)
  expect_true(validObject(sub))
})

test_that("MERGE mergePops and c join keys in order", {
  s = storeSP()
  pop1 = newPop(s$map, simParam=s$SP)
  pop2 = newPop(s$map, simParam=s$SP)
  m = mergePops(list(pop2[1:2], newEmptyPop(simParam=s$SP), pop1[3]))
  expect_identical(m@geno$key, c(7L, 8L, 3L))
  expect_identical(m@geno$tag, c(pop2@geno$tag[1:2], pop1@geno$tag[3]))
  expect_identical(c(pop1[1], pop2[1])@geno$key, c(1L, 7L))
  expect_true(validObject(m))
})

test_that("MERGE populations stored both ways cannot be merged", {
  s = storeSP()
  d = storeSP("dense")
  expect_error(mergePops(list(newPop(s$map, simParam=s$SP),
                              newPop(d$map, simParam=d$SP))),
               "cannot be merged")
})

test_that("VALIDITY keys must match the number of individuals", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  pop@geno = AlphaSimR:::.genomeKeys(1:5, rep(1L, 5))
  expect_error(validObject(pop), "genome keys")
})

test_that("VALIDITY code reading genotypes directly fails on keys", {
  # Code that reads the slot instead of going through .decodedPop gets an
  # error, not something else read as genotypes
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_error(AlphaSimR:::getGeno(pop@geno, c(1L, 1L), c(1L, 1L), 1L))
  expect_error(AlphaSimR:::getGv(s$SP$traits[[1]], pop, 1L))
})

# 4. Checking keys against the SimParam -----------------------------------------

test_that("CHECK genomes returns the records of its own keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  rec = s$SP$genomes(pop@geno$key, pop@geno$tag)
  expect_length(rec, 6L)
  expect_identical(rec[[1]], storeRecord(s$SP, 1L))
})

test_that("CHECK keys from another SimParam are refused", {
  s1 = storeSP()
  s2 = storeSP()
  pop1 = newPop(s1$map, simParam=s1$SP)
  newPop(s2$map, simParam=s2$SP)
  expect_error(s2$SP$genomes(pop1@geno$key, pop1@geno$tag),
               "not made by this SimParam")
  # Keys beyond the end of the store are refused too
  expect_error(storeSP()$SP$genomes(pop1@geno$key, pop1@geno$tag),
               "not made by this SimParam")
})

test_that("CHECK copies of a SimParam refuse each other's later keys", {
  s = storeSP()
  pop0 = newPop(s$map, simParam=s$SP)
  SP2 = s$SP$clone(deep=TRUE)
  popA = newPop(s$map, simParam=s$SP)
  popB = newPop(s$map, simParam=SP2)
  # The same keys were handed out by both copies
  expect_identical(popA@geno$key, popB@geno$key)
  expect_error(SP2$genomes(popA@geno$key, popA@geno$tag),
               "not made by this SimParam")
  expect_error(s$SP$genomes(popB@geno$key, popB@geno$tag),
               "not made by this SimParam")
  # What existed before the copy is readable from both
  expect_length(SP2$genomes(pop0@geno$key, pop0@geno$tag), 6L)
  expect_length(s$SP$genomes(pop0@geno$key, pop0@geno$tag), 6L)
})

test_that("CHECK resetPed never hands out a key twice", {
  s = storeSP()
  pop1 = newPop(s$map, simParam=s$SP)
  s$SP$resetPed()
  pop2 = newPop(s$map, simParam=s$SP)
  expect_identical(pop2@iid, pop1@iid)
  expect_identical(pop2@geno$key, 7:12)
  expect_length(s$SP$genomes(pop1@geno$key, pop1@geno$tag), 6L)
})

# 5. Pruning -------------------------------------------------------------------

test_that("PRUNE keeps the populations given and frees the rest", {
  s = storeSP()
  pop1 = newPop(s$map, simParam=s$SP)
  pop2 = newPop(s$map, simParam=s$SP)
  pop3 = newPop(s$map, simParam=s$SP)
  before = lapply(1:6, function(ind) storeCopy(s$SP, ind+6L, 1L, 2L))
  s$SP$pruneGenomes(pop2[c(4, 1)], list(newMultiPop(pop3[6])))

  expect_error(s$SP$genomes(pop1@geno$key, pop1@geno$tag), "pruneGenomes")
  expect_error(s$SP$genomes(pop2@geno$key, pop2@geno$tag), "pruneGenomes")
  expect_length(s$SP$genomes(pop2@geno$key[c(1, 4)],
                             pop2@geno$tag[c(1, 4)]), 2L)
  expect_length(s$SP$genomes(pop3@geno$key[6], pop3@geno$tag[6]), 1L)

  # Only the kept genomes' haplotypes remain, and they read as before
  p = storePrivate(s$SP)
  expect_null(p$.hapChunks[[1]])
  expect_identical(sum(!is.na(p$.hapChunk)), 6L)
  expect_identical(storeCopy(s$SP, 7L, 1L, 2L), before[[1]])
  expect_identical(storeCopy(s$SP, 10L, 1L, 2L), before[[4]])
  expect_identical(storeCopy(s$SP, 18L, 2L, 1L), s$map@geno[[2]][, 1, 6])

  # Pruning again with the same populations changes nothing they read
  s$SP$pruneGenomes(pop2[c(1, 4)], pop3[6])
  expect_identical(storeCopy(s$SP, 10L, 1L, 2L), before[[4]])

  # New founders after pruning get new keys and read correctly
  pop4 = newPop(s$map, simParam=s$SP)
  expect_identical(pop4@geno$key, 19:24)
  expect_identical(storeCopy(s$SP, 24L, 2L, 2L), s$map@geno[[2]][, 2, 6])
})

test_that("PRUNE refuses populations it did not make", {
  s = storeSP()
  d = storeSP("dense")
  other = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_error(s$SP$pruneGenomes(newPop(other$map, simParam=other$SP)),
               "not made by this SimParam")
  expect_error(s$SP$pruneGenomes(newPop(d$map, simParam=d$SP)),
               "holds its own genotypes")
  expect_error(s$SP$pruneGenomes(1:3), "expected populations")
  # Nothing was pruned by the refused calls
  expect_length(s$SP$genomes(pop@geno$key, pop@geno$tag), 6L)
})

# 6. Decoding -------------------------------------------------------------------

# Genotypes a population refers to, decoded from the store
decoded = function(pop, SP, nThreads=1L){
  SP$decodeGeno(pop@geno, pop@ploidy, nThreads)
}

test_that("DECODE founders decode to the genotypes they were given", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_identical(decoded(pop, s$SP), s$map@geno)
  expect_identical(decoded(pop[c(6, 2, 2)], s$SP),
                   lapply(s$map@geno, function(x) x[, , c(6, 2, 2), drop=FALSE]))
  expect_identical(decoded(pop[integer()], s$SP),
                   lapply(s$map@geno, function(x) x[, , integer(), drop=FALSE]))
})

test_that("DECODE some bytes gives those bytes of every site decoded", {
  # Many generations break chromosomes into short segments, so that many
  # bytes are where segments meet and have to be put together from several
  # founder haplotypes. Edits add haplotypes stored on one chromosome only.
  for(ploidy in c(2L, 4L)){
    s = storeSP(ploidy=ploidy, nInd=6, nChr=3, segSites=c(5, 37, 120))
    pop = newPop(s$map, simParam=s$SP)
    for(gen in 1:12){
      pop = randCross(pop, nCrosses=40, simParam=s$SP)
      if(gen==4){
        pop = mutate(pop, mutRate=0.02, simParam=s$SP)
      }
    }
    full = decoded(pop, s$SP)
    nBytes = vapply(full, function(x) dim(x)[1], numeric(1))
    picks = list(lapply(nBytes, seq_len),
                 lapply(nBytes, function(n) unique(c(1, n))),
                 lapply(nBytes, function(n) sort(unique(c(seq(1, n, by=3), n)))),
                 lapply(nBytes, function(n) as.numeric(n)))
    for(bytes in picks){
      part = s$SP$decodeGeno(pop@geno, pop@ploidy, 1L, bytes)
      expect_identical(part, Map(function(x, b) x[b, , , drop=FALSE],
                                 full, bytes))
    }
  }
})

test_that("DECODE results do not depend on the thread count", {
  skip_if(getNumThreads() < 2)
  s = storeSP(nInd=80)
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=150,
                  simParam=s$SP)
  expect_identical(decoded(pop, s$SP, 1L), decoded(pop, s$SP, 2L))
})

test_that("DECODE refuses genomes it cannot read", {
  s = storeSP()
  other = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_error(decoded(newPop(other$map, simParam=other$SP), s$SP),
               "not made by this SimParam")
  s$SP$pruneGenomes(pop[1])
  expect_error(decoded(pop, s$SP), "pruneGenomes")
  expect_identical(decoded(pop[1], s$SP),
                   lapply(s$map@geno, function(x) x[, , 1, drop=FALSE]))
})

# 7. Equivalence of the two modes ----------------------------------------------

# Runs the same seeded scenario under both modes and checks that they made
# the same individuals: the same identifiers, pedigree, sexes, genetic
# values and phenotypes, and genotypes that decode to the dense mode's,
# byte for byte. scenario takes a SimParam and the founder population, and
# returns a list of populations.
#
# founders, if given, is a function of no arguments returning the founder
# population, used in place of quickHaplo. setup, if given, is a function
# of the SimParam called before traits are added. founderThreads is the
# thread count of the founder mode run; the dense run always uses one, so
# that a different value also checks that results do not depend on it.
expectSameModes = function(scenario, nInd=10, nChr=2, segSites=40,
                           ploidy=2L, trackRec=FALSE, quadProb=0,
                           sexes="yes_sys", seed=12101, founders=NULL,
                           setup=NULL, nQtlPerChr=10, founderThreads=1L){
  run = function(genoStorage){
    set.seed(seed)
    if(is.null(founders)){
      founderPop = quickHaplo(nInd=nInd, nChr=nChr, segSites=segSites,
                              ploidy=ploidy)
    }else{
      founderPop = founders()
    }
    SP = SimParam$new(founderPop, genoStorage=genoStorage)
    SP$nThreads = if(genoStorage=="founder") founderThreads else 1L
    SP$quadProb = quadProb
    SP$setSexes(sexes)
    if(trackRec){
      SP$setTrackRec(TRUE)
    }
    if(!is.null(setup)){
      setup(SP)
    }
    SP$addTraitAD(nQtlPerChr=nQtlPerChr, meanDD=0.2)
    SP$setVarE(h2=0.4)
    pops = scenario(SP, founderPop)
    list(SP=SP, pops=pops, seed=runif(1))
  }
  d = run("dense")
  f = run("founder")
  # Both runs leave R's stream in the same place
  expect_identical(f$seed, d$seed)
  expect_identical(length(f$pops), length(d$pops))
  for(i in seq_along(d$pops)){
    pd = d$pops[[i]]
    pf = f$pops[[i]]
    info = paste("population", i)
    expect_true(AlphaSimR:::.isGenomeKeys(pf@geno), info=info)
    expect_identical(pf@id, pd@id, info=info)
    expect_identical(pf@iid, pd@iid, info=info)
    expect_identical(pf@mother, pd@mother, info=info)
    expect_identical(pf@father, pd@father, info=info)
    expect_identical(pf@sex, pd@sex, info=info)
    expect_identical(pf@ploidy, pd@ploidy, info=info)
    expect_identical(pf@gv, pd@gv, info=info)
    expect_identical(pf@pheno, pd@pheno, info=info)
    expect_identical(decoded(pf, f$SP), pd@geno, info=info)
  }
  expect_identical(f$SP$pedigree, d$SP$pedigree)
  if(trackRec){
    expect_identical(f$SP$recHist, d$SP$recHist)
  }
  invisible(list(dense=d, founder=f))
}

test_that("EQUIV crosses, selfing and doubled haploids", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=12, nProgeny=2, simParam=SP)
    p2 = makeCross(p1, matrix(c(1, 2, 3, 24, 5, 5), ncol=2, byrow=TRUE),
                   nProgeny=c(1, 3, 2), simParam=SP)
    p3 = self(p2[1:3], nProgeny=2, simParam=SP)
    p4 = makeDH(p3, nDH=c(1, 0, 2, 1, 3, 1), simParam=SP)
    p5 = makeDH(p1[1:2], nDH=2, useFemale=FALSE, keepParents=FALSE,
                simParam=SP)
    p6 = selectCross(p1, nInd=10, nCrosses=5, simParam=SP)
    p7 = makeCross2(p4, p6, cbind(c(1, 4), c(5, 2)), simParam=SP)
    p8 = randCross2(p4, p5, nCrosses=4, simParam=SP)
    p9 = hybridCross(p6[1:2], p4[1:3], simParam=SP)
    list(pop, p1, p2, p3, p4, p5, p6, p7, p8, p9)
  })
})

test_that("EQUIV several generations, merging and subsetting", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    out = list(pop)
    for(gen in 1:6){
      pop = selectCross(pop, nInd=8, nCrosses=15, simParam=SP)
      out[[length(out)+1L]] = pop
    }
    out[[length(out)+1L]] = c(out[[3]][2:4], pop[c(9, 1)])
    out
  }, nInd=20, segSites=60)
})

test_that("EQUIV recombination tracking gives the same history", {
  r = expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=10, simParam=SP)
    p2 = makeDH(p1[1:3], nDH=2, simParam=SP)
    list(pop, p1, p2, self(p2, simParam=SP))
  }, trackRec=TRUE)
  pd = r$dense$pops[[4]]
  pf = r$founder$pops[[4]]
  expect_identical(pullIbdHaplo(pf, simParam=r$founder$SP),
                   pullIbdHaplo(pd, simParam=r$dense$SP))
})

test_that("EQUIV polyploid meiosis, reduced, doubled and merged genomes", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=10, nProgeny=2, simParam=SP)
    p2 = reduceGenome(p1[1:5], nProgeny=c(1, 2, 0, 1, 1), simParam=SP)
    p3 = reduceGenome(p1[6:7], nProgeny=2, useFemale=FALSE,
                      simRecomb=FALSE, simParam=SP)
    p4 = doubleGenome(p2, simParam=SP)
    p5 = mergeGenome(p2, p3, cbind(c(1, 5, 2), c(4, 1, 3)), simParam=SP)
    list(pop, p1, p2, p3, p4, p5, randCross(p5, nCrosses=3, simParam=SP))
  }, ploidy=4L, quadProb=0.4)
})

test_that("EQUIV pedigreeCross on a population of the simulation", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = pedigreeCross(pop,
                       id=c("a", "b", "c", "d"),
                       mother=c("1", "3", "a", "b"),
                       father=c("2", "4", "b", "a"),
                       matchID=TRUE, simParam=SP)
    # Unmatched founders are sampled from the population, and a selfed
    # line is built generation by generation
    p2 = pedigreeCross(pop, id=as.character(101:106),
                       mother=c(NA, NA, "101", "103", "104", "105"),
                       father=c(NA, NA, "102", "103", "104", "105"),
                       simParam=SP)
    list(pop, p1, p2)
  }, sexes="no")
})

# 8. Crossing in founder mode ---------------------------------------------------

test_that("CROSS crossing does not copy alleles into new haplotypes", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  nHap = length(storePrivate(s$SP)$.hapChunk)
  p1 = randCross(pop, nCrosses=30, simParam=s$SP)
  p2 = makeDH(p1, simParam=s$SP)
  expect_identical(length(storePrivate(s$SP)$.hapChunk), nHap)
  expect_identical(p2@geno$key, 37:66)
})

test_that("CROSS many generations give the same genomes on any threads", {
  skip_if(getNumThreads() < 2)
  # Enough generations for chromosomes of many segments, and full sibs, whose
  # parents' genomes are read once for the family
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    for(i in 1:15){
      pop = randCross(pop, nCrosses=30, nProgeny=3, simParam=SP)
    }
    list(pop, makeDH(pop, nDH=2, simParam=SP))
  }, nInd=20, segSites=400, founderThreads=2L)
})

test_that("CROSS histories that do not match the parents are refused", {
  # Packed records of one chromosome: -nChr, the ploidy, the number of rows
  # for each copy, then each copy's sources and sites
  diploid = c(-1L, 2L, 1L, 1L, 1L, 1L, 2L, 1L)
  compose = function(rec, par=diploid, nThreads=2L){
    # The bad record is in the last of several work blocks
    AlphaSimR:::composeGenomes(c(rep(list(diploid), 99), list(rec)),
                               rep(list(par), 100), rep(list(par), 100),
                               nThreads)
  }
  # Each progeny takes its mother's first copy and its father's second
  expect_identical(compose(diploid), rep(list(diploid), 100))
  for(nThreads in 1:2){
    expect_error(compose(c(-1L, 2L, 1L, 1L, 1L, 1L, 3L, 1L), nThreads=nThreads),
                 "missing parental chromosome")
    expect_error(compose(c(-2L, 1L, 1L, 1L, 1L, 1L, 1L, 1L), nThreads=nThreads),
                 "different number of chromosomes")
    expect_error(compose(diploid[-8], nThreads=nThreads),
                 "Invalid packed recombination record")
  }
  expect_error(compose("a"), "Invalid packed recombination record")
  expect_error(AlphaSimR:::composeGenomes(list(diploid), list(), list(), 1L),
               "same length")
  expect_identical(AlphaSimR:::composeGenomes(list(), list(), list(), 1L),
                   list())
})

test_that("CROSS parents from another SimParam are refused", {
  s = storeSP()
  other = storeSP()
  pop = newPop(other$map, simParam=other$SP)
  newPop(s$map, simParam=s$SP)
  expect_error(randCross(pop, nCrosses=2, simParam=s$SP),
               "not made by this SimParam")
})

test_that("CROSS pruned populations can still be crossed", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  p1 = randCross(pop, nCrosses=10, simParam=s$SP)
  keep = p1[c(2, 5, 7)]
  s$SP$pruneGenomes(keep)
  expect_error(randCross(pop, nCrosses=2, simParam=s$SP), "pruneGenomes")
  p2 = makeCross(keep, cbind(c(1, 2), c(3, 1)), simParam=s$SP)
  expect_identical(nInd(p2), 2L)
  expect_identical(dim(decoded(p2, s$SP)[[1]])[3], 2L)
})

# 9. Reading genotypes -----------------------------------------------------------

# Runs a seeded scenario under both modes and checks that everything it
# returns is identical. scenario takes the SimParam and founder population
# and returns a named list of results.
expectSameResults = function(scenario, nInd=12, nChr=2, segSites=50,
                             ploidy=2L, seed=12201){
  run = function(genoStorage){
    set.seed(seed)
    founderPop = quickHaplo(nInd=nInd, nChr=nChr, segSites=segSites,
                            ploidy=ploidy)
    SP = SimParam$new(founderPop, genoStorage=genoStorage)
    SP$nThreads = 1L
    SP$addSnpChip(15)
    SP$addTraitA(nQtlPerChr=8)
    SP$addTraitADG(nQtlPerChr=6, meanDD=0.3, varGxE=0.5)
    SP$setVarE(h2=c(0.5, 0.4))
    list(SP=SP, out=scenario(SP, founderPop), seed=runif(1))
  }
  d = run("dense")
  f = run("founder")
  expect_identical(f$seed, d$seed)
  expect_identical(names(f$out), names(d$out))
  for(nm in names(d$out)){
    expect_identical(f$out[[nm]], d$out[[nm]], info=nm)
  }
  invisible(list(dense=d, founder=f))
}

test_that("READ genotypes and haplotypes pulled from a population", {
  expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=30,
                    simParam=SP)
    markers = getSnpMap(simParam=SP)$id[c(3, 9, 12)]
    list(segGeno=pullSegSiteGeno(pop, simParam=SP),
         segGenoChr=pullSegSiteGeno(pop, chr=2, simParam=SP),
         segHaplo=pullSegSiteHaplo(pop, simParam=SP),
         segHaplo2=pullSegSiteHaplo(pop, haplo=2, chr=1, simParam=SP),
         qtlGeno=pullQtlGeno(pop, trait=2, simParam=SP),
         qtlHaplo=pullQtlHaplo(pop, simParam=SP),
         qtlHaplo1=pullQtlHaplo(pop, haplo=1, simParam=SP),
         snpGeno=pullSnpGeno(pop, simParam=SP),
         snpHaplo=pullSnpHaplo(pop, simParam=SP),
         snpHaplo2=pullSnpHaplo(pop, haplo=2, simParam=SP),
         markerGeno=pullMarkerGeno(pop, markers, simParam=SP),
         markerHaplo=pullMarkerHaplo(pop, markers, simParam=SP),
         markerHaplo1=pullMarkerHaplo(pop, markers, haplo=1, simParam=SP),
         subsetGeno=pullSnpGeno(pop[c(30, 2, 2)], simParam=SP))
  })
})

test_that("READ polyploid genotypes", {
  expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=20,
                    simParam=SP)
    list(segGeno=pullSegSiteGeno(pop, simParam=SP),
         snpHaplo=pullSnpHaplo(pop, simParam=SP),
         genParam=genParam(pop, simParam=SP))
  }, ploidy=4L)
})

test_that("READ genetic parameters, resetPop and hybrids", {
  expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=30,
                    simParam=SP)
    reset = resetPop(pop, simParam=SP)
    # The parents are not inbred, which does not matter for comparing
    # the two kinds of storage
    hyb = suppressWarnings(hybridCross(pop[1:4], pop[5:7],
                                       returnHybridPop=TRUE,
                                       simParam=SP))
    list(genParam=genParam(pop, simParam=SP),
         varA=varA(pop, simParam=SP),
         resetGv=reset@gv,
         resetGxe=reset@gxe,
         hybGv=hyb@gv,
         hybPheno=hyb@pheno,
         hybGxe=hyb@gxe)
  })
})

test_that("READ genomic selection models and their estimates", {
  r = expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=60,
                    simParam=SP)
    target = randCross(pop, nCrosses=10, simParam=SP)
    ans = RRBLUP(pop, simParam=SP)
    ansDirect = RRBLUP(pop, traits=1:2, solver="direct", simParam=SP)
    ansD = RRBLUP_D(pop, simParam=SP)
    # Deprecated, but its fit reads genotypes by a route of its own
    ans2 = suppressWarnings(RRBLUP2(pop, Vu=0.5, Ve=1, useEM=FALSE,
                                    simParam=SP),
                            classes="deprecatedWarning")
    ansGCA = RRBLUP_GCA(pop, simParam=SP)
    ansSCA = RRBLUP_SCA(pop, simParam=SP)
    ansQtl = RRBLUP(pop, useQtl=TRUE, snpChip=2, simParam=SP)
    list(ans=ans, ansDirect=ansDirect, ansD=ansD, ans2=ans2,
         ansGCA=ansGCA, ansSCA=ansSCA, ansQtl=ansQtl,
         ebv=ebv(setEBV(target, ans, simParam=SP)),
         ebvBv=setEBV(target, ansD, value="bv", onlyValues=TRUE,
                      simParam=SP),
         ebvBvTarget=setEBV(target, ansD, value="bv", targetPop=pop,
                            onlyValues=TRUE, simParam=SP),
         ebvFemale=setEBV(target, ansGCA, value="female",
                          onlyValues=TRUE, simParam=SP),
         ebvFemaleTarget=setEBV(target, ansD, value="female",
                                targetPop=pop, onlyValues=TRUE,
                                simParam=SP),
         ebvMaleTarget=setEBV(target, ansD, value="male", targetPop=pop,
                              onlyValues=TRUE, simParam=SP),
         ebvSca=setEBV(target, ansSCA, onlyValues=TRUE, simParam=SP))
  }, nInd=20)
})

test_that("READ populations given estimates still refer to the store", {
  s = storeSP()
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=20,
                  simParam=s$SP)
  s$SP$addSnpChip(5)
  pop = setEBV(pop, RRBLUP(pop, simParam=s$SP), simParam=s$SP)
  expect_true(AlphaSimR:::.isGenomeKeys(pop@geno))
  expect_identical(pop@nLoci, s$map@nLoci)
  expect_true(AlphaSimR:::.isGenomeKeys(resetPop(pop, simParam=s$SP)@geno))
})

test_that("READ traits and chips set from a population of the simulation", {
  expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=40,
                    simParam=SP)
    SP$addSnpChip(6, minSnpFreq=0.2, refPop=pop)
    SP$founderPop = pop
    # Traits cannot be added once the simulation has started, but they
    # can be rescaled against a population of it
    SP$rescaleTraits(mean=c(1, 2), var=c(1, 2), varEnv=c(0, 1),
                     varGxE=c(0, 0.5))
    list(chip=SP$snpChips[[2]], traits=SP$traits)
  })
})

test_that("READ records written to files", {
  r = expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=10,
                    simParam=SP)
    dir = tempfile("records")
    dir.create(dir)
    writeRecords(pop, dir, includeHaplo=TRUE, simParam=SP)
    writeRecords(pop, dir, includeHaplo=TRUE, simParam=SP)
    base = file.path(tempfile("plink"), "plink")
    dir.create(dirname(base))
    writePlink(pop, base, simParam=SP)
    files = c(list.files(dir, full.names=TRUE),
              paste0(base, c(".ped", ".map")))
    out = lapply(files, readLines)
    names(out) = basename(files)
    out
  })
})

# 10. Editing genotypes -----------------------------------------------------------

test_that("EDIT edits give the same individuals in both modes", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=12, simParam=SP)
    e1 = editGenome(p1, ind=c(2, 5, 5), chr=c(1, 2, 2),
                    segSites=c(3, 10, 40), allele=c(1, 0, 1), simParam=SP)
    e2 = editGenomeTopQtl(p1, ind=1:3, nQtl=4, simParam=SP)
    m1 = mutate(p1, mutRate=0.01, simParam=SP)
    m2 = mutate(c(e1, m1), mutRate=0.02, simParam=SP)
    H = pullSegSiteHaplo(p1, chr=2, simParam=SP)[, c(1, 7, 33)]
    H[, 1] = 1L-H[, 1]
    H[c(1, 4), 3] = 1L-H[c(1, 4), 3]
    s1 = setMarkerHaplo(p1, H, simParam=SP)
    list(pop, p1, e1, e2, m1, m2, s1,
         randCross(m2, nCrosses=6, simParam=SP),
         makeDH(e1[1:4], simParam=SP),
         self(s1[1:2], simParam=SP))
  })
})

test_that("EDIT polyploid edits give the same individuals in both modes", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=8, simParam=SP)
    m1 = mutate(p1, mutRate=0.01, simParam=SP)
    e1 = editGenome(m1, ind=4, chr=1, segSites=5, allele=1, simParam=SP)
    list(p1, m1, e1, randCross(e1, nCrosses=4, simParam=SP))
  }, ploidy=4L)
})

test_that("EDIT mutate reports the same mutations in both modes", {
  expectSameResults(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    out = mutate(pop, mutRate=0.02, returnPos=TRUE, simParam=SP)
    list(pos=out[[2]], gv=out[[1]]@gv,
         geno=pullSegSiteGeno(out[[1]], simParam=SP))
  })
})

test_that("EDIT an edit leaves populations already held unchanged", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  before = decoded(pop, s$SP)
  nHap = length(storePrivate(s$SP)$.hapChunk)
  # Flip site 3 of chromosome 1 in individual 2, on both copies
  h = pullSegSiteHaplo(pop[2], chr=1, simParam=s$SP)[, 3]
  e = editGenome(pop, ind=2, chr=1, segSites=3, allele=1L-h[1],
                 simParam=s$SP)
  expect_identical(decoded(pop, s$SP), before)
  expect_identical(e@geno$key[-2], pop@geno$key[-2])
  expect_identical(e@geno$key[2], 7L)
  # Only the copies the edit changed are new haplotypes, recording the
  # genome they were made from
  nChanged = sum(h!=1L-h[1])
  p = storePrivate(s$SP)
  expect_identical(length(p$.hapChunk), nHap + nChanged)
  expect_identical(p$.hapOrigin[nHap + seq_len(nChanged)],
                   rep(2L, nChanged))
  after = decoded(e, s$SP)
  expect_identical(lapply(after, function(x) x[, , -2]),
                   lapply(before, function(x) x[, , -2]))
  expect_identical(after[[2]], before[[2]])
  expect_identical(unname(pullSegSiteHaplo(e[2], chr=1, simParam=s$SP)[, 3]),
                   unname(rep(1L-h[1], 2)))
})

test_that("EDIT an edit that changes nothing keeps the keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  # Set a site where individual 1 is homozygous to the allele it has
  H = pullSegSiteHaplo(pop[1], chr=2, simParam=s$SP)
  site = which(H[1, ]==H[2, ])[1]
  expect_false(is.na(site))
  e = editGenome(pop, ind=1, chr=2, segSites=site, allele=H[1, site],
                 simParam=s$SP)
  expect_identical(e@geno, pop@geno)
  expect_identical(mutate(pop, mutRate=0, simParam=s$SP)@geno, pop@geno)
})

test_that("EDIT every copy an edit changed, and no other, is stored anew", {
  s = storeSP(nInd=12, nChr=3)
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=12, simParam=s$SP)
  # The number of haplotypes in the store
  nHap = function() length(storePrivate(s$SP)$.hapChunk)
  # The number of chromosome copies that differ between two populations
  nDiff = function(x, y){
    sum(mapply(function(a, b) sum(apply(a!=b, c(2, 3), any)),
               decoded(x, s$SP), decoded(y, s$SP)))
  }
  # A rate low enough that some individuals have no mutation, so that those
  # decoded are not numbered as they are in the population
  n = nHap()
  out = mutate(pop, mutRate=0.005, returnPos=TRUE, simParam=s$SP)
  pos = out[[2]]
  expect_true(length(unique(pos$individual))<pop@nInd)
  expect_false(all(seq_len(max(pos$individual)) %in% pos$individual))
  nCopy = nrow(unique(pos[, c("individual", "chromosome", "haplotype")]))
  expect_identical(nHap()-n, nCopy)
  expect_identical(nDiff(out[[1]], pop), nCopy)
  # Individuals given out of order
  n = nHap()
  e = editGenome(pop, ind=c(9, 2, 5), chr=c(3, 1), segSites=c(4, 18),
                 allele=c(1, 0), simParam=s$SP)
  expect_true(nHap()>n)
  expect_identical(nDiff(e, pop), nHap()-n)
  expect_true(all(pullSegSiteGeno(e[c(2, 5, 9)], chr=3,
                                  simParam=s$SP)[, 4]==2))
  expect_true(all(pullSegSiteGeno(e[c(2, 5, 9)], chr=1,
                                  simParam=s$SP)[, 18]==0))
  # Markers on some of the chromosomes only
  n = nHap()
  H = cbind(pullSegSiteHaplo(pop, chr=1, simParam=s$SP)[, 5, drop=FALSE],
            pullSegSiteHaplo(pop, chr=3, simParam=s$SP)[, 20, drop=FALSE])
  H[c(3, 8), 1] = 1L-H[c(3, 8), 1]
  H[24, 2] = 1L-H[24, 2]
  e = setMarkerHaplo(pop, H, simParam=s$SP)
  expect_identical(nHap()-n, 3L)
  expect_identical(nDiff(e, pop), 3L)
})

test_that("EDIT edited genomes survive pruning", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  m = mutate(pop, mutRate=0.05, simParam=s$SP)
  expect_false(identical(m@geno$key, pop@geno$key))
  kept = decoded(m, s$SP)
  s$SP$pruneGenomes(m)
  expect_identical(decoded(m, s$SP), kept)
  p = storePrivate(s$SP)
  # The founders' chunk is still needed for the copies left unmutated
  expect_true(sum(!is.na(p$.hapChunk)) <= length(p$.hapChunk))
  expect_error(decoded(pop[!(pop@geno$key %in% m@geno$key)], s$SP),
               "pruneGenomes")
  s$SP$pruneGenomes(m[1])
  expect_identical(decoded(m[1], s$SP),
                   lapply(kept, function(x) x[, , 1, drop=FALSE]))
})

# 11. Making genotypes dense ------------------------------------------------------

test_that("DENSE densifyPop gives the population dense storage would", {
  expectSameResults(function(SP, founderPop){
    pop = randCross(newPop(founderPop, simParam=SP), nCrosses=20,
                    simParam=SP)
    m = mutate(pop, mutRate=0.02, simParam=SP)
    multi = newMultiPop(pop[1:3], newMultiPop(m[4:6], m[7]))
    list(pop=densifyPop(pop, simParam=SP),
         m=densifyPop(m, simParam=SP),
         multi=densifyPop(multi, simParam=SP),
         empty=densifyPop(pop[integer()], simParam=SP))
  })
})

test_that("DENSE a population holding its own genotypes is returned as is", {
  d = storeSP("dense")
  pop = randCross(newPop(d$map, simParam=d$SP), nCrosses=5, simParam=d$SP)
  expect_identical(densifyPop(pop, simParam=d$SP), pop)
  multi = newMultiPop(pop, pop[1:2])
  expect_identical(densifyPop(multi, simParam=d$SP), multi)
})

test_that("DENSE a densified population stands on its own", {
  s = storeSP()
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=10,
                  simParam=s$SP)
  d = densifyPop(pop, simParam=s$SP)
  expect_false(AlphaSimR:::.isGenomeKeys(d@geno))
  expect_true(validObject(d))
  expect_identical(d@geno, decoded(pop, s$SP))
  geno = pullSegSiteGeno(pop, simParam=s$SP)
  # It is still readable once the store has dropped its genotypes
  s$SP$pruneGenomes(newEmptyPop(simParam=s$SP))
  expect_error(pullSegSiteGeno(pop, simParam=s$SP), "pruneGenomes")
  expect_identical(pullSegSiteGeno(d, simParam=s$SP), geno)
  # And it is merged with dense populations, not with keyed ones
  expect_identical(nInd(c(d, d)), 20L)
  expect_error(c(d, newPop(s$map, simParam=s$SP)), "cannot be merged")
  expect_error(densifyPop(s$map, simParam=s$SP), "Pop or a MultiPop")
})

# 12. Maps, chromosome sizes and founders ----------------------------------------

test_that("EDGE MaCS founders, sex-specific maps and crossover interference", {
  skip_on_cran()
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=20, nProgeny=2, simParam=SP)
    p2 = makeDH(p1[1:6], simParam=SP)
    p3 = makeDH(p1[7:9], useFemale=FALSE, simParam=SP)
    list(pop, p1, p2, p3, selectCross(p1, nInd=10, nCrosses=8,
                                      simParam=SP))
  }, founders=function(){
    runMacs(nInd=12, nChr=2, segSites=c(37, 101), nThreads=1L)
  }, setup=function(SP){
    SP$setRecombRatio(2)
    SP$v = 4
    SP$p = 0.2
  })
})

test_that("EDGE a genetic map that does not start at zero", {
  # Crossovers before the first locus change which chromosome a gamete
  # starts on, and are recorded at site 1
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=30, simParam=SP)
    list(pop, p1, makeDH(p1[1:10], simParam=SP),
         randCross(p1, nCrosses=20, simParam=SP))
  }, founders=function(){
    genMap = list(seq(0.6, 1.1, length.out=13),
                  seq(1.2, 2.9, length.out=30))
    genMap = lapply(seq_along(genMap), function(i){
      names(genMap[[i]]) = paste(i, seq_along(genMap[[i]]), sep="_")
      genMap[[i]]
    })
    haplo = lapply(genMap, function(m){
      matrix(sample(0:1, 16*length(m), replace=TRUE), nrow=16)
    })
    newMapPop(genMap, haplo)
  }, sexes="no", nQtlPerChr=5)
})

test_that("EDGE chromosomes of one locus and of sizes not a multiple of 8", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=20, simParam=SP)
    p2 = mutate(p1, mutRate=0.02, simParam=SP)
    list(pop, p1, p2, makeDH(p2[1:5], simParam=SP),
         randCross(p2, nCrosses=10, simParam=SP))
  }, nChr=4, segSites=c(1, 9, 16, 23), nQtlPerChr=c(1, 3, 4, 5))
})

test_that("EDGE inbred founders and founders from several populations", {
  expectSameModes(function(SP, founderPop){
    pop1 = newPop(founderPop, simParam=SP)
    other = quickHaplo(nInd=6, nChr=2, segSites=40, inbred=TRUE)
    pop2 = newPop(other, simParam=SP)
    # A population made from a population of the simulation shares its
    # genomes
    pop3 = newPop(pop1[c(2, 4)], simParam=SP)
    p1 = randCross(c(pop1, pop2, pop3), nCrosses=15, simParam=SP)
    list(pop1, pop2, pop3, p1, makeDH(p1[1:4], simParam=SP))
  }, founders=function(){
    quickHaplo(nInd=8, nChr=2, segSites=40, inbred=TRUE)
  })
})

test_that("EDGE results do not depend on the thread count", {
  skip_if(getNumThreads() < 2)
  # More than 64 individuals, so meiosis and decoding use several work
  # blocks; the founder run uses two threads and the dense run one
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=150, simParam=SP)
    p2 = makeDH(p1[1:80], simParam=SP)
    p3 = mutate(p2, mutRate=0.005, simParam=SP)
    list(pop, p1, p2, p3, self(p3[1:70], simParam=SP),
         randCross(p3, nCrosses=100, simParam=SP))
  }, nInd=40, founderThreads=2L)
})

test_that("EDGE populations made before resetPed are still crossed", {
  expectSameModes(function(SP, founderPop){
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=10, simParam=SP)
    SP$resetPed()
    p2 = randCross(p1, nCrosses=10, simParam=SP)
    list(pop, p1, p2, randCross(c(p1, p2), nCrosses=6, simParam=SP))
  })
})

# 13. Saving and resuming --------------------------------------------------------

test_that("SAVE a saved simulation is resumed from where it stopped", {
  s = storeSP()
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=20,
                  simParam=s$SP)
  file = tempfile(fileext=".rds")
  saveRDS(list(SP=s$SP, pop=pop), file)
  loaded = readRDS(file)
  unlink(file)
  SP2 = loaded$SP
  expect_identical(SP2$genoStorage, "founder")
  expect_identical(decoded(loaded$pop, SP2), decoded(pop, s$SP))

  # Both copies carry on alike from a seed, but each refuses the other's
  # new populations, since they hand out the same keys
  set.seed(12301)
  a = randCross(pop, nCrosses=10, simParam=s$SP)
  set.seed(12301)
  b = randCross(loaded$pop, nCrosses=10, simParam=SP2)
  expect_identical(decoded(b, SP2), decoded(a, s$SP))
  expect_identical(b@gv, a@gv)
  expect_error(decoded(a, SP2), "not made by this SimParam")
  expect_error(decoded(b, s$SP), "not made by this SimParam")

  # The loaded copy prunes and densifies as the original does
  SP2$pruneGenomes(b)
  expect_identical(densifyPop(b, simParam=SP2)@geno, decoded(a, s$SP))
  expect_error(decoded(loaded$pop, SP2), "pruneGenomes")
})

test_that("SAVE a densified population is saved and read on its own", {
  s = storeSP()
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=10,
                  simParam=s$SP)
  file = tempfile(fileext=".rds")
  saveRDS(densifyPop(pop, simParam=s$SP), file)
  d = readRDS(file)
  unlink(file)
  expect_false(AlphaSimR:::.isGenomeKeys(d@geno))
  expect_identical(d@geno, decoded(pop, s$SP))
})

test_that("SAVE functions given a MapPop store genotypes densely", {
  # pedigreeCross and hybridCross build a temporary SimParam for a MapPop
  # and return the genotypes it makes in a MapPop, which has to hold them
  # itself, whatever the default storage
  map = quickHaplo(nInd=4, nChr=1, segSites=10)
  SP = AlphaSimR:::mapSimParam(map, list(), 1L)
  expect_identical(SP$genoStorage, "dense")
})

# 14. Fixes from review -----------------------------------------------------------

test_that("REVIEW traits with separate male and female effects", {
  # Such a trait reads its own loci rather than the active QTL, so it has
  # to be renumbered with them. Its loci are chosen away from the first sites
  # so that renumbering moves them.
  run = function(genoStorage){
    set.seed(12401)
    founderPop = quickHaplo(nInd=10, nChr=2, segSites=40)
    SP = SimParam$new(founderPop, genoStorage=genoStorage)
    SP$nThreads = 1L
    SP$addTraitA(nQtlPerChr=4)
    SP$manAddTrait(new("Trait", nLoci=5L, lociPerChr=c(3L, 2L),
                       lociLoc=c(5L, 17L, 33L, 9L, 38L),
                       addEff=c(0.5, -1, 0.3, 0.8, -0.2),
                       addEffMale=c(-0.4, 0.6, 1, -0.7, 0.1),
                       intercept=1), varE=1)
    SP$setVarE(varE=c(1, 1))
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=15, simParam=SP)
    list(pop@gv, p1@gv, resetPop(p1, simParam=SP)@gv,
         pullQtlGeno(p1, trait=2, simParam=SP))
  }
  expect_identical(run("founder"), run("dense"))
})

test_that("REVIEW hybrids of keyed and dense parents are refused", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  dense = densifyPop(pop[4:6], simParam=s$SP)
  expect_error(hybridCross(pop[1:3], dense, returnHybridPop=TRUE,
                           simParam=s$SP),
               "cannot be crossed")
  expect_error(hybridCross(dense, pop[1:3], returnHybridPop=TRUE,
                           simParam=s$SP),
               "cannot be crossed")
})

test_that("REVIEW pruning refuses a foreign population sharing keys", {
  s = storeSP()
  other = storeSP()
  own = newPop(s$map, simParam=s$SP)
  foreign = newPop(other$map, simParam=other$SP)
  # The same keys, made by different SimParams
  expect_identical(foreign@geno$key, own@geno$key)
  expect_error(s$SP$pruneGenomes(own, foreign), "not made by this SimParam")
  expect_error(s$SP$pruneGenomes(foreign, own), "not made by this SimParam")
  # Nothing was pruned
  newPop(s$map, simParam=s$SP)
  expect_length(storeRecord(s$SP, 7L), 2L+3L*4L)
})

test_that("REVIEW pruning works with a dense population as founderPop", {
  s = storeSP()
  pop = randCross(newPop(s$map, simParam=s$SP), nCrosses=10,
                  simParam=s$SP)
  s$SP$founderPop = densifyPop(pop, simParam=s$SP)
  s$SP$pruneGenomes(pop[1:3])
  expect_error(decoded(pop[4], s$SP), "pruneGenomes")
  expect_identical(decoded(pop[1:3], s$SP),
                   lapply(s$SP$founderPop@geno,
                          function(x) x[, , 1:3, drop=FALSE]))
})

test_that("REVIEW a SimParam saved by an earlier version still works", {
  # A SimParam read back from a file saved by an earlier version keeps the
  # bindings it was saved with, so it has no genoStorage field. One is
  # built here from a copy of the class without that field.
  Legacy = R6::R6Class("SimParam",
    public=c(SimParam$public_fields,
             SimParam$public_methods[names(SimParam$public_methods)!="clone"]),
    private=c(SimParam$private_fields, SimParam$private_methods),
    active=SimParam$active[setdiff(names(SimParam$active), "genoStorage")],
    parent_env=SimParam$parent_env)
  run = function(gen){
    set.seed(12402)
    founderPop = quickHaplo(nInd=8, nChr=2, segSites=30)
    SP = gen$new(founderPop)
    SP$nThreads = 1L
    SP$setTrackRec(TRUE)
    SP$addTraitAD(nQtlPerChr=4, meanDD=0.2)
    SP$setVarE(h2=0.5)
    pop = newPop(founderPop, simParam=SP)
    p1 = randCross(pop, nCrosses=12, simParam=SP)
    p2 = makeDH(p1[1:4], simParam=SP)
    p3 = mergeGenome(p2[1:2], p2[3:4], cbind(1:2, 1:2), simParam=SP)
    p4 = reduceGenome(doubleGenome(p1[1:3], simParam=SP), simParam=SP)
    p5 = mutate(editGenome(p1, 1, 1, 3, 1L, simParam=SP), mutRate=0.02,
                simParam=SP)
    list(p1, p2, p3, p4, p5, resetPop(p1, simParam=SP),
         newEmptyPop(simParam=SP), pullSegSiteGeno(p5, simParam=SP))
  }
  legacy = run(Legacy)
  expect_null(Legacy$new(quickHaplo(nInd=2, nChr=1, segSites=5))$genoStorage)
  expect_identical(legacy, run(SimParam))
})
