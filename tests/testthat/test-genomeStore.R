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

# Reads one chromosome copy of one genome from the store, in the layout of
# a population's geno slot, for genomes whose every chromosome copy is a
# single segment, as a founder's is. It stands in for the decoder until
# that is built, and reads the store's fields directly so that it checks
# their layout.
storeCopy = function(SP, key, chr, copy){
  p = storePrivate(SP)
  rec = p$.genomes[[key]]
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

test_that("VALIDITY code expecting genotypes fails on keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  expect_error(pullSegSiteGeno(pop, simParam=s$SP))
})

# 4. Checking keys against the SimParam -----------------------------------------

test_that("CHECK genomes returns the records of its own keys", {
  s = storeSP()
  pop = newPop(s$map, simParam=s$SP)
  rec = s$SP$genomes(pop@geno$key, pop@geno$tag)
  expect_length(rec, 6L)
  expect_identical(rec[[1]], storePrivate(s$SP)$.genomes[[1]])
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
