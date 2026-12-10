context("recordBlocks")

# A SimParam keeps its record of individuals in blocks, so that adding to it
# does not copy all of it. See .appendBlock in R/misc.R. The blocks are never
# seen from outside, so the tests check that they read as one record would.

# 1. The blocks themselves -----------------------------------------------------

test_that("BLOCKS read as one long record whatever the sizes added", {
  set.seed(13001)
  sizes = list(rep(1, 100), rep(10, 30), 1:40, 40:1, c(500, rep(3, 60)),
               sample(1:50, 60, replace=TRUE))
  for(size in sizes){
    ints = list(integer())
    lists = list(list())
    mats = list(matrix(NA_integer_, nrow=0, ncol=3))
    allMat = mats[[1]]
    total = 0L
    for(n in size){
      x = total + seq_len(n)
      total = total + as.integer(n)
      ints = AlphaSimR:::.appendBlock(ints, x)
      lists = AlphaSimR:::.appendBlock(lists, as.list(x))
      m = cbind(a=x, b=-x, c=0L)
      rownames(m) = paste0("id", x)
      mats = AlphaSimR:::.appendBlock(mats, m)
      allMat = rbind(allMat, m)
      # Each block is more than twice as long as the next
      len = lengths(ints)
      expect_true(all(len[-length(len)] > 2*len[-1]))
      i = sample(total, 7, replace=TRUE)
      expect_identical(AlphaSimR:::.getRecords(ints, i), i)
      expect_identical(AlphaSimR:::.getRecords(lists, i), as.list(i))
    }
    expect_identical(AlphaSimR:::.countRecords(ints), total)
    expect_identical(AlphaSimR:::.countRecords(mats), total)
    expect_identical(AlphaSimR:::.getRecords(ints, seq_len(total)),
                     seq_len(total))
    expect_identical(AlphaSimR:::.getRecords(ints, integer()), integer())
    expect_identical(AlphaSimR:::.joinBlocks(ints), list(seq_len(total)))
    expect_identical(AlphaSimR:::.joinBlocks(lists),
                     list(as.list(seq_len(total))))
    expect_identical(AlphaSimR:::.joinBlocks(mats), list(allMat))
  }
})

test_that("BLOCKS keep missing records missing", {
  # pruneGenomes sets a genome it removes to NULL
  blocks = list(list(1L, NULL, 3L, NULL, 5L), list(NULL, 7L))
  expect_identical(AlphaSimR:::.getRecords(blocks, c(6L, 2L, 7L, 1L)),
                   list(NULL, NULL, 7L, 1L))
})

# 2. The records of a simulation ------------------------------------------------

# Makes many small populations after a large one, which leaves several blocks.
# reader is called after each is made.
blockSim = function(genoStorage="dense", reader=function(SP, pop) NULL){
  set.seed(13002)
  founderPop = quickHaplo(nInd=6, nChr=2, segSites=30)
  SP = SimParam$new(founderPop, genoStorage=genoStorage)
  SP$nThreads = 1L
  SP$setTrackRec(TRUE)
  pop = newPop(founderPop, simParam=SP)
  pop = randCross(pop, 100, simParam=SP)
  pops = list(pop)
  for(i in 1:15){
    pop = randCross(pop, 1 + i%%4, simParam=SP)
    pop = c(pop, makeDH(pops[[1]][i], simParam=SP),
            self(pops[[1]][i], nGen=2, simParam=SP))
    pops[[i+1L]] = pop
    reader(SP, pop)
  }
  list(SP=SP, pops=pops, founderPop=founderPop)
}

blockPrivate = function(SP) SP$.__enclos_env__$private

test_that("RECORDS are the same read after every cross or only at the end", {
  for(genoStorage in c("dense", "founder")){
    often = blockSim(genoStorage, function(SP, pop){
      invisible(SP$pedigree)
      invisible(SP$recHist)
      invisible(pullIbdHaplo(pop, simParam=SP))
    })
    once = blockSim(genoStorage)
    # The second run does have several blocks to join
    for(field in c(".pedigree", ".recHist", ".isFounder")){
      expect_gt(length(blockPrivate(once$SP)[[field]]), 1L)
    }
    ibd = function(x) lapply(x$pops, pullIbdHaplo, simParam=x$SP)
    expect_identical(ibd(once), ibd(often))
    expect_identical(once$SP$pedigree, often$SP$pedigree)
    expect_identical(once$SP$recHist, often$SP$recHist)
    expect_identical(nrow(once$SP$pedigree), once$SP$lastId)
    expect_identical(length(once$SP$recHist), once$SP$lastId)
    expect_identical(names(once$SP$recHist), rownames(once$SP$pedigree))
  }
})

test_that("RECORDS survive copying and saving a SimParam", {
  x = blockSim("founder")
  geno = lapply(x$pops, pullSegSiteGeno, simParam=x$SP)
  copies = list(x$SP$clone(deep=TRUE), unserialize(serialize(x$SP, NULL)))
  for(SP in copies){
    expect_gt(length(blockPrivate(SP)$.genomes), 1L)
    expect_identical(lapply(x$pops, pullSegSiteGeno, simParam=SP), geno)
    # Individuals added to the copy are not added to the original
    before = x$SP$lastId
    randCross(x$pops[[1]], 5, simParam=SP)
    expect_identical(nrow(SP$pedigree), before+5L)
    expect_identical(nrow(x$SP$pedigree), before)
    expect_identical(SP$pedigree[seq_len(before),], x$SP$pedigree)
  }
})

test_that("RECORDS are cut back by resetPed while in several blocks", {
  x = blockSim()
  ped = x$SP$clone()$pedigree
  hist = x$SP$clone()$recHist
  last = x$pops[[10]]@iid[1]
  expect_gt(length(blockPrivate(x$SP)$.pedigree), 1L)
  x$SP$resetPed(last)
  expect_identical(x$SP$pedigree, ped[seq_len(last),])
  expect_identical(x$SP$recHist, hist[seq_len(last)])
  # The iids are used again, for individuals with records of their own
  pop = self(x$pops[[1]][1:3], simParam=x$SP)
  expect_identical(pop@iid, last + 1:3)
  H = pullSegSiteHaplo(x$founderPop)
  ibd = pullIbdHaplo(pop, simParam=x$SP)
  expect_equal(c(pullSegSiteHaplo(pop, simParam=x$SP)),
               c(H[cbind(c(ibd), c(col(ibd)))]))
})

test_that("RECORDS are pruned by pruneGenomes while in several blocks", {
  x = blockSim("founder")
  keep = c(1, 8, 16)
  geno = lapply(x$pops[keep], pullSegSiteGeno, simParam=x$SP)
  expect_gt(length(blockPrivate(x$SP)$.genomes), 1L)
  x$SP$pruneGenomes(x$pops[[1]], x$pops[[8]], x$pops[[16]])
  expect_identical(lapply(x$pops[keep], pullSegSiteGeno, simParam=x$SP), geno)
  gone = x$pops[[5]]
  gone = gone[!(gone@iid %in% unlist(lapply(x$pops[keep], function(p) p@iid)))]
  expect_error(pullSegSiteGeno(gone, simParam=x$SP), "pruneGenomes")
  # More can be made, and pruned genomes stay gone
  pop = randCross(x$pops[[16]], 3, simParam=x$SP)
  expect_identical(dim(pullSegSiteGeno(pop, simParam=x$SP)), c(3L, 60L))
  expect_error(pullSegSiteGeno(gone, simParam=x$SP), "pruneGenomes")
})

test_that("RECORDS of IBD are not replaced by fewer founder haplotypes than individuals", {
  # setFounderHap given fewer haplotypes than there are individuals would
  # leave the rest with no record to work from, so it is refused
  x = blockSim()
  hapMap = lapply(1:2, function(i)
    rep(list(list(matrix(c(i, 1L), 1, 2), matrix(c(i, 1L), 1, 2))), 2))
  expect_error(x$SP$setFounderHap(hapMap), "after the 2 founders")
})
