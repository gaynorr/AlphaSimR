context("misc")

test_that("misc_and_miscPop", {
  founderPop = quickHaplo(nInd = 2, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10)
  popOrig = newPop(founderPop, simParam = SP)
  multiPop = newMultiPop(popOrig, popOrig)

  expect_equal(popOrig@misc, list())
  expect_equal(popOrig@miscPop, list())

  popSub = popOrig[1]
  expect_equal(popSub@misc, list())
  expect_equal(popSub@miscPop, list())

  pop = popOrig
  pop@misc$vec = rnorm(n = 2)
  pop@misc$mat = matrix(1:4, nrow = 2)
  pop@misc$mtP = popOrig # hmm, should this actually be multiple pop objects or one with multiple individuals?
  pop@misc$mtLP = list(popOrig, popOrig)
  pop@misc$mtMP = multiPop
  # setting these miscPop elements just as an example - we are not testing them below,
  # because they get dropped in most/all operations on a pop
  pop@miscPop$vec = sum(pop@misc$vec)
  pop@miscPop$af = colMeans(pullSegSiteGeno(pop, simParam = SP))
  pop@miscPop$mat = matrix(1:4, nrow = 2)

  popSub = pop[1]
  expect_equal(popSub@misc$vec, pop@misc$vec[1])
  expect_equal(popSub@misc$mat, pop@misc$mat[1, , drop = FALSE])
  expect_equal(popSub@misc$mtP, pop@misc$mtP[1])
  expect_equal(popSub@misc$mtLP, pop@misc$mtLP[1])
  expect_equal(popSub@misc$mtMP, pop@misc$mtMP[1])
  expect_equal(popSub@miscPop, list())

  popSub = pop[0]
  expect_equal(popSub@misc$vec, numeric(0))
  expect_equal(popSub@misc$mat, pop@misc$mat[0, , drop = FALSE])
  expect_equal(popSub@misc$mtP, newEmptyPop(simParam = SP))
  expect_equal(popSub@misc$mtLP, list())
  expect_equal(popSub@misc$mtMP, new("MultiPop", pops = list()))
  expect_equal(popSub@miscPop, list())

  popC = c(pop, pop)
  expect_equal(popC@misc$vec, c(pop@misc$vec, pop@misc$vec))
  expect_equal(popC@misc$mat, rbind(pop@misc$mat, pop@misc$mat))
  expect_equal(popC@misc$mtP, c(pop@misc$mtP, pop@misc$mtP))
  expect_equal(popC@misc$mtLP, c(pop@misc$mtLP, pop@misc$mtLP))
  expect_equal(popC@misc$mtMP, c(pop@misc$mtMP, pop@misc$mtMP))
  expect_equal(popC@miscPop, list())

  popC = c(pop, pop[1])
  expect_equal(popC@misc$vec, c(pop@misc$vec, pop@misc$vec[1]))
  expect_equal(popC@misc$mat, rbind(pop@misc$mat, pop@misc$mat[1, ]))
  expect_equal(popC@misc$mtP, c(pop@misc$mtP, pop@misc$mtP[1]))
  expect_equal(popC@misc$mtLP, c(pop@misc$mtLP, pop@misc$mtLP[1]))
  expect_equal(popC@misc$mtMP, c(pop@misc$mtMP, pop@misc$mtMP[1]))
  expect_equal(popC@miscPop, list())

  popA = popB = pop
  popA@misc = pop@misc[1]
  popB@misc = pop@misc[2]
  expect_warning(
    c(popA, popB)@misc,
    regexp = "misc element names do not match - setting misc to an empty list!"
  )

  popA@misc = pop@misc[1:2]
  popB@misc = pop@misc[2:1]
  expect_warning(
    c(popA, popB)@misc,
    regexp = "misc element names do not match - setting misc to an empty list!"
  )

  popA@misc = list()
  popB@misc = pop@misc[2:1]

  popList = list(popA, popB)
  expect_warning(
    c(popA, popB)@misc,
    regexp = "number of misc elements differs - setting misc to an empty list!"
  )

  popA@misc = pop@misc[2:1]
  popB@misc = list()
  expect_warning(
    c(popA, popB)@misc,
    regexp = "number of misc elements differs - setting misc to an empty list!"
  )
})

test_that("mutate", {
  founderPop = newMapPop(
    list(c(0, 0, 0)),
    list(matrix(c(0, 0, 0, 0, 0, 0), nrow = 2, ncol = 3))
  )
  SP = SimParam$new(founderPop = founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)
  hapBefore = pullSegSiteHaplo(pop, simParam = SP)
  pop = mutate(pop, mutRate = 0, simParam = SP)
  hapAfter = pullSegSiteHaplo(pop, simParam = SP)
  expect_true(sum(hapAfter - hapBefore) == 0)
  pop = mutate(pop, mutRate = 1, simParam = SP)
  hapAfter = pullSegSiteHaplo(pop, simParam = SP)
  expect_true(sum(hapAfter - hapBefore) == 6)
})

test_that("mutate is a generic that forwards what it cannot handle", {
  expect_true(isGeneric("mutate"))
  expect_true(existsMethod("mutate", "Pop"))
  expect_true(existsMethod("mutate", "ANY"))

  # A data.frame is not a population, so it goes to the next mutate on the
  # search path rather than to an error. The call is qualified because an
  # attached mutate would otherwise be found before the generic, which is
  # exactly the situation being modeled.
  other = new.env()
  assign("mutate", function(pop, ...) "forwarded", envir = other)
  attach(other, name = "testOtherMutate", warn.conflicts = FALSE)
  on.exit(detach("testOtherMutate"), add = TRUE)

  expect_equal(AlphaSimR::mutate(data.frame(x = 1)), "forwarded")

  # A population still reaches the Pop method while the other one is
  # attached, because dispatch happens inside the generic
  founderPop = quickHaplo(nInd = 2, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)
  expect_s4_class(AlphaSimR::mutate(pop, mutRate = 0, simParam = SP), "Pop")
})

test_that("mutate says so when there is nothing to forward to", {
  # Only meaningful when nothing else on the search path provides one
  hasOther = vapply(search(), function(w){
    !identical(w, "package:AlphaSimR") &&
      exists("mutate", envir = as.environment(w), inherits = FALSE)
  }, logical(1))
  skip_if(any(hasOther), "another mutate is attached")

  expect_error(AlphaSimR::mutate(data.frame(x = 1)), "expects a Pop")
})

test_that("NamedMapPop subsetting by id", {
  mapPop = quickHaplo(nInd=4, nChr=2, segSites=10)
  named = new("NamedMapPop",
              id=c("a","b","c","d"),
              mother=c("0","0","a","b"),
              father=c("0","0","b","a"),
              mapPop)

  # A single id
  expect_equal(named["c"]@id, "c")
  expect_equal(named["c"]@nInd, 1L)

  # Several ids, in the order given rather than the order stored
  sub = named[c("d","a")]
  expect_equal(sub@id, c("d","a"))
  expect_equal(sub@mother, c("b","0"))
  expect_equal(sub@father, c("a","0"))
  expect_equal(sub@nInd, 2L)

  # The genotypes follow the ids
  expect_equal(pullSegSiteGeno(sub),
               pullSegSiteGeno(named)[c("d","a"), , drop=FALSE])

  # Integer indexing is unchanged, and agrees with the ids
  expect_equal(pullSegSiteGeno(named[c(4,1)]), pullSegSiteGeno(sub))

  # A repeated id is a repeated individual, as it is for a Pop
  expect_equal(named[c("a","a")]@id, c("a","a"))

  # Unknown ids and out of range indices are both refused
  expect_error(named["z"], "invalid individuals")
  expect_error(named[c("a","z")], "invalid individuals")
  expect_error(named[5], "invalid individuals")

  # A MapPop carries no ids, so it stays index only
  expect_error(mapPop["a"])
})

test_that("DUPLICATE ids select every individual that carries them", {
  founderPop = quickHaplo(nInd=4, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5)
  SP$setVarE(h2=0.5)
  pop = newPop(founderPop, simParam=SP)
  # Combining a population with itself repeats every id
  twice = suppressWarnings(c(pop, pop))

  # Each id gives all of its individuals, in population order, and the ids
  # keep the order they are given in
  expect_identical(twice[c("2","1")]@iid, twice@iid[c(2,6,1,5)])
  expect_identical(twice[c("3","3")]@iid, twice@iid[c(3,7,3,7)])
  expect_error(twice[c("1","z")], "invalid individuals")

  # The same holds for candidates given by id
  expect_identical(sort(selectInd(twice, 8, use="rand", candidates="4",
                                  returnPop=FALSE, onShortfall="none",
                                  simParam=SP)),
                   c(4L,8L))

  # And for a NamedMapPop and a HybridPop
  named = new("NamedMapPop", id=c("a","b","a","c"),
              mother=rep("0",4), father=rep("0",4), founderPop)
  expect_identical(named[c("c","a")]@id, c("c","a","a"))
  expect_equal(pullSegSiteGeno(named[c("c","a")]),
               pullSegSiteGeno(named)[c(4,1,3), , drop=FALSE])
  hybrid = suppressWarnings(hybridCross(pop[1:2], pop[3:4],
                                        returnHybridPop=TRUE,
                                        simParam=SP))
  hybrid@id[3] = hybrid@id[1]
  expect_identical(hybrid[hybrid@id[1]]@gv, hybrid@gv[c(1,3), , drop=FALSE])
})

test_that("getSimParam returns a supplied SimParam and refuses anything else", {
  founderPop = quickHaplo(nInd = 2, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L

  # The same object, not a clone, so changes made through it reach the caller
  expect_identical(AlphaSimR:::getSimParam(SP), SP)

  expect_error(AlphaSimR:::getSimParam(list()),
               "simParam must be a SimParam object or NULL")
  expect_error(newPop(founderPop, simParam = "SP"),
               "simParam must be a SimParam object or NULL")
})

test_that("getSimParam falls back to a SimParam called SP in the global environment", {
  founderPop = quickHaplo(nInd = 2, nChr = 1, segSites = 10)
  globalSP = SimParam$new(founderPop)
  globalSP$nThreads = 1L

  hadSP = exists("SP", envir = .GlobalEnv, inherits = FALSE)
  if(hadSP) oldSP = get("SP", envir = .GlobalEnv)
  on.exit({if(hadSP) assign("SP", oldSP, envir = .GlobalEnv)
           else if(exists("SP", envir = .GlobalEnv, inherits = FALSE))
             rm("SP", envir = .GlobalEnv)}, add = TRUE)

  if(hadSP) rm("SP", envir = .GlobalEnv)
  expect_error(AlphaSimR:::getSimParam(), "there is no SimParam called SP")
  expect_error(newPop(founderPop), "there is no SimParam called SP")

  # An object called SP that is not a SimParam is not used
  assign("SP", "not a SimParam", envir = .GlobalEnv)
  expect_error(AlphaSimR:::getSimParam(NULL), "there is no SimParam called SP")

  assign("SP", globalSP, envir = .GlobalEnv)
  expect_identical(AlphaSimR:::getSimParam(), globalSP)
  expect_equal(newPop(founderPop)@nInd, 2L)
})

test_that("SUBSET populations take the genotypes R's own indexing would", {
  set.seed(179)
  # A chromosome of one byte, one that does not fill its last byte, and more
  for(ploidy in c(2L, 4L)){
    map = quickHaplo(nInd=9, nChr=3, segSites=c(3, 21, 40), ploidy=ploidy)
    SP = SimParam$new(map)
    SP$nThreads = 1L
    pops = list(new("RawPop", nInd=map@nInd, nChr=map@nChr, ploidy=map@ploidy,
                    nLoci=map@nLoci, geno=map@geno),
                map, newPop(map, simParam=SP))
    index = list(1, 4:6, c(9, 1, 5), c(2, 2, 2), -1, -(2:9), 2.9, c(0, 3),
                 integer(), 0, rep(c(TRUE, FALSE, FALSE), 3), TRUE, 1:9)
    for(pop in pops){
      for(i in index){
        sub = pop[i]
        expected = lapply(pop@geno, function(x) x[, , i, drop=FALSE])
        expect_identical(sub@geno, expected)
        expect_identical(sub@nInd, dim(expected[[1]])[3])
      }
      for(bad in list(10, -10, c(1, NA), rep(TRUE, 10), c(-1, 1))){
        expect_error(pop[bad])
      }
    }
  }
  # The population subset is left as it was
  before = unserialize(serialize(map@geno, NULL))
  sub = map[2:3]
  sub@geno[[1]][] = as.raw(0)
  expect_identical(map@geno, before)
})

test_that("SUBSET genotypes refuse individuals outside the population", {
  map = quickHaplo(nInd=3, nChr=1, segSites=10)
  expect_error(AlphaSimR:::subsetGeno(map@geno, 0L), "outside the population")
  expect_error(AlphaSimR:::subsetGeno(map@geno, 4L), "outside the population")
  expect_error(AlphaSimR:::subsetGeno(map@geno, NA_integer_),
               "outside the population")
})
