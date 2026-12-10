context("errorMessages")

# Input checks name the argument at fault rather than repeating the failed
# condition. These tests cover a representative set of them, one or two
# from each kind of function.

errSP = function(){
  founderPop = quickHaplo(nInd=10, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  list(founderPop=founderPop, SP=SP)
}

test_that("SimParam setup checks say what is wrong", {
  d = errSP()
  expect_error(SimParam$new(matrix(0)), "founderPop must be a MapPop")
  expect_error(d$SP$setTrackPed("yes"), "isTrackPed must be TRUE or FALSE")
  expect_error(d$SP$addTraitA(5, mean=c(0,0), var=1),
               "mean and var must have the same length")
  expect_error(d$SP$addTraitA(5, name=c("a","b")),
               "name must have one value per trait")
  expect_error(d$SP$addTraitAE(c(3,2), relAA=c(0.5,0.5)),
               "relAA must have one value per trait")
  expect_error(d$SP$addTraitAE(c(3,2)),
               "the total number of QTL must be even")
  expect_error(d$SP$setRecombRatio(0), "femaleRatio must be greater than 0")
})

test_that("missing marker names are listed", {
  d = errSP()
  expect_error(d$SP$addSnpChipByName(c("1_1","nope1","nope2")),
               "markers not found on the genetic map: nope1, nope2")
  expect_error(d$SP$importTrait(markerNames=paste0("x", 1:7),
                                addEff=rep(1,7)),
               "markerNames not found on the genetic map: x1, x2, x3, x4, x5 and 2 more")
  expect_error(d$SP$importTrait(markerNames=c("1_1","1_2"),
                                addEff=1),
               "addEff must have one row per marker in markerNames")
})

test_that("variance checks say which argument has the wrong length", {
  d = errSP()
  d$SP$addTraitA(5)
  expect_error(d$SP$setVarE(h2=c(0.5,0.5)),
               "h2 must have one value per trait")
  expect_error(d$SP$setVarE(varE=matrix(1, 2, 2)),
               "a varE matrix must have one row and one column per trait")
  expect_error(d$SP$removeTrait(3), "traits must be between 1 and nTraits")
})

test_that("import checks describe the problem with the data", {
  genMap = data.frame(id=letters[1:4], chr=c(1,1,2,2),
                      pos=c(0,0.5,0,0.5))
  geno = matrix(c(0,2,3,0, 2,0,0,2), nrow=2, byrow=TRUE,
                dimnames=list(NULL, letters[1:4]))
  expect_error(importInbredGeno(geno, genMap),
               "geno must be coded 0,1,2 or -1,0,1, but has values above 2")
  expect_error(importInbredGeno(geno*0, genMap, ped=c("a","a")),
               "ped must not contain duplicated ids")

  haplo = matrix(c(0,1,2,0, 1,0,0,1), nrow=2, byrow=TRUE,
                 dimnames=list(NULL, letters[1:4]))
  expect_error(importHaplo(haplo, genMap, ploidy=1L),
               "haplo must contain only 0 and 1")

  founderPop = quickHaplo(nInd=2, nChr=1, segSites=5)
  expect_error(sampleHaplo(founderPop, nInd=10, replace=FALSE),
               "too few haplotypes to sample without replacement")
})

test_that("population function checks name the argument", {
  d = errSP()
  d$SP$addTraitA(5)
  d$SP$addTraitA(5)
  d$SP$addSnpChip(5)
  pop = newPop(d$founderPop, simParam=d$SP)
  expect_error(editGenome(pop, ind=1, chr=1, segSites=1, allele=2,
                          simParam=d$SP),
               "allele must be 0 or 1")
  expect_error(editGenome(pop, ind=11, chr=1, segSites=1, allele=1,
                          simParam=d$SP),
               "ind must index individuals in pop")
  expect_error(setPhenoGCA(pop, testers=list(), simParam=d$SP),
               "testers must be a Pop")
  # RRBLUP2 is deprecated, which its warning says
  expect_error(suppressWarnings(RRBLUP2(pop, traits=1:2, use="gv",
                                        simParam=d$SP),
                                classes="deprecatedWarning"),
               "this model fits a single trait")
})

test_that("the deprecated EM solvers explain that marker matrices must match", {
  y = matrix(rnorm(10))
  X = matrix(1, 10, 1)
  M1 = matrix(rnorm(50), 10)
  M2 = matrix(rnorm(30), 10)
  expect_error(suppressWarnings(solveRRBLUP_EM2(y, X, M1, M2, 1, 1, 1,
                                                1e-4, 10, TRUE)),
               "as many columns as M1")
  expect_error(suppressWarnings(solveRRBLUP_EM3(y, X, M1, M1, M2, 1, 1, 1,
                                                1, 1e-4, 10, TRUE)),
               "as many columns as M1")
})

test_that("an empty population is reported as empty", {
  d = errSP()
  d$SP$addTraitA(5)
  d$SP$setVarE(h2=0.5)
  empty = newPop(d$founderPop, simParam=d$SP)[0]
  for(f in list(genParam, varA, bv)){
    expect_error(f(empty, simParam=d$SP), "pop has no individuals")
  }
  expect_error(varG(empty), "pop has no individuals")
  expect_error(varP(empty), "pop has no individuals")
  expect_error(randCross(empty, 5, simParam=d$SP), "more than 1 individual")
  # Selfing no individuals makes none, as making doubled haploids does
  expect_equal(nInd(self(empty, simParam=d$SP)), 0L)
  expect_equal(nInd(makeDH(empty, simParam=d$SP)), 0L)
})

test_that("functions that need a Pop refuse a MultiPop or a HybridPop", {
  founderPop = quickHaplo(nInd=20, nChr=1, segSites=20, inbred=TRUE)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5)
  SP$setVarE(h2=0.5)
  SP$addSnpChip(5)
  pop = newPop(founderPop, simParam=SP)
  mp = newMultiPop(a=pop[1:10], b=pop[11:20])
  hyb = hybridCross(pop[1:5], pop[6:10], returnHybridPop=TRUE, simParam=SP)

  expect_error(nInd(mp), "a MultiPop is not accepted")
  expect_error(randCross(mp, 4, simParam=SP), "a MultiPop is not accepted")
  expect_error(genParam(mp, simParam=SP), "a MultiPop is not accepted")
  expect_error(varA(mp, simParam=SP), "a MultiPop is not accepted")
  expect_error(RRBLUP(mp, simParam=SP), "a MultiPop is not accepted")
  expect_error(makeCross2(mp, pop, cbind(1, 1), simParam=SP),
               "a MultiPop is not accepted")
  expect_error(RRBLUP(hyb, simParam=SP), "a HybridPop is not accepted")
  expect_error(genParam(hyb, simParam=SP), "a HybridPop is not accepted")
  expect_error(randCross(hyb, 4, simParam=SP), "a HybridPop is not accepted")
  expect_error(self(hyb, simParam=SP), "a HybridPop is not accepted")
  expect_error(pullSnpGeno(hyb, simParam=SP), "a HybridPop is not accepted")
  expect_error(ebv(hyb), "a HybridPop is not accepted")
  expect_error(unnameMultiPop(hyb), "x must be a MultiPop")

  # The error names the function the user called
  err = tryCatch(genParam(mp, simParam=SP), error=function(e) e)
  expect_identical(deparse(conditionCall(err)[[1]]), "genParam")

  # Those that accept the classes still do
  expect_equal(nInd(hyb), 25L)
  expect_length(pullSnpGeno(mp, simParam=SP), 2L)
  expect_s4_class(self(mp, simParam=SP), "MultiPop")
  expect_type(calcGCA(hyb), "list")
})

test_that("a setting changed after individuals exist points to force", {
  d = errSP()
  pop = newPop(d$founderPop, simParam=d$SP)
  expect_error(d$SP$setSexes("yes_sys"), "force=TRUE")
  expect_error(d$SP$setSexes("yes_sys"), "resetPed")
  d$SP$setSexes("yes_sys", force=TRUE)
  expect_identical(d$SP$sexes, "yes_sys")
})

test_that("fastRRBLUP is defunct and names its replacement", {
  expect_error(fastRRBLUP(), "solver=\"cg\"", class="defunctError")
})
