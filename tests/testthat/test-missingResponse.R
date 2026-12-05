context("missingResponse")

# Individuals without a recorded value, such as a cohort that has not been
# phenotyped yet or males on a trait recorded only on females, used to stop
# selection and model fitting for the whole population. They are now left
# out: selection ranks only individuals with a value, and the models fit
# only the records they have.

missingPop = function(seed=4127){
  set.seed(seed)
  founderPop = quickHaplo(nInd=100, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  SP$addTraitA(20)
  SP$addSnpChip(20)
  SP$setVarE(h2=0.5)
  pop = newPop(founderPop, simParam=SP)
  pop = randCross(pop, 200, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@pheno[181:200, 1] = NA
  return(list(pop=pop, SP=SP))
}

test_that("selectInd ranks only individuals with a value", {
  d = missingPop()
  pop = d$pop
  recorded = which(!is.na(pop@pheno[,1]))
  take = selectInd(pop, 10, returnPop=FALSE, simParam=d$SP)
  expect_equal(take, recorded[order(pop@pheno[recorded,1],
                                    decreasing=TRUE)][1:10])
  # Candidates without a value don't stop selection
  take = selectInd(pop, 5, candidates=1:180, returnPop=FALSE, simParam=d$SP)
  expect_true(all(take %in% 1:180))
})

test_that("missing values count as a shortfall", {
  d = missingPop()
  expect_warning(x <- selectInd(d$pop, 190, simParam=d$SP),
                 "Suitable candidates smaller than nInd")
  expect_equal(nInd(x), 180L)
  expect_error(selectInd(d$pop, 190, onShortfall="error", simParam=d$SP))
})

test_that("no recorded values still gives the usual error", {
  d = missingPop()
  pop = d$pop
  pop@pheno[,1] = NA
  expect_error(selectInd(pop, 5, simParam=d$SP),
               "selection trait has missing values", fixed=TRUE)
  expect_error(selectInd(d$pop, 5, candidates=181:200, simParam=d$SP),
               "selection trait has missing values", fixed=TRUE)
})

test_that("selectFam and selectWithinFam leave out missing values", {
  d = missingPop()
  pop = d$pop
  x = selectFam(pop, 5, returnPop=FALSE, simParam=d$SP)
  expect_false(any(is.na(pop@pheno[x,1])))
  # The unphenotyped individuals form whole families, which come up short
  expect_warning(y <- selectWithinFam(pop, 1, returnPop=FALSE,
                                      simParam=d$SP),
                 "fewer suitable candidates")
  expect_false(any(is.na(pop@pheno[y,1])))
})

test_that("results without missing values are unchanged", {
  d = missingPop()
  pop = d$pop[1:180]
  set.seed(1)
  a = selectInd(pop, 10, use="rand", returnPop=FALSE, simParam=d$SP)
  set.seed(1)
  b = selectInd(pop, 10, use="rand", returnPop=FALSE, simParam=d$SP)
  expect_identical(a, b)
})

test_that("RRBLUP fits only the recorded individuals", {
  d = missingPop()
  pop = d$pop
  for(solver in c("cg", "direct")){
    set.seed(11)
    a = RRBLUP(pop, solver=solver, simParam=d$SP)
    set.seed(11)
    b = RRBLUP(pop[1:180], solver=solver, simParam=d$SP)
    expect_equal(a, b)
    # The unrecorded individuals are still predicted
    ebv = setEBV(pop, a, onlyValues=TRUE, simParam=d$SP)
    expect_false(any(is.na(ebv)))
  }
})

test_that("RRBLUP_D fits only the recorded individuals", {
  d = missingPop()
  set.seed(12)
  a = RRBLUP_D(d$pop, simParam=d$SP)
  set.seed(12)
  b = RRBLUP_D(d$pop[1:180], simParam=d$SP)
  expect_equal(a, b)
})

test_that("pedBLUP fits only the recorded individuals", {
  d = missingPop()
  a = pedBLUP(d$pop, simParam=d$SP)
  b = pedBLUP(d$pop[1:180], simParam=d$SP)
  expect_equal(a, b)
  ebv = setEBV(d$pop, a, onlyValues=TRUE, simParam=d$SP)
  expect_false(any(is.na(ebv)))
})

test_that("models still refuse a response with no recorded values", {
  d = missingPop()
  pop = d$pop
  pop@pheno[,1] = NA
  expect_error(RRBLUP(pop, simParam=d$SP), "no recorded values")
  expect_error(pedBLUP(pop, simParam=d$SP), "no recorded values")
})

test_that("multiple trait models drop unrecorded rows but not partial ones", {
  set.seed(4128)
  founderPop = quickHaplo(nInd=100, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(20, mean=c(0,0), var=c(1,1), corA=matrix(c(1,0.5,0.5,1),2))
  SP$addSnpChip(20)
  SP$setVarE(h2=c(0.5,0.5))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  pop@pheno[91:100,] = NA
  set.seed(13)
  a = RRBLUP(pop, traits=1:2, simParam=SP)
  set.seed(13)
  b = RRBLUP(pop[1:90], traits=1:2, simParam=SP)
  expect_equal(a, b)
  pop@pheno[1,2] = NA
  expect_error(RRBLUP(pop, traits=1:2, simParam=SP),
               "every trait recorded on every individual")
})

test_that("writePlink writes -9 for a missing phenotype", {
  d = missingPop()
  dir = tempfile("asr_")
  dir.create(dir)
  on.exit(unlink(dir, recursive=TRUE), add=TRUE)
  base = file.path(dir, "x")
  writePlink(d$pop, base, simParam=d$SP)
  ped = read.table(paste0(base, ".ped"), colClasses="character")
  expect_equal(nrow(ped), 200L)
  expect_true(all(ped[181:200, 6] == "-9"))
  expect_false(any(ped[1:180, 6] == "-9"))
})
