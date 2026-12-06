context("missingResponse")

# A missing value for the selection trait usually means that phenotypes
# were never set on part of a population, for example before it was merged
# with a phenotyped one, so by default it stops selection, model fitting and
# writePlink. The check covers only the individuals left after the sex and
# candidates filters, so an individual those filters exclude never needs a
# value. onMissing = "warning" or "none" instead leaves out individuals
# without a value, for simulations with a sex-limited trait or a cohort that
# has not been phenotyped yet.

# 200 individuals, each its own full-sib family, the last 20 unphenotyped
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

# A trait recorded only on females
sexLimitedPop = function(seed=4129){
  set.seed(seed)
  founderPop = quickHaplo(nInd=100, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setSexes("yes_sys")
  SP$addTraitA(20)
  SP$setVarE(h2=0.5)
  pop = newPop(founderPop, simParam=SP)
  pop = makeCross(pop, cbind(seq(1, 19, 2), seq(2, 20, 2)), nProgeny=10,
                  simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@pheno[pop@sex=="M", 1] = NA
  return(list(pop=pop, SP=SP))
}

# Ten full-sib families of ten. Two members of every family are
# unphenotyped, and so is all of the last family.
familyPop = function(seed=4130){
  set.seed(seed)
  founderPop = quickHaplo(nInd=20, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(20)
  SP$setVarE(h2=0.5)
  pop = newPop(founderPop, simParam=SP)
  pop = makeCross(pop, cbind(seq(1, 19, 2), seq(2, 20, 2)), nProgeny=10,
                  simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@pheno[(seq_len(100) %% 10) %in% c(1, 2), 1] = NA
  pop@pheno[91:100, 1] = NA
  return(list(pop=pop, SP=SP))
}

# ---------------------------------------------------------------------------
# PART 1  The default: a missing value is an error
# ---------------------------------------------------------------------------

test_that("DEFAULT a missing value among candidates stops selection", {
  d = missingPop()
  msg = "selection trait has missing values, phenotype may need to be set"
  expect_error(selectInd(d$pop, 5, simParam=d$SP), msg, fixed=TRUE)
  expect_error(selectFam(d$pop, 5, simParam=d$SP), msg, fixed=TRUE)
  expect_error(selectWithinFam(d$pop, 1, simParam=d$SP), msg, fixed=TRUE)
  expect_error(selectOP(d$pop, nInd=5, nSeeds=2, simParam=d$SP),
               msg, fixed=TRUE)
  expect_error(selectCross(d$pop, nInd=5, nCrosses=5, simParam=d$SP),
               msg, fixed=TRUE)
})

test_that("DEFAULT a missing value stops the models and writePlink", {
  d = missingPop()
  msg = "selection trait has missing values, phenotype may need to be set"
  expect_error(RRBLUP(d$pop, simParam=d$SP), msg, fixed=TRUE)
  expect_error(suppressWarnings(RRBLUP2(d$pop, simParam=d$SP)), msg,
               fixed=TRUE)
  expect_error(pedBLUP(d$pop, simParam=d$SP), msg, fixed=TRUE)
  base = file.path(tempdir(), "asr_missing_default")
  on.exit(unlink(paste0(base, c(".ped", ".map"))), add=TRUE)
  expect_error(writePlink(d$pop, base, simParam=d$SP), msg, fixed=TRUE)
})

test_that("INPUT onMissing must be error, warning or none", {
  d = missingPop()
  expect_error(selectInd(d$pop, 5, onMissing="drop", simParam=d$SP),
               "should be one of")
  expect_error(RRBLUP(d$pop, onMissing="drop", simParam=d$SP),
               "should be one of")
})

test_that("DEFAULT a population without missing values selects as before", {
  d = missingPop()
  pop = d$pop[1:180]
  a = selectInd(pop, 10, returnPop=FALSE, simParam=d$SP)
  expect_equal(a, order(pop@pheno[,1], decreasing=TRUE)[1:10])
  for(onMissing in c("warning", "none")){
    expect_identical(selectInd(pop, 10, returnPop=FALSE,
                               onMissing=onMissing, simParam=d$SP), a)
  }
})

# ---------------------------------------------------------------------------
# PART 2  The sex and candidates filters come first
# ---------------------------------------------------------------------------

test_that("FILTER candidates exclude individuals without a value", {
  d = missingPop()
  pop = d$pop
  take = selectInd(pop, 5, candidates=1:180, returnPop=FALSE, simParam=d$SP)
  expect_equal(take, order(pop@pheno[1:180,1], decreasing=TRUE)[1:5])
})

test_that("FILTER a trait recorded on one sex selects within that sex", {
  d = sexLimitedPop()
  pop = d$pop
  females = which(pop@sex=="F")
  take = selectInd(pop, 5, sex="F", returnPop=FALSE, simParam=d$SP)
  expect_equal(take,
               females[order(pop@pheno[females,1], decreasing=TRUE)][1:5])
  x = selectFam(pop, 2, sex="F", returnPop=FALSE, simParam=d$SP)
  expect_true(all(pop@sex[x]=="F"))
  x = selectWithinFam(pop, 2, sex="F", returnPop=FALSE, simParam=d$SP)
  expect_true(all(pop@sex[x]=="F"))
})

test_that("FILTER the sex without values cannot be ranked", {
  d = sexLimitedPop()
  expect_error(selectInd(d$pop, 5, sex="M", simParam=d$SP),
               "selection trait has missing values", fixed=TRUE)
  # Leaving out every candidate is still an error
  expect_error(selectInd(d$pop, 5, sex="M", onMissing="none",
                         simParam=d$SP),
               "none of the 50 individuals considered has a value")
  expect_error(selectCross(d$pop, nFemale=5, nMale=5, nCrosses=10,
                           onMissing="none", simParam=d$SP),
               "none of the 50 individuals considered has a value")
})

# ---------------------------------------------------------------------------
# PART 3  Leaving out individuals without a value
# ---------------------------------------------------------------------------

test_that("LEAVE selectInd ranks only individuals with a value", {
  d = missingPop()
  pop = d$pop
  recorded = which(!is.na(pop@pheno[,1]))
  expected = recorded[order(pop@pheno[recorded,1], decreasing=TRUE)][1:10]
  take = selectInd(pop, 10, returnPop=FALSE, onMissing="none",
                   simParam=d$SP)
  expect_equal(take, expected)
  expect_warning(take <- selectInd(pop, 10, returnPop=FALSE,
                                   onMissing="warning", simParam=d$SP),
                 "20 of 200 individuals considered have no value")
  expect_equal(take, expected)
  expect_silent(selectInd(pop, 10, onMissing="none", simParam=d$SP))
})

test_that("LEAVE individuals left out count as a shortfall", {
  d = missingPop()
  expect_warning(x <- selectInd(d$pop, 190, onMissing="none",
                                simParam=d$SP),
                 "Suitable candidates smaller than nInd")
  expect_equal(nInd(x), 180L)
  expect_error(selectInd(d$pop, 190, onMissing="none", onShortfall="error",
                         simParam=d$SP),
               "Only 180 suitable candidates")
})

test_that("LEAVE selectFam ranks families on the members with a value", {
  d = familyPop()
  pop = d$pop
  fam = paste(pop@mother, pop@father, sep="_")
  recorded = !is.na(pop@pheno[,1])
  means = tapply(pop@pheno[recorded,1], fam[recorded], mean)
  best = names(sort(means, decreasing=TRUE))[1:3]
  take = selectFam(pop, 3, returnPop=FALSE, onMissing="none",
                   simParam=d$SP)
  expect_equal(take, which(fam %in% best & recorded))
  # The unphenotyped family is not available
  expect_warning(selectFam(pop, 10, onMissing="none", simParam=d$SP),
                 "returning 9 families")
})

test_that("LEAVE selectWithinFam ranks within families on members with a value", {
  d = familyPop()
  pop = d$pop
  fam = paste(pop@mother, pop@father, sep="_")
  # The indices come back named by family
  take = unname(selectWithinFam(pop, 2, returnPop=FALSE, onMissing="none",
                                onShortfall="none", simParam=d$SP))
  expect_false(any(is.na(pop@pheno[take,1])))
  expect_equal(length(take), 18L)
  for(f in unique(fam[take])){
    members = which(fam==f & !is.na(pop@pheno[,1]))
    best = members[order(pop@pheno[members,1], decreasing=TRUE)][1:2]
    expect_equal(sort(take[fam[take]==f]), sort(best))
  }
})

test_that("LEAVE selectOP selects only plants with a value", {
  d = missingPop()
  pop = d$pop
  progeny = selectOP(pop, nInd=10, nSeeds=2, onMissing="none",
                     simParam=d$SP)
  recordedIds = pop@id[!is.na(pop@pheno[,1])]
  expect_true(all(progeny@mother %in% recordedIds))
})

test_that("LEAVE RRBLUP fits only the recorded individuals", {
  d = missingPop()
  pop = d$pop
  for(solver in c("cg", "direct")){
    set.seed(11)
    a = RRBLUP(pop, solver=solver, onMissing="none", simParam=d$SP)
    set.seed(11)
    b = RRBLUP(pop[1:180], solver=solver, simParam=d$SP)
    expect_equal(a, b)
    # The unrecorded individuals are still predicted
    ebv = setEBV(pop, a, onlyValues=TRUE, simParam=d$SP)
    expect_false(any(is.na(ebv)))
  }
  expect_warning(RRBLUP(pop, onMissing="warning", simParam=d$SP),
                 "20 of 200 individuals considered have no value")
})

test_that("LEAVE RRBLUP_D fits only the recorded individuals", {
  d = missingPop()
  set.seed(12)
  a = RRBLUP_D(d$pop, onMissing="none", simParam=d$SP)
  set.seed(12)
  b = RRBLUP_D(d$pop[1:180], simParam=d$SP)
  expect_equal(a, b)
})

test_that("LEAVE pedBLUP fits only the recorded individuals", {
  d = missingPop()
  a = pedBLUP(d$pop, onMissing="none", simParam=d$SP)
  b = pedBLUP(d$pop[1:180], simParam=d$SP)
  expect_equal(a, b)
  ebv = setEBV(d$pop, a, onlyValues=TRUE, simParam=d$SP)
  expect_false(any(is.na(ebv)))
})

test_that("LEAVE models still refuse a response with no recorded values", {
  d = missingPop()
  pop = d$pop
  pop@pheno[,1] = NA
  expect_error(RRBLUP(pop, onMissing="none", simParam=d$SP),
               "none of the 200 individuals considered has a value")
  expect_error(pedBLUP(pop, onMissing="none", simParam=d$SP),
               "none of the 200 individuals considered has a value")
})

test_that("LEAVE multiple trait models drop unrecorded rows but not partial ones", {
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
  a = RRBLUP(pop, traits=1:2, onMissing="none", simParam=SP)
  set.seed(13)
  b = RRBLUP(pop[1:90], traits=1:2, simParam=SP)
  expect_equal(a, b)
  pop@pheno[1,2] = NA
  expect_error(RRBLUP(pop, traits=1:2, onMissing="none", simParam=SP),
               "every trait recorded on every individual")
})

test_that("LEAVE an incomplete record stops every model on either solver", {
  set.seed(4131)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitAD(20, mean=c(0,0), var=c(1,1), meanDD=c(0,0),
                varDD=c(0.2,0.2), corA=diag(2), corDD=diag(2))
  SP$addSnpChip(20)
  SP$setVarE(h2=c(0.5,0.5))
  pop = randCross(newPop(founderPop, simParam=SP), 60, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@pheno[60,] = NA
  pop@pheno[1,2] = NA
  # The individual with nothing recorded is left out, but the one with a
  # single trait recorded can't be, whatever the solver
  for(model in c("RRBLUP", "RRBLUP_D", "RRBLUP_GCA", "RRBLUP_SCA")){
    for(solver in c("cg", "direct")){
      expect_error(get(model)(pop, traits=1:2, solver=solver,
                              onMissing="none", simParam=SP),
                   "every trait recorded on every individual",
                   info=paste(model, solver))
    }
  }
})

test_that("LEAVE writePlink writes -9 for a missing phenotype", {
  d = missingPop()
  dir = tempfile("asr_")
  dir.create(dir)
  on.exit(unlink(dir, recursive=TRUE), add=TRUE)
  base = file.path(dir, "x")
  writePlink(d$pop, base, onMissing="none", simParam=d$SP)
  ped = read.table(paste0(base, ".ped"), colClasses="character")
  expect_equal(nrow(ped), 200L)
  expect_true(all(ped[181:200, 6] == "-9"))
  expect_false(any(ped[1:180, 6] == "-9"))
  expect_warning(writePlink(d$pop, base, onMissing="warning",
                            simParam=d$SP),
                 "20 individuals have no value")
})

test_that("INPUT writePlink refuses a recorded value written as -9", {
  d = missingPop()
  pop = d$pop[1:180]
  pop@pheno[1,1] = -9
  base = file.path(tempdir(), "asr_missing_minus9")
  on.exit(unlink(paste0(base, c(".ped", ".map"))), add=TRUE)
  expect_error(writePlink(pop, base, simParam=d$SP),
               "a phenotype is written as -9")
})

# ---------------------------------------------------------------------------
# PART 4  Defaults set in the SimParam
# ---------------------------------------------------------------------------

test_that("SIMPARAM the settings default to warning and error and are validated", {
  d = missingPop()
  SP = d$SP
  expect_identical(SP$onShortfall, "warning")
  expect_identical(SP$onMissing, "error")
  # Braces make these assignments rather than named arguments
  expect_error({SP$onMissing = "drop"},
               "must be \"error\", \"warning\" or \"none\"", fixed=TRUE)
  expect_error({SP$onMissing = NA_character_}, "must be")
  expect_error({SP$onShortfall = c("none", "error")}, "must be")
  expect_error({SP$onShortfall = 1}, "must be")
  SP$onMissing = "none"
  SP$onShortfall = "error"
  expect_identical(SP$onMissing, "none")
  expect_identical(SP$onShortfall, "error")
})

test_that("SIMPARAM onMissing is used when the argument is NULL", {
  d = missingPop()
  pop = d$pop
  d$SP$onMissing = "none"
  recorded = which(!is.na(pop@pheno[,1]))
  expected = recorded[order(pop@pheno[recorded,1], decreasing=TRUE)][1:10]
  expect_equal(selectInd(pop, 10, returnPop=FALSE, simParam=d$SP), expected)
  set.seed(14)
  a = RRBLUP(pop, simParam=d$SP)
  set.seed(14)
  b = RRBLUP(pop[1:180], simParam=d$SP)
  expect_equal(a, b)
  expect_equal(pedBLUP(pop, simParam=d$SP), pedBLUP(pop[1:180], simParam=d$SP))
  # A value given in the call takes precedence
  expect_error(selectInd(pop, 10, onMissing="error", simParam=d$SP),
               "selection trait has missing values", fixed=TRUE)
  d$SP$onMissing = "warning"
  expect_warning(selectInd(pop, 10, simParam=d$SP), "have no value")
})

test_that("SIMPARAM onShortfall is used when the argument is NULL", {
  d = missingPop()
  pop = d$pop[1:180]
  d$SP$onShortfall = "error"
  expect_error(selectInd(pop, 190, simParam=d$SP),
               "Only 180 suitable candidates")
  expect_error(selectOC(pop, nInd=190, use="gv", simParam=d$SP),
               "Only 180 suitable candidates")
  expect_silent(selectInd(pop, 190, onShortfall="none", simParam=d$SP))
  d$SP$onShortfall = "none"
  expect_silent(x <- selectInd(pop, 190, simParam=d$SP))
  expect_equal(nInd(x), 180L)
})

test_that("SIMPARAM a SimParam saved without the settings uses the defaults", {
  d = missingPop()
  SP = d$SP
  # What a SimParam saved by an earlier version looks like from inside
  SP$.__enclos_env__$private$.onMissing = NULL
  SP$.__enclos_env__$private$.onShortfall = NULL
  expect_identical(SP$onMissing, "error")
  expect_identical(SP$onShortfall, "warning")
  # And from outside, when it has no such field at all
  expect_identical(AlphaSimR:::resolveOnMissing(NULL, list()), "error")
  expect_identical(AlphaSimR:::resolveShortfall(NULL, list()), "warning")
})
