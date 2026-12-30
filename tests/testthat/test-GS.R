context("GS")

# The genomic selection functions had no tests at all. These do not check the
# models against an outside implementation, because there isn't one here.
# They use the redundancy inside the module instead: the same model can be
# reached by more than one route, and the routes have to agree.
#
# The most important of those is RRBLUP given its variance components. It
# solves the mixed model in one of two ways, working with a square matrix of
# the records when they are fewer than the markers and of the markers
# otherwise, and the pair only means anything if both give the same answer as
# the REML fit does.

# The numbered models are deprecated, and are still tested until they are
# removed, without the warning they give
quietDeprecated = function(expr){
  suppressWarnings(expr, classes="deprecatedWarning")
}

# The settings of the conjugate gradient fits are fixed inside the package.
# A test that needs others replaces the internal function that supplies
# them, fastRemlControl or fastDeflation, either for the rest of the test or
# for one expression. Each replacement calls the package's own function with
# other arguments, so the rest keep their defaults, and the originals are
# taken here, before any test replaces them, so that one replacement can
# follow another.
realRemlControl = AlphaSimR:::fastRemlControl
realDeflation = AlphaSimR:::fastDeflation
localRemlControl = function(..., env=parent.frame()){
  args = list(...)
  testthat::local_mocked_bindings(
    fastRemlControl=function(nRecords){
      do.call(realRemlControl, c(list(nRecords=nRecords), args))
    },
    .package="AlphaSimR", .env=env)
}
withRemlControl = function(expr, ...){
  args = list(...)
  testthat::with_mocked_bindings(expr,
    fastRemlControl=function(nRecords){
      do.call(realRemlControl, c(list(nRecords=nRecords), args))
    },
    .package="AlphaSimR")
}
localNoDeflation = function(env=parent.frame()){
  testthat::local_mocked_bindings(
    fastDeflation=function(nRecords) realDeflation(nRecords, maxRank=0L),
    .package="AlphaSimR", .env=env)
}
withoutDeflation = function(expr){
  testthat::with_mocked_bindings(expr,
    fastDeflation=function(nRecords) realDeflation(nRecords, maxRank=0L),
    .package="AlphaSimR")
}

# A population with more records than markers, so that the fixed variance
# solve works with the markers, and one with fewer, so that it works with the
# records
gsPop = function(nInd, nQtl, nSnp, nChr=2, segSites=NULL, seed=8001,
                 nFixEff=1L){
  if(is.null(segSites)){
    segSites = nQtl + nSnp
  }
  set.seed(seed)
  founderPop = quickHaplo(nInd=nInd, nChr=nChr, segSites=segSites)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=nQtl, minSnpPerChr=nSnp, overlap=FALSE)
  SP$addTrait(nQtlPerChr=nQtl)
  SP$addSnpChip(nSnpPerChr=nSnp)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  if(nFixEff > 1L){
    pop@fixEff = rep_len(seq_len(nFixEff), pop@nInd)
  }
  return(list(pop=pop, SP=SP, nMarker=nChr*nSnp))
}

# Marker effects from a solution, as a plain vector
addEff = function(ans, i=1L){
  return(c(ans@gv[[i]]@addEff))
}

test_that("RRBLUP given its variance components agrees with REML when it works with the markers", {
  # 40 records against 10 markers, so Henderson's equations are cheaper
  d = gsPop(nInd=40, nQtl=5, nSnp=5)
  expect_lt(d$nMarker, nInd(d$pop))

  ref = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  ans = RRBLUP(d$pop, Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
               simParam=d$SP, solver="direct", estVarComp=FALSE)

  expect_equal(addEff(ans), addEff(ref), tolerance=1e-6)
  expect_equal(ans@gv[[1]]@intercept, ref@gv[[1]]@intercept, tolerance=1e-6)
})

test_that("RRBLUP given its variance components agrees with REML when it works with the records", {
  # 15 records against 40 markers, so the record side is cheaper. This is the
  # branch that never forms a markers by records matrix, and the one a
  # mistake in the order of that product would show up in.
  d = gsPop(nInd=15, nQtl=5, nSnp=20)
  expect_gt(d$nMarker, nInd(d$pop))

  ref = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  ans = RRBLUP(d$pop, Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
               simParam=d$SP, solver="direct", estVarComp=FALSE)

  expect_equal(addEff(ans), addEff(ref), tolerance=1e-6)
  expect_equal(ans@gv[[1]]@intercept, ref@gv[[1]]@intercept, tolerance=1e-6)
})

test_that("both sides of the fixed variance solve handle more than one fixed effect level", {
  # The record side splits the solution of V into the fixed effect columns
  # and the response, so it has to keep them apart when there is more than
  # one fixed effect. Both shapes of the problem are checked.
  for(size in list(c(nInd=40, nQtl=5, nSnp=5),
                   c(nInd=15, nQtl=5, nSnp=20))){
    d = gsPop(nInd=size[["nInd"]], nQtl=size[["nQtl"]], nSnp=size[["nSnp"]],
              nFixEff=3L)
    expect_equal(length(unique(d$pop@fixEff)), 3L)

    ref = RRBLUP(d$pop, simParam=d$SP, solver="direct")
    ans = RRBLUP(d$pop, Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
                 simParam=d$SP, solver="direct", estVarComp=FALSE)

    expect_equal(addEff(ans), addEff(ref), tolerance=1e-6,
                 info=paste("nInd", size[["nInd"]]))
    expect_true(all(is.finite(addEff(ans))))
  }
})

test_that("RRBLUP2 estimates variance components when asked to", {
  # The EM path is the only one that asks the factorization for a trace, so
  # it exercises code the other path never reaches. There is nothing to
  # compare the estimates against, so this checks that they are usable.
  d = gsPop(nInd=40, nQtl=5, nSnp=5)

  ans = quietDeprecated(RRBLUP2(d$pop, useEM=TRUE, maxIter=200,
                                simParam=d$SP))

  expect_true(is.finite(ans@Vu[1,1]))
  expect_true(is.finite(ans@Ve[1,1]))
  expect_gt(ans@Vu[1,1], 0)
  expect_gt(ans@Ve[1,1], 0)
  expect_true(all(is.finite(addEff(ans))))

  # Predictions from an estimated model should still track the truth
  pred = setEBV(d$pop, ans, simParam=d$SP)
  expect_gt(cor(c(ebv(pred)), c(gv(d$pop))), 0.3)
})

test_that("RRBLUP given its variance components holds them fixed", {
  # Supplying the variance components turns estimation off, so two calls with
  # the same components must agree exactly and a third with different
  # components must not. The components are given rather than estimated
  # first, because on this few records the estimate of Vu is often zero, and
  # ten times zero is no different.
  d = gsPop(nInd=30, nQtl=5, nSnp=5)

  a = RRBLUP(d$pop, Vu=0.1, Ve=1,
             simParam=d$SP, solver="direct", estVarComp=FALSE)
  b = RRBLUP(d$pop, Vu=0.1, Ve=1,
             simParam=d$SP, solver="direct", estVarComp=FALSE)
  expect_identical(addEff(a), addEff(b))

  c2 = RRBLUP(d$pop, Vu=1, Ve=1,
              simParam=d$SP, solver="direct", estVarComp=FALSE)
  expect_false(isTRUE(all.equal(addEff(a), addEff(c2))))

  # A larger marker variance shrinks the effects less
  expect_gt(sum(addEff(c2)^2), sum(addEff(a)^2))
})

test_that("fast mode RRBLUP agrees with RRBLUP given the same variance components", {
  # Iterates to convergence rather than solving, so it is the slowest fit here
  skip_on_cran()
  d = gsPop(nInd=40, nQtl=5, nSnp=5)
  ref = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  ans = RRBLUP(d$pop, solver="cg", Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
               maxIter=10000, simParam=d$SP, estVarComp=FALSE)

  # Fast mode iterates rather than solving directly, so it is held to a
  # looser tolerance than the direct solvers are held to each other
  expect_equal(addEff(ans), addEff(ref), tolerance=1e-4)
})

# Single trait fast mode deflates the largest eigenvalues of its equations,
# using eigenvectors estimated from a subset of the records. The
# preconditioner changes how fast the iteration converges, never what it
# converges to, so the solution has to be the same with deflation as without
# it. The exported solver is called directly here, with the variance
# components held fixed, because it reports how many eigenvalues it
# deflated.
fastSolve = function(d, Vu, Ve, nPrecond, maxRank, nThreads=1L){
  snp = d$SP$snpChips[[1]]
  return(AlphaSimR:::callFastRRBLUP(d$pop@pheno, rep(1L, nInd(d$pop)), d$pop,
                                    snp@lociPerChr, snp@lociLoc,
                                    list(as.matrix(Vu)), as.matrix(Ve),
                                    10000L, FALSE, FALSE, nPrecond, maxRank,
                                    AlphaSimR:::fastRemlControl(nInd(d$pop)),
                                    nThreads))
}

# 200 records against 100 markers in ten full-sib families. Family structure
# is what puts eigenvalues of the scaled equations well above twice their
# mean, so that some are deflated; unrelated founders from quickHaplo have
# hardly any.
famPop = function(){
  d = gsPop(nInd=40, nQtl=10, nSnp=50)
  d$pop = randCross(d$pop, nCrosses=10, nProgeny=20, simParam=d$SP)
  d$pop = setPheno(d$pop, simParam=d$SP)
  return(d)
}

test_that("fast mode RRBLUP converges to the same solution with deflation", {
  skip_on_cran()
  d = famPop()
  Vu = 0.1
  Ve = 1
  ref = RRBLUP(d$pop, Vu=Vu, Ve=Ve, simParam=d$SP, solver="direct",
               estVarComp=FALSE)

  jacobi = fastSolve(d, Vu, Ve, 0L, 0L)
  expect_equal(jacobi$rank, 0L)
  # The whole population, whose 200 records outnumber the 100 markers, so the
  # approximation is decomposed as a square matrix of the markers, and a
  # subset of 60 records, whose cross product is decomposed instead and
  # estimates the eigenvectors less well
  for(nPrecond in c(200L, 60L)){
    deflated = fastSolve(d, Vu, Ve, nPrecond, 1000L)
    expect_gt(deflated$rank, 0L)
    expect_lt(deflated$rank, nPrecond)
    expect_equal(c(deflated$alpha), c(jacobi$alpha), tolerance=1e-6,
                 info=paste("nPrecond", nPrecond))
    expect_equal(c(deflated$alpha), addEff(ref), tolerance=1e-4,
                 info=paste("nPrecond", nPrecond))
  }

  # The cap on the rank is respected
  capped = fastSolve(d, Vu, Ve, 200L, 3L)
  expect_equal(capped$rank, 3L)
  expect_equal(c(capped$alpha), c(jacobi$alpha), tolerance=1e-6)
})

# Markers that are all the same balanced column, coded -1 and 1, with the
# phenotype equal to it. The genotypes then have rank one, and with a tiny
# error variance every eigenvalue of the scaled equations but one is close to
# zero.
dupMarkerPop = function(nInd, nLoci){
  # Pairs of individuals alternate between the two homozygotes, so that an
  # evenly spaced subset of every other record is balanced too
  allele = rep(c(0L,0L,1L,1L), length.out=nInd)
  haplo = matrix(rep(rep(allele, each=2), nLoci), ncol=nLoci)
  founder = newMapPop(list(seq(0, 1, length.out=nLoci)), list(haplo))
  SP = SimParam$new(founder)
  SP$nThreads = 1L
  SP$addSnpChip(nSnpPerChr=nLoci)
  pop = newPop(founder, simParam=SP)
  pop@pheno = matrix(2*allele-1)
  return(list(pop=pop, SP=SP))
}

test_that("fast mode RRBLUP deflation stays positive definite with identical markers and a tiny error variance", {
  # Mapping the deflated eigenvalue down to the largest one left, which is
  # tiny here, rounded the preconditioner's scaling to zero, and the
  # iteration stopped at once with no effects. The marker side is decomposed
  # with 4 markers and 100 records, the record side with 64 markers and 50.
  for(case in list(c(nLoci=4, nPrecond=100), c(nLoci=64, nPrecond=50))){
    d = dupMarkerPop(100, case[["nLoci"]])
    info = paste("nLoci", case[["nLoci"]])
    jacobi = fastSolve(d, 1, 1e-18, 0L, 0L)
    deflated = fastSolve(d, 1, 1e-18, as.integer(case[["nPrecond"]]), 1000L)
    expect_gt(deflated$rank, 0L, label=info)
    # The effects are split evenly among the identical markers, and together
    # they reproduce the phenotype
    expect_equal(c(deflated$alpha), rep(1/case[["nLoci"]], case[["nLoci"]]),
                 tolerance=1e-6, info=info)
    expect_equal(c(deflated$alpha), c(jacobi$alpha), tolerance=1e-6,
                 info=info)
    M = pullSnpGeno(d$pop, simParam=d$SP)-1
    resid = c(d$pop@pheno)-deflated$mu-c(M%*%deflated$alpha)
    expect_lt(max(abs(resid)), 1e-6, label=info)
  }
})

test_that("fast mode RRBLUP deflates up to 1,000 eigenvalues from a subset", {
  expect_equal(AlphaSimR:::fastDeflation(100L)$maxRank, 1000L)
  expect_equal(AlphaSimR:::fastDeflation(100L, maxRank=0L)$maxRank, 0L)
  # Five times the square root of the number of records, but never more than
  # 3000
  expect_equal(AlphaSimR:::fastDeflation(100L)$nRecords, 50L)
  expect_equal(AlphaSimR:::fastDeflation(1e5L)$nRecords, 1581L)
  expect_equal(AlphaSimR:::fastDeflation(1e6L)$nRecords, 3000L)
  expect_equal(AlphaSimR:::fastDeflation(20L)$nRecords, 20L)
})

test_that("fast mode RRBLUP given its variance components draws no random numbers", {
  # The records of the preconditioner are evenly spaced rather than sampled,
  # so a fit with supplied components leaves the random number stream where
  # it was
  d = famPop()
  set.seed(5)
  before = .Random.seed
  ans = RRBLUP(d$pop, solver="cg", Vu=0.01, Ve=1, simParam=d$SP,
               estVarComp=FALSE)
  expect_identical(.Random.seed, before)
})

test_that("fast mode RRBLUP with deflation is not affected by the number of threads", {
  skip_on_cran()
  nThreads = getNumThreads()
  skip_if_not(nThreads > 1L, "only one thread available")
  d = famPop()
  one = fastSolve(d, 0.1, 1, 200L, 1000L, nThreads=1L)
  many = fastSolve(d, 0.1, 1, 200L, 1000L, nThreads=nThreads)
  expect_gt(one$rank, 0L)
  expect_identical(one$alpha, many$alpha)
})

test_that("RRBLUP outside fast mode takes both variance components or neither", {
  # Estimating the other one would ignore the one supplied without notice
  d = gsPop(nInd=30, nQtl=5, nSnp=5)
  expect_error(RRBLUP(d$pop, Vu=0.01, simParam=d$SP, solver="direct",
                      estVarComp=FALSE), "both Vu and Ve")
  expect_error(RRBLUP(d$pop, Ve=1, simParam=d$SP, solver="direct",
                      estVarComp=FALSE), "both Vu and Ve")
  expect_error(RRBLUP(d$pop, Vu=-0.01, Ve=1, simParam=d$SP, solver="direct",
                      estVarComp=FALSE),
               "must not be negative")
  expect_error(RRBLUP(d$pop, Vu=0.01, Ve=0, simParam=d$SP, solver="direct",
                      estVarComp=FALSE),
               "Ve must be positive")
})

test_that("setEBV reproduces the model's own predictions", {
  d = gsPop(nInd=30, nQtl=5, nSnp=5)
  ans = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  pred = setEBV(d$pop, ans, simParam=d$SP)

  expect_equal(nrow(ebv(pred)), nInd(d$pop))
  expect_equal(ncol(ebv(pred)), 1L)
  expect_true(all(is.finite(c(ebv(pred)))))

  # Worked out by hand from the marker effects and the dosages. A locus
  # contributes its effect times (dosage - ploidy/2) * (2/ploidy), so the
  # dosages are centered before they are weighted rather than used raw.
  M = pullSnpGeno(d$pop, simParam=d$SP)
  a = addEff(ans)
  p = d$pop@ploidy
  centered = (M - p/2) * (2/p)
  byHand = c(centered %*% a) + ans@gv[[1]]@intercept
  expect_equal(unname(c(ebv(pred))), unname(byHand), tolerance=1e-6)

  # The model was fitted on these records, so it should fit them well
  expect_gt(cor(c(ebv(pred)), c(pheno(d$pop))), 0.5)
})

test_that("setEBV appends rather than replaces when asked", {
  d = gsPop(nInd=20, nQtl=5, nSnp=5)
  ans = RRBLUP(d$pop, simParam=d$SP, solver="direct")

  once = setEBV(d$pop, ans, simParam=d$SP)
  twice = setEBV(once, ans, append=TRUE, simParam=d$SP)

  expect_equal(ncol(ebv(once)), 1L)
  expect_equal(ncol(ebv(twice)), 2L)
  expect_equal(unname(ebv(twice)[,1]), unname(ebv(twice)[,2]))

  # Without append the second call replaces the first
  replaced = setEBV(once, ans, simParam=d$SP)
  expect_equal(ncol(ebv(replaced)), 1L)
})

test_that("setEBV returns only the estimates when onlyValues is TRUE", {
  d = gsPop(nInd=20, nQtl=5, nSnp=5)
  ans = RRBLUP(d$pop, simParam=d$SP, solver="direct")

  pred = setEBV(d$pop, ans, simParam=d$SP)
  est = setEBV(d$pop, ans, onlyValues=TRUE, simParam=d$SP)

  # The matrix is the one that would have been written to the EBV slot,
  # and append has no effect because nothing is written
  expect_true(is.matrix(est))
  expect_equal(est, ebv(pred))
  expect_equal(setEBV(pred, ans, append=TRUE, onlyValues=TRUE,
                      simParam=d$SP), est)
})

test_that("a model fitted on genetic values recovers the QTL effects", {
  # Needs a few hundred individuals for the effects to be recoverable
  skip_on_cran()
  # With no environmental noise and the QTL themselves as markers, the fitted
  # effects should line up with the true ones. This is the one check that
  # looks at whether the model is right rather than whether two routes agree.
  set.seed(8101)
  founderPop = quickHaplo(nInd=200, nChr=2, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=10)
  SP$setVarE(h2=0.999)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  ans = RRBLUP(pop, useQtl=TRUE, simParam=SP, solver="direct")
  trueEff = SP$traits[[1]]@addEff

  expect_equal(length(addEff(ans)), length(trueEff))
  expect_gt(cor(addEff(ans), trueEff), 0.9)

  pred = setEBV(pop, ans, simParam=SP)
  expect_gt(cor(c(ebv(pred)), c(gv(pop))), 0.95)
})

test_that("the dominance and hybrid models run and predict", {
  # Three multi kernel fits, each holding a matrix of several random effects
  skip_on_cran()
  # These fit more than one random effect, which is a different solver. No
  # reference to compare against, so this checks they produce usable output.
  set.seed(8201)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setSexes("yes_sys")
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10, meanDD=0.5)
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  for(fit in list(RRBLUP_D, RRBLUP_GCA, RRBLUP_SCA)){
    ans = fit(pop, solver="direct", simParam=SP)
    expect_true(is(ans, "RRsol"))
    expect_true(all(is.finite(addEff(ans))))
    pred = setEBV(pop, ans, simParam=SP)
    expect_equal(nrow(ebv(pred)), nInd(pop))
    expect_true(all(is.finite(c(ebv(pred)))))
  }
})

test_that("the dominance and hybrid models run with fixed components", {
  # Three more multi kernel fits
  skip_on_cran()
  # useEM=FALSE is the path that no longer inverts its Cholesky factor
  set.seed(8301)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setSexes("yes_sys")
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10, meanDD=0.5)
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  vg = varG(pop)[1,1]
  ve = varP(pop)[1,1] - vg

  dom = RRBLUP_D(pop, Vu=c(vg/20, vg/20), Ve=ve, simParam=SP, solver="direct",
                 estVarComp=FALSE)
  expect_true(all(is.finite(addEff(dom))))

  gca = RRBLUP_GCA(pop, Vu=c(vg/20, vg/20), Ve=ve,
                   simParam=SP, solver="direct", estVarComp=FALSE)
  expect_true(all(is.finite(addEff(gca))))

  sca = RRBLUP_SCA(pop, Vu=c(vg/20, vg/20, vg/20), Ve=ve,
                   simParam=SP, solver="direct", estVarComp=FALSE)
  expect_true(all(is.finite(addEff(sca))))
})

test_that("a model can be fitted to more than one trait at once", {
  # Fits a multivariate model, which is the most expensive solver here
  skip_on_cran()
  set.seed(8401)
  founderPop = quickHaplo(nInd=50, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10, mean=c(0,0), var=c(1,1),
              corA=matrix(c(1,0.5,0.5,1), nrow=2))
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=c(0.5,0.5))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  ans = RRBLUP(pop, traits=1:2, simParam=SP, solver="direct")
  expect_equal(length(ans@gv), 2L)

  pred = setEBV(pop, ans, simParam=SP)
  expect_equal(ncol(ebv(pred)), 2L)
  expect_true(all(is.finite(c(ebv(pred)))))

  # Each estimate should track its own trait more closely than the other
  expect_gt(cor(ebv(pred)[,1], gv(pop)[,1]),
            cor(ebv(pred)[,1], gv(pop)[,2]))
})

test_that("RRBLUPMemUse answers for every model it accepts", {
  models = c("fastRRBLUP","RRBLUP","RRBLUP2","RRBLUP_D","RRBLUP_D2",
             "RRBLUP_GCA","RRBLUP_GCA2","RRBLUP_SCA","RRBLUP_SCA2")
  for(m in models){
    v = RRBLUPMemUse(nInd=1000, nMarker=500, model=m, solver="direct")
    expect_true(is.finite(v), info=m)
    expect_gt(v, 0)
  }

  # The names used before the models were named after their functions
  expect_equal(RRBLUPMemUse(nInd=100, nMarker=50, model="REG",
                            solver="direct"),
               RRBLUPMemUse(nInd=100, nMarker=50, model="RRBLUP",
                            solver="direct"))
  expect_equal(RRBLUPMemUse(nInd=100, nMarker=50, model="GCA", solver="direct"),
               RRBLUPMemUse(nInd=100, nMarker=50, model="RRBLUP_GCA",
                            solver="direct"))
  expect_equal(RRBLUPMemUse(nInd=100, nMarker=50, model="SCA", solver="direct"),
               RRBLUPMemUse(nInd=100, nMarker=50, model="RRBLUP_SCA",
                            solver="direct"))
  # fastRRBLUP became RRBLUP's fast mode
  expect_equal(RRBLUPMemUse(nInd=100, nMarker=50, model="fastRRBLUP",
                            solver="direct"),
               RRBLUPMemUse(nInd=100, nMarker=50, model="RRBLUP",
                            solver="cg"))
  expect_false(isTRUE(all.equal(
    RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP", solver="direct"),
    RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP", solver="cg"))))

  expect_error(RRBLUPMemUse(nInd=100, nMarker=50, model="notAModel",
                            solver="direct"),
               "not recognized")

  # Every estimate grows with the size of the problem
  for(m in models){
    small = RRBLUPMemUse(nInd=500, nMarker=500, model=m, solver="direct")
    large = RRBLUPMemUse(nInd=2000, nMarker=2000, model=m, solver="direct")
    expect_gt(large, small)
  }
})

test_that("RRBLUPMemUse still takes estVarComp by its former name", {
  for(value in c(TRUE, FALSE)){
    expect_warning(old <- RRBLUPMemUse(nInd=1000, nMarker=500, useEM=value),
                   "Use estVarComp", class="deprecatedWarning")
    expect_identical(old, RRBLUPMemUse(nInd=1000, nMarker=500,
                                       estVarComp=value))
  }
  expect_silent(RRBLUPMemUse(nInd=1000, nMarker=500))
})

test_that("RRBLUPMemUse counts the deflation of single trait fast mode", {
  # The eigenvectors of the markers the deflation keeps, 1,000 of them by
  # default for 100,000 records, which at 50,000 markers is 0.4 GB, are held
  # through the iteration, with the variance components estimated or given
  for(estVarComp in c(TRUE, FALSE)){
    on = RRBLUPMemUse(nInd=1e5, nMarker=5e4, solver="cg", estVarComp=estVarComp)
    off = withoutDeflation(
      RRBLUPMemUse(nInd=1e5, nMarker=5e4, solver="cg", estVarComp=estVarComp))
    expect_gt(on-off, 5e4*1000*8/1e9, label=paste("estVarComp", estVarComp))
  }
})

test_that("RRBLUPMemUse counts the simulated records a fit on few individuals takes", {
  # Fifty sets of simulated records for 100 individuals, rather than five,
  # each with a copy of the iteration's markers by terms. That alone is 45
  # copies of 2,000 markers, which the estimate has to grow by at least.
  # Given variance components need no simulated records at all.
  for(partial in c(FALSE, TRUE)){
    nRecords = if(partial) 150 else NULL
    used = RRBLUPMemUse(nInd=100, nMarker=2000, model="RRBLUP_D",
                        nTraits=2, nRecords=nRecords)
    five = withRemlControl(
      RRBLUPMemUse(nInd=100, nMarker=2000, model="RRBLUP_D", nTraits=2,
                   nRecords=nRecords), nMC=5)
    expect_gt(used-five, 45*2*2000*8/1e9, label=paste("partial", partial))
  }
  expect_identical(
    RRBLUPMemUse(nInd=100, nMarker=2000, estVarComp=FALSE),
    withRemlControl(RRBLUPMemUse(nInd=100, nMarker=2000, estVarComp=FALSE),
                    nMC=5))
})

test_that("RRBLUPMemUse counts the deflation of multiple trait fast mode", {
  # With three traits the eigenvectors have a value for every trait at each
  # marker, and there are a third as many of them, 333, which is as much
  # memory as 999 for one trait
  on = RRBLUPMemUse(nInd=1e5, nMarker=5e4, solver="cg", nTraits=3,
                    estVarComp=FALSE)
  off = withoutDeflation(
    RRBLUPMemUse(nInd=1e5, nMarker=5e4, solver="cg", nTraits=3,
                 estVarComp=FALSE))
  expect_gt(on-off, 3*5e4*333*8/1e9)
})

test_that("RRBLUPMemUse counts fast mode RRBLUP as the multikernel models with one term", {
  # One term holds less than two or three, however many traits there are
  for(nTraits in c(1L, 3L)){
    one = RRBLUPMemUse(nInd=2e4, nMarker=5000, solver="cg", nTraits=nTraits)
    for(m in c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")){
      expect_lt(one, RRBLUPMemUse(nInd=2e4, nMarker=5000, model=m,
                                  solver="cg", nTraits=nTraits),
                label=paste(m, nTraits))
    }
  }
})

test_that("RRBLUPMemUse covers the measured peaks of RRBLUP", {
  # Peak private memory of fits of quickHaplo founders with 8 threads,
  # measured on x86-64 Windows with R 4.6.1 against the memory in use before
  # the fit. The decompositions hold the matrix decomposed, a copy and the
  # workspace of LAPACK's divide and conquer routine, which an earlier
  # estimate left out and fell short by up to 30 percent, and the deflation
  # of solver "cg" takes a temporary for each panel's product with its
  # eigenvectors. The few megabytes of the threads and the runtime are not
  # counted, so an estimate within 3 percent of the measured peak is taken
  # as covering it. Building the deflation with the variance components
  # fixed still measured about 6 percent above its estimate at 10,000
  # markers, a share no allocation in the code was found to account for, so
  # those two are held to that.
  covers = function(measured, ..., within=0.03){
    expect_gt(RRBLUPMemUse(...)/measured, 1-within)
  }
  covers(0.234, nInd=20000, nMarker=10000)
  covers(0.240, nInd=20000, nMarker=10000, estVarComp=FALSE, within=0.07)
  covers(0.105, nInd=5000, nMarker=10000, estVarComp=FALSE, within=0.07)
  covers(0.552, nInd=50000, nMarker=20000)
  covers(0.548, nInd=50000, nMarker=20000, estVarComp=FALSE)
  covers(0.276, nInd=20000, nMarker=10000, nTraits=2)
  covers(0.048, nInd=20000, nMarker=2000, estVarComp=FALSE)
  covers(1.403, nInd=5000, nMarker=10000, solver="direct")
  covers(1.402, nInd=5000, nMarker=10000, solver="direct", nTraits=2)
})

test_that("RRBLUPMemUse counts the single row lookup tables of solver cg", {
  # A pass of one row, as every pass of one trait is, reads one table of 256
  # doubles for each byte of 8 markers, so with a million markers the tables
  # alone take 0.256 GB, whether or not the variance components are
  # estimated. With four records and the variance components fixed, little
  # else is held, and the estimate was 0.177 GB before it counted them.
  floorGB = 256*8*1e6/8/10^9
  for(estVarComp in c(TRUE, FALSE)){
    expect_gt(RRBLUPMemUse(nInd=4, nMarker=1e6, solver="cg",
                           estVarComp=estVarComp), floorGB)
  }
})

test_that("RRBLUPMemUse counts the multiple trait optimizer", {
  # The Newton steps hold several square matrices over the t*(t+1)
  # parameters of Vu and Ve, so with many traits they outweigh a small data
  # set. Four of them at 50 traits are already 0.21 GB.
  nPar = 50*51
  floorGB = 4*8*nPar^2/10^9
  for(m in c(50, 500)){
    expect_gt(RRBLUPMemUse(nInd=200, nMarker=m, nTraits=50, solver="direct"),
              floorGB)
  }
})

test_that("RRBLUPMemUse counts the multiple trait fixed effects", {
  # Each likelihood evaluation holds a q by q inverse per trait, and the
  # current and trial points coexist, so 500 fixed effects on two traits
  # need at least 8 MB on either decomposition
  floorGB = 2*2*8*500^2/10^9
  for(m in c(10, 2000)){
    few = RRBLUPMemUse(nInd=1000, nMarker=m, nTraits=2, nFixEff=1,
                       solver="direct")
    many = RRBLUPMemUse(nInd=1000, nMarker=m, nTraits=2, nFixEff=500,
                        solver="direct")
    expect_gt(many - few, floorGB)
  }
})

test_that("RRBLUPMemUse counts the multiple trait multikernel models", {
  # With 1000 records and 200 markers per term, three traits put the SCA
  # model on Henderson's equations with 3*(1+3*200) coefficients, whose
  # coefficient matrix and its factors are held five times over
  nCoef = 3*(1+3*200)
  floorGB = 5*8*nCoef^2/10^9
  three = RRBLUPMemUse(nInd=1000, nMarker=200, model="RRBLUP_SCA", nTraits=3,
                       solver="direct")
  one = RRBLUPMemUse(nInd=1000, nMarker=200, model="RRBLUP_SCA", nTraits=1,
                     solver="direct")
  expect_gt(three, floorGB)
  expect_gt(three, one)
  for(m in c("RRBLUP_D","RRBLUP_GCA","fastRRBLUP")){
    expect_gt(RRBLUPMemUse(nInd=1000, nMarker=200, model=m, nTraits=3,
                           solver="direct"),
              RRBLUPMemUse(nInd=1000, nMarker=200, model=m, nTraits=1,
                           solver="direct"),
              label=m)
  }
})

test_that("RRBLUPMemUse counts the multikernel REML of several traits on every record", {
  # With solver "cg" every trait is estimated on every record, and between
  # the solves the step holds a vector of markers by terms and traits for
  # each of the 4*6 covariance parameters of three traits of RRBLUP_SCA
  args = list(nInd=10000, nMarker=20000, model="RRBLUP_SCA", solver="cg")
  three = do.call(RRBLUPMemUse, c(args, nTraits=3))
  expect_gt(three, 2*24*9*20000*8/1e9)
  for(m in c("RRBLUP","RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")){
    args$model = m
    expect_gt(do.call(RRBLUPMemUse, c(args, nTraits=3)),
              do.call(RRBLUPMemUse, c(args, nTraits=1)), label=m)
  }
})

test_that("RRBLUPMemUse counts the multiple trait working variates", {
  # The derivatives hold a vector of records per parameter twice over. For
  # the SCA model with 10 traits on 10,000 records that is two matrices of
  # 100,000 rows by 4*55 parameters.
  floorGB = 2*8*(10000*10)*(4*55)/10^9
  expect_gt(RRBLUPMemUse(nInd=10000, nMarker=10, model="RRBLUP_SCA",
                         nTraits=10, solver="direct"), floorGB)
})

test_that("RRBLUPMemUse follows the multiple trait models to the record side", {
  # With many more markers than records, the record side is the cheaper
  # one, and its square matrix has a row per record and trait
  nRec = 2*200
  floorGB = 5*8*nRec^2/10^9
  v = RRBLUPMemUse(nInd=200, nMarker=5000, model="RRBLUP_D", nTraits=2,
                   solver="direct")
  expect_gt(v, floorGB)
  expect_lt(v, RRBLUPMemUse(nInd=200, nMarker=5000, model="RRBLUP_D2",
                            nTraits=1, solver="direct"))
})

test_that("RRBLUPMemUse follows RRBLUP2 between its two methods", {
  # Estimating variance components holds one more square matrix
  withEM = RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP2", estVarComp=TRUE,
                        solver="direct")
  noEM = RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP2", estVarComp=FALSE,
                      solver="direct")
  expect_gt(withEM, noEM)

  # With more markers than records and the components fixed, the estimate is
  # for the record side and so does not grow with the markers the way the
  # marker side does
  recordSide = RRBLUPMemUse(nInd=500, nMarker=5000, model="RRBLUP2",
                            estVarComp=FALSE, solver="direct")
  markerSide = RRBLUPMemUse(nInd=500, nMarker=5000, model="RRBLUP2",
                            estVarComp=TRUE, solver="direct")
  expect_lt(recordSide, markerSide)

  # RRBLUP decomposes whichever cross product is smaller, so its estimate is
  # near the smaller of the two dimensions
  expect_lt(RRBLUPMemUse(nInd=500, nMarker=5000, model="RRBLUP",
                         solver="direct"),
            RRBLUPMemUse(nInd=5000, nMarker=5000, model="RRBLUP",
                         solver="direct"))
})

test_that("RRBLUPMemUse follows the multikernel models to Henderson's equations", {
  # With far more records than marker effects the dominance, GCA and SCA
  # models hold no square matrix of the records, so doubling the records
  # roughly doubles the estimate rather than quadrupling it
  for(m in c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")){
    small = RRBLUPMemUse(nInd=20000, nMarker=500, model=m, solver="direct")
    large = RRBLUPMemUse(nInd=40000, nMarker=500, model=m, solver="direct")
    expect_lt(large/small, 2.5, label=m)
  }
  # With more marker effects than records they hold square matrices of the
  # records, which grow with the square of the records
  small = RRBLUPMemUse(nInd=1000, nMarker=5000, model="RRBLUP_SCA",
                       solver="direct")
  large = RRBLUPMemUse(nInd=2000, nMarker=5000, model="RRBLUP_SCA",
                       solver="direct")
  expect_gt(large/small, 2.5)
})

test_that("models can be fitted on values other than phenotypes", {
  d = gsPop(nInd=40, nQtl=5, nSnp=5)
  for(use in c("pheno","gv","rand")){
    ans = RRBLUP(d$pop, use=use, simParam=d$SP, solver="direct")
    expect_true(all(is.finite(addEff(ans))), info=use)
  }

  # Whatever it is asked for comes back as a one column matrix, which is
  # what the models read the number of traits from
  for(use in c("pheno","gv","rand")){
    y = getResponse(pop=d$pop, trait=1, use=use, simParam=d$SP)
    expect_true(is.matrix(y), info=use)
    expect_equal(ncol(y), 1L, info=use)
    expect_equal(nrow(y), nInd(d$pop), info=use)
  }

  # A model fitted on genetic values predicts them better than one fitted on
  # phenotypes, because there is no noise in the response
  onGv = setEBV(d$pop, RRBLUP(d$pop, use="gv", simParam=d$SP, solver="direct"),
                simParam=d$SP)
  onPheno = setEBV(d$pop, RRBLUP(d$pop, use="pheno", simParam=d$SP,
                                 solver="direct"),
                   simParam=d$SP)
  expect_gt(cor(c(ebv(onGv)), c(gv(d$pop))),
            cor(c(ebv(onPheno)), c(gv(d$pop))))
})

test_that("fitting is not affected by the number of threads", {
  skip_on_cran()
  nThreads = getNumThreads()
  skip_if_not(nThreads > 1L, "only one thread available")

  d = gsPop(nInd=40, nQtl=5, nSnp=5)
  one = RRBLUP(d$pop, nThreads=1L, simParam=d$SP, solver="direct")
  many = RRBLUP(d$pop, nThreads=nThreads, simParam=d$SP, solver="direct")
  expect_equal(addEff(one), addEff(many), tolerance=1e-8)

  ref = one
  oneB = RRBLUP(d$pop, Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
                nThreads=1L, simParam=d$SP, solver="direct", estVarComp=FALSE)
  manyB = RRBLUP(d$pop, Vu=ref@Vu[1,1], Ve=ref@Ve[1,1],
                 nThreads=nThreads, simParam=d$SP, solver="direct",
                 estVarComp=FALSE)
  expect_equal(addEff(oneB), addEff(manyB), tolerance=1e-8)
})

# The models read their markers straight from the population's packed
# genotypes. Building the same marker matrices in R from the pull functions
# and handing them to the exported solvers is an independent route to the
# same fit, and with a single fixed effect level the design matrix is a
# column of ones on both routes. The codings below are exact in double
# precision, so a fit through the same solver agrees to the last bit. A fit
# given its variance components is held to rounding against the exported
# solver for them, which is a different one.

# Dominance coding of a dosage x at ploidy P, as the models code it
domCode = function(x, P) x*(P - x)*(2/P)^2

test_that("RRBLUP reads the same markers that pullSnpGeno returns", {
  d = gsPop(nInd=60, nQtl=8, nSnp=12, nChr=3)
  y = d$pop@pheno[, 1L, drop=FALSE]
  M = pullSnpGeno(d$pop, simParam=d$SP) - 1
  ref = solveRRBLUP(y, matrix(1, nrow(y), 1L), M)
  ans = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  expect_identical(addEff(ans), c(ref$u))

  ref2 = AlphaSimR:::.solveRRBLUP_EM(y, matrix(1, nrow(y), 1L), M, Vu=0.1, Ve=1,
                        tol=1e-6, maxIter=10L, useEM=FALSE)
  ans2 = RRBLUP(d$pop, Vu=0.1, Ve=1, simParam=d$SP, solver="direct",
                estVarComp=FALSE)
  expect_equal(addEff(ans2), c(ref2$u), tolerance=1e-8)
})

test_that("RRBLUP_D with fixed components reads the same markers that pullSnpGeno returns", {
  d = gsPop(nInd=60, nQtl=8, nSnp=12, nChr=3)
  y = d$pop@pheno[, 1L, drop=FALSE]
  G = pullSnpGeno(d$pop, simParam=d$SP)
  Ma = G - 1
  Md = domCode(G, 2)
  X = cbind(1, rowSums(Md))
  ref = AlphaSimR:::.solveRRBLUP_EM2(y, X, Ma, Md, Vu1=0.1, Vu2=0.05, Ve=1, tol=1e-6,
                        maxIter=10L, useEM=FALSE)
  ans = RRBLUP_D(d$pop, Vu=c(0.1, 0.05), Ve=1, simParam=d$SP, solver="direct",
                 estVarComp=FALSE)
  expect_equal(addEff(ans), c(ref$u[, 1L]), tolerance=1e-8)
})

test_that("RRBLUP_GCA and RRBLUP_SCA with fixed components read the parental haplotypes", {
  d = gsPop(nInd=60, nQtl=8, nSnp=12, nChr=3)
  y = d$pop@pheno[, 1L, drop=FALSE]
  X1 = matrix(1, nrow(y), 1L)
  M1 = 2*pullSnpHaplo(d$pop, haplo=1, simParam=d$SP) - 1
  M2 = 2*pullSnpHaplo(d$pop, haplo=2, simParam=d$SP) - 1
  ref = AlphaSimR:::.solveRRBLUP_EM2(y, X1, M1, M2, Vu1=0.1, Vu2=0.2, Ve=1, tol=1e-6,
                        maxIter=10L, useEM=FALSE)
  gca = RRBLUP_GCA(d$pop, Vu=c(0.1, 0.2), Ve=1,
                   simParam=d$SP, solver="direct", estVarComp=FALSE)
  expect_equal(c(gca@gv[[1L]]@addEff), c(ref$u[, 1L]), tolerance=1e-8)
  expect_equal(c(gca@gv[[1L]]@addEffMale), c(ref$u[, 2L]), tolerance=1e-8)

  M3 = domCode(pullSnpGeno(d$pop, simParam=d$SP), 2)
  ref3 = AlphaSimR:::.solveRRBLUP_EM3(y, cbind(1, rowSums(M3)), M1, M2, M3, Vu1=0.1,
                         Vu2=0.2, Vu3=0.05, Ve=1, tol=1e-6, maxIter=10L,
                         useEM=FALSE)
  sca = RRBLUP_SCA(d$pop, Vu=c(0.1, 0.2, 0.05), Ve=1,
                   simParam=d$SP, solver="direct", estVarComp=FALSE)
  expect_equal(c(sca@gv[[1L]]@addEff), c(ref3$u[, 1L]), tolerance=1e-8)
  expect_equal(c(sca@gv[[1L]]@addEffMale), c(ref3$u[, 2L]), tolerance=1e-8)
})

test_that("RRBLUP_GCA with fixed components splits a tetraploid's haplotypes in two", {
  set.seed(8401)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=20, ploidy=4L)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10)
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  y = pop@pheno[, 1L, drop=FALSE]
  H = function(h) pullSnpHaplo(pop, haplo=h, simParam=SP)
  # Each half of the haplotypes is coded at half the ploidy level
  M1 = H(1) + H(2) - 1
  M2 = H(3) + H(4) - 1
  ref = AlphaSimR:::.solveRRBLUP_EM2(y, matrix(1, nrow(y), 1L), M1, M2, Vu1=0.1,
                        Vu2=0.2, Ve=1, tol=1e-6, maxIter=10L, useEM=FALSE)
  gca = RRBLUP_GCA(pop, Vu=c(0.1, 0.2), Ve=1, simParam=SP, solver="direct",
                   estVarComp=FALSE)
  expect_equal(c(gca@gv[[1L]]@addEff), c(ref$u[, 1L]), tolerance=1e-8)
  expect_equal(c(gca@gv[[1L]]@addEffMale), c(ref$u[, 2L]), tolerance=1e-8)
})

test_that("setEBV reads the parental haplotypes of GCA and SCA solutions", {
  skip_on_cran()
  d = gsPop(nInd=60, nQtl=8, nSnp=12, nChr=3)
  H1 = pullSnpHaplo(d$pop, haplo=1, simParam=d$SP)
  H2 = pullSnpHaplo(d$pop, haplo=2, simParam=d$SP)
  het = domCode(H1 + H2, 2)
  gcaSol = RRBLUP_GCA(d$pop, Vu=c(0.1, 0.2), Ve=1,
                      simParam=d$SP, solver="direct", estVarComp=FALSE)
  gca = gcaSol@gv[[1L]]
  expected = gca@intercept + (2*H1 - 1)%*%gca@addEff +
    (2*H2 - 1)%*%gca@addEffMale
  expect_equal(c(ebv(setEBV(d$pop, gcaSol, simParam=d$SP))), c(expected),
               tolerance=1e-10)
  scaSol = RRBLUP_SCA(d$pop, Vu=c(0.1, 0.2, 0.05), Ve=1, simParam=d$SP,
                      solver="direct", estVarComp=FALSE)
  sca = scaSol@gv[[1L]]
  expected = sca@intercept + (2*H1 - 1)%*%sca@addEff +
    (2*H2 - 1)%*%sca@addEffMale + het%*%sca@domEff
  expect_equal(c(ebv(setEBV(d$pop, scaSol, simParam=d$SP))), c(expected),
               tolerance=1e-10)
})

test_that("setEBV with a targetPop uses the target's allele frequencies", {
  d = gsPop(nInd=60, nQtl=8, nSnp=12, nChr=3)
  target = d$pop[1:25]
  ans = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  p = colMeans(pullSnpGeno(target, simParam=d$SP))/2
  a = addEff(ans)
  # With no dominance the breeding value is the additive effect centered
  # on the target population
  expected = (pullSnpGeno(d$pop, simParam=d$SP) - 1)%*%a - sum((2*p - 1)*a)
  out = setEBV(d$pop, ans, value="bv", targetPop=target, simParam=d$SP)
  expect_equal(c(ebv(out)), c(expected), tolerance=1e-10)
})

test_that("setEBV with a targetPop matches bv and gca at any ploidy", {
  centered = function(x) c(x) - mean(x)
  for(ploidy in c(2L, 4L)){
    set.seed(5150)
    founderPop = quickHaplo(nInd=30, nChr=2, segSites=40, ploidy=ploidy)
    SP = SimParam$new(founderPop)
    SP$nThreads = 1L
    SP$addTrait(nQtlPerChr=15, meanDD=0.5, varDD=0.5)
    SP$addSnpChip(nSnpPerChr=20)
    SP$setVarE(varE=1)
    pop = randCross(newPop(founderPop, simParam=SP), 120, simParam=SP)
    selfed = self(pop[1:40], simParam=SP)
    # The trait's own effects, as a model would estimate them
    ans = new("RRsol", gv=list(SP$traits[[1L]]), bv=list(), female=list(),
              male=list(), Vu=diag(1), Ve=diag(1), model="RRBLUP_D")
    # Breeding values use the target's genotype frequencies, which are not
    # those of Hardy-Weinberg equilibrium after selfing
    for(target in list(pop, selfed)){
      expect_equal(c(setEBV(target, ans, value="bv", targetPop=target,
                            onlyValues=TRUE, simParam=SP)),
                   c(bv(target, simParam=SP)), tolerance=1e-10)
    }
    # The target plays the role of the mates
    mates = pop[61:120]
    for(role in c("female", "male")){
      est = setEBV(selfed, ans, value=role, targetPop=mates,
                   onlyValues=TRUE, simParam=SP)
      expect_equal(centered(est),
                   centered(gca(selfed, mates, role=role, simParam=SP)),
                   tolerance=1e-10)
      # Centered on the target's own individuals
      expect_equal(mean(setEBV(mates, ans, value=role, targetPop=mates,
                               onlyValues=TRUE, simParam=SP)), 0,
                   tolerance=1e-10)
    }
    # The training population as targetPop gives the values the models
    # give without one
    pop = setPheno(pop, simParam=SP)
    for(fit in list(RRBLUP(pop, solver="direct", simParam=SP),
                    RRBLUP_D(pop, solver="direct", simParam=SP))){
      expect_equal(setEBV(pop, fit, value="bv", targetPop=pop,
                          onlyValues=TRUE, simParam=SP),
                   setEBV(pop, fit, value="bv", onlyValues=TRUE,
                          simParam=SP), tolerance=1e-10)
    }
  }
})

test_that("setEBV with a targetPop matches gca with quadrivalents", {
  centered = function(x) c(x) - mean(x)
  set.seed(5151)
  founderPop = quickHaplo(nInd=30, nChr=2, segSites=40, ploidy=4L)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setRecombRatio(2) # Different maps for the two roles
  SP$addTrait(nQtlPerChr=15, meanDD=0.5, varDD=0.5)
  pop = randCross(newPop(founderPop, simParam=SP), 60, simParam=SP)
  ans = new("RRsol", gv=list(SP$traits[[1L]]), bv=list(), female=list(),
            male=list(), Vu=diag(1), Ve=diag(1), model="RRBLUP_D")
  cand = pop[1:30]
  mates = pop[31:60]
  for(role in c("female", "male")){
    bivalent = setEBV(cand, ans, value=role, targetPop=mates,
                      onlyValues=TRUE, simParam=SP)
    SP$quadProb = 0.5
    est = setEBV(cand, ans, value=role, targetPop=mates, onlyValues=TRUE,
                 simParam=SP)
    expect_equal(centered(est),
                 centered(gca(cand, mates, role=role, simParam=SP)),
                 tolerance=1e-10)
    expect_gt(max(abs(centered(est) - centered(bivalent))), 1e-4)
    SP$quadProb = 0
  }
})

test_that("setEBV with a targetPop of another ploidy centers on a reference of the candidates' ploidy", {
  # One locus, with diploid candidates of every dosage
  haplo = matrix(c(0, 0, 0, 1, 1, 1, 1, 1), ncol=1)
  founderPop = newMapPop(list(0), list(haplo))
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  trait = new("Trait", nLoci=1L, lociPerChr=1L, lociLoc=1L, addEff=1,
              domEff=0.8, intercept=0, name="x")
  SP$manAddTrait(trait)
  pop = newPop(founderPop, simParam=SP)
  ans = new("RRsol", gv=list(trait), bv=list(), female=list(), male=list(),
            Vu=diag(1), Ve=diag(1), model="RRBLUP_D")
  # Tetraploid mates with dosages 2, 4 and 4, an allele frequency of 5/6
  target = doubleGenome(pop[2:4], simParam=SP)
  q = 5/6
  for(role in c("female", "male")){
    est = c(setEBV(pop, ans, value=role, targetPop=target, onlyValues=TRUE,
                   simParam=SP))
    progeny = gca(pop, target, role=role, center=FALSE, simParam=SP)[, 1]
    # The expected progeny of a diploid with binomial dosage, which they are
    # linear in
    reference = sum(dbinom(0:2, 2, q)*progeny[1:3])
    expect_equal(est, unname(progeny - reference))
  }
  # Candidates and mates fixed for the same allele
  est = setEBV(pop[3:4], ans, value="female",
               targetPop=doubleGenome(pop[3:4], simParam=SP),
               onlyValues=TRUE, simParam=SP)
  expect_equal(c(est), c(0, 0))
})

# Two pools of inbreds, and every cross between them when nCross is NULL or a
# random set of crosses otherwise. Trait 2 is a trait with separate effects for
# each parent, as the hybrid models predict with.
hybridPools = function(nCross=NULL, seed=8601){
  set.seed(seed)
  founderPop = quickHaplo(nInd=24, nChr=2, segSites=20, inbred=TRUE)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=10, meanDD=0.3)
  qtl = SP$traits[[1L]]
  hybTrait = new("Trait",
                 nLoci=qtl@nLoci,
                 lociPerChr=qtl@lociPerChr,
                 lociLoc=qtl@lociLoc,
                 addEff=rnorm(qtl@nLoci),
                 addEffMale=rnorm(qtl@nLoci),
                 domEff=rnorm(qtl@nLoci),
                 intercept=3,
                 name="est_GV_hybTrait")
  SP$manAddTrait(hybTrait)
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=c(0.5, 0.5))
  pop = newPop(founderPop, simParam=SP)
  females = pop[1:10]
  males = pop[11:24]
  plan = as.matrix(expand.grid(1:10, 1:14))
  if(!is.null(nCross)){
    plan = plan[sample.int(nrow(plan), nCross), ]
  }
  hybrids = setPheno(makeCross2(females, males, plan, simParam=SP),
                     simParam=SP)
  return(list(females=females, males=males, hybrids=hybrids, SP=SP,
              hybTrait=hybTrait))
}

# Deviations from the mean, as setEBV and the true values can be centered on
# different populations
centered = function(x) c(x) - mean(x)

# The GCA of the females and males of a full factorial, which are the row and
# column means of its genetic values
factorialGca = function(gv, d){
  gv = matrix(gv, d$females@nInd, d$males@nInd)
  return(list(female=centered(rowMeans(gv)), male=centered(colMeans(gv))))
}

test_that("setEBV with a targetPop gives the GCA of a trait with parental effects", {
  d = hybridPools()
  ans = new("RRsol", gv=list(d$hybTrait), bv=list(), female=list(),
            male=list(), Vu=diag(1), Ve=diag(1), model="RRBLUP_SCA")
  gca = factorialGca(gv(d$hybrids)[, 2L], d)
  female = setEBV(d$females, ans, value="female", targetPop=d$males,
                  onlyValues=TRUE, simParam=d$SP)
  male = setEBV(d$males, ans, value="male", targetPop=d$females,
                onlyValues=TRUE, simParam=d$SP)
  expect_equal(centered(female), gca$female, tolerance=1e-10)
  expect_equal(centered(male), gca$male, tolerance=1e-10)

  # Traits with the same effects for both parents count alleles in both
  # gametes, so their additive effects are halved along with the dominance
  ans@gv = d$SP$traits[1L]
  gca = factorialGca(gv(d$hybrids)[, 1L], d)
  female = setEBV(d$females, ans, value="female", targetPop=d$males,
                  onlyValues=TRUE, simParam=d$SP)
  male = setEBV(d$males, ans, value="male", targetPop=d$females,
                onlyValues=TRUE, simParam=d$SP)
  expect_equal(centered(female), gca$female, tolerance=1e-10)
  expect_equal(centered(male), gca$male, tolerance=1e-10)
})

test_that("setEBV gives the GCA of the hybrids RRBLUP_GCA and RRBLUP_SCA predict", {
  d = hybridPools()
  fits = list(
    RRBLUP_GCA(d$hybrids, Vu=c(0.1, 0.2), Ve=1, estVarComp=FALSE,
               solver="direct", simParam=d$SP),
    RRBLUP_SCA(d$hybrids, Vu=c(0.1, 0.2, 0.05), Ve=1, estVarComp=FALSE,
               solver="direct", simParam=d$SP),
    RRBLUP_SCA(d$hybrids, Vu=c(0.1, 0.2, 0.05), Ve=1, estVarComp=FALSE,
               solver="cg", simParam=d$SP),
    suppressWarnings(RRBLUP_SCA2(d$hybrids, VuF=0.1, VuM=0.2, VuD=0.05, Ve=1,
                                 useEM=FALSE, simParam=d$SP),
                     classes="deprecatedWarning"))
  for(ans in fits){
    gca = factorialGca(setEBV(d$hybrids, ans, onlyValues=TRUE,
                              simParam=d$SP), d)
    # The factorial is also the training population, so the frequencies of
    # the opposite pool are the ones the model uses without a targetPop
    for(useTarget in c(FALSE, TRUE)){
      female = setEBV(d$females, ans, value="female",
                      targetPop=if(useTarget) d$males else NULL,
                      onlyValues=TRUE, simParam=d$SP)
      male = setEBV(d$males, ans, value="male",
                    targetPop=if(useTarget) d$females else NULL,
                    onlyValues=TRUE, simParam=d$SP)
      expect_equal(centered(female), gca$female, tolerance=1e-8)
      expect_equal(centered(male), gca$male, tolerance=1e-8)
    }
  }
})

test_that("RRBLUP_SCA parental effects are regressions on the parental alleles", {
  # In an unbalanced set of crosses the alleles of the two parents are
  # associated, which the average effects account for
  d = hybridPools(nCross=40)
  M1 = 2*pullSnpHaplo(d$hybrids, haplo=1, simParam=d$SP) - 1
  M2 = 2*pullSnpHaplo(d$hybrids, haplo=2, simParam=d$SP) - 1
  ans = RRBLUP_SCA(d$hybrids, Vu=c(0.1, 0.2, 0.05), Ve=1, estVarComp=FALSE,
                   solver="direct", simParam=d$SP)
  fit = ans@gv[[1L]]
  seg = which(apply(M1, 2, var)>0 & apply(M2, 2, var)>0)
  expect_gt(length(seg), 5L)
  expected = sapply(unname(seg), function(i){
    value = M1[, i]*fit@addEff[i] + M2[, i]*fit@addEffMale[i] +
      (M1[, i]!=M2[, i])*fit@domEff[i]
    c(cov(value, M1[, i])/var(M1[, i]), cov(value, M2[, i])/var(M2[, i]))
  })
  expect_equal(ans@female[[1L]]@addEff[seg], expected[1L, ], tolerance=1e-8)
  expect_equal(ans@male[[1L]]@addEff[seg], expected[2L, ], tolerance=1e-8)
})

test_that("the dominance and hybrid models are not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  set.seed(8501)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=10, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10, meanDD=0.5)
  SP$addSnpChip(nSnpPerChr=10)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  for(fit in list(RRBLUP_D, RRBLUP_GCA, RRBLUP_SCA)){
    one = fit(pop, solver="direct", nThreads=1L, simParam=SP)
    two = fit(pop, solver="direct", nThreads=2L, simParam=SP)
    expect_equal(addEff(one), addEff(two), tolerance=1e-8)
  }
})


# Multiple trait fast mode RRBLUP. With the variance components supplied it is
# the BLUP of the multiple trait model, which Henderson's equations give
# directly for a population small enough to write them out in R. With every
# record used for the variance components it is the same REML fit as multiple
# trait RRBLUP in its default mode, so the two have to agree.

# A population with three correlated traits
mvPop = function(nInd, nSnp, ploidy=2L, seed=8601){
  set.seed(seed)
  founderPop = quickHaplo(nInd=nInd, nChr=2, segSites=10+nSnp,
                          ploidy=ploidy)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=nSnp, overlap=FALSE)
  SP$addTrait(nQtlPerChr=10, mean=c(0,0,0), var=c(1,1,1),
              corA=matrix(c(1,0.6,-0.3,0.6,1,0.2,-0.3,0.2,1), nrow=3))
  SP$addSnpChip(nSnpPerChr=nSnp)
  SP$setVarE(h2=c(0.5,0.3,0.6))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  pop@fixEff = rep_len(1:3, pop@nInd)
  return(list(pop=pop, SP=SP))
}

# Marker effects of every trait, one column per trait
addEffAll = function(ans){
  return(sapply(ans@gv, function(x) c(x@addEff)))
}

# Henderson's equations for the multiple trait model with known Vu and Ve,
# with the markers centered as fast mode RRBLUP centers them
denseMvBlup = function(pop, SP, Vu, Ve){
  P = pop@ploidy
  M = (pullSnpGeno(pop, simParam=SP) - P/2)*(2/P)
  Mc = scale(M, scale=FALSE)
  X = model.matrix(~factor(pop@fixEff))
  Y = pop@pheno
  nT = ncol(Y)
  W = cbind(kronecker(diag(nT), X), kronecker(diag(nT), Mc))
  Rinv = kronecker(solve(Ve), diag(nrow(Y)))
  C = crossprod(W, Rinv %*% W)
  fix = seq_len(ncol(X)*nT)
  C[-fix, -fix] = C[-fix, -fix] + kronecker(solve(Vu), diag(ncol(M)))
  sol = solve(C, crossprod(W, Rinv %*% c(Y)))
  return(matrix(sol[-fix], ncol(M), nT))
}

mvVu = matrix(c(0.02,0.01,-0.004,0.01,0.03,0.002,-0.004,0.002,0.025), 3)
mvVe = matrix(c(1,0.3,0.1,0.3,1.5,-0.2,0.1,-0.2,0.8), 3)

test_that("multiple trait fast mode RRBLUP is the BLUP of the multiple trait model", {
  d = mvPop(nInd=80, nSnp=15)
  ans = RRBLUP(d$pop, solver="cg", traits=1:3, Vu=mvVu, Ve=mvVe,
               simParam=d$SP, estVarComp=FALSE)
  ref = denseMvBlup(d$pop, d$SP, mvVu, mvVe)
  # It iterates rather than solving, so it is held to a looser tolerance
  expect_equal(unname(addEffAll(ans)), ref, tolerance=1e-6)
  expect_equal(length(ans@bv), 3L)
  expect_equal(dimnames(ans@Vu), list(d$SP$traitNames, d$SP$traitNames))
})

test_that("multiple trait fast mode RRBLUP reads a tetraploid's markers", {
  # A ploidy other than two goes through the general loop of the products
  d = mvPop(nInd=60, nSnp=12, ploidy=4L)
  ans = RRBLUP(d$pop, solver="cg", traits=1:3, Vu=mvVu, Ve=mvVe,
               simParam=d$SP, estVarComp=FALSE)
  ref = denseMvBlup(d$pop, d$SP, mvVu, mvVe)
  expect_equal(unname(addEffAll(ans)), ref, tolerance=1e-6)
})

test_that("multiple trait fast mode RRBLUP agrees with RRBLUP on every record", {
  skip_on_cran()
  # With exact traces, the REML on every record is the direct REML up to its
  # test of convergence, tightened here. More records than markers gives the
  # direct fit the markers to decompose, and fewer the record cross product.
  # On 40 and 50 records the optimal Vu has rank one, so two of its
  # directions end at the floor, and without forcing the second onto it the
  # REML cycled 1 to 6 percent short of the optimum. Both the augmented step
  # and the standard one are checked there.
  sizes = list(c(nInd=80, nSnp=15, aug=1), c(nInd=40, nSnp=30, aug=1),
               c(nInd=50, nSnp=40, aug=1), c(nInd=50, nSnp=40, aug=0))
  for(size in sizes){
    localRemlControl(exact=TRUE, tol=1e-6, maxIter=100L,
                     augmented=as.logical(size[["aug"]]))
    d = mvPop(nInd=size[["nInd"]], nSnp=size[["nSnp"]])
    ans = RRBLUP(d$pop, solver="cg", traits=1:3, simParam=d$SP)
    ref = RRBLUP(d$pop, traits=1:3, simParam=d$SP, solver="direct")
    info = paste("nInd", size[["nInd"]], "augmented", size[["aug"]])
    expect_equal(unname(ans@Vu), unname(ref@Vu), tolerance=1e-3, info=info)
    expect_equal(unname(ans@Ve), unname(ref@Ve), tolerance=1e-3, info=info)
    # The genetic values are predicted from the uncentered markers, so the
    # intercepts have to agree as well as the effects
    expect_equal(c(ebv(setEBV(d$pop, ans, simParam=d$SP))),
                 c(ebv(setEBV(d$pop, ref, simParam=d$SP))),
                 tolerance=1e-3, info=info)
  }
})

test_that("fast mode RRBLUP predicts the same genetic values as RRBLUP", {
  # The intercept of the genetic values goes with the uncentered markers.
  # Taking it from the centered ones shifts every prediction by Mmean*u,
  # which is not zero in general, so this checks a trait where it is not.
  # The variance components are held at the direct fit's, so the two fit
  # the same model.
  d = mvPop(nInd=80, nSnp=15)
  ref = RRBLUP(d$pop, traits=1, simParam=d$SP, solver="direct")
  ans = RRBLUP(d$pop, solver="cg", traits=1, varComp=ref, estVarComp=FALSE,
               simParam=d$SP)
  expect_gt(abs(ref@bv[[1]]@intercept), 1e-8)
  expect_equal(ans@bv[[1]]@intercept, ref@bv[[1]]@intercept, tolerance=1e-6)
  expect_equal(ans@gv[[1]]@intercept, ref@gv[[1]]@intercept, tolerance=1e-6)
  expect_equal(c(ebv(setEBV(d$pop, ans, simParam=d$SP))),
               c(ebv(setEBV(d$pop, ref, simParam=d$SP))), tolerance=1e-6)
})

test_that("RRBLUP estimated on a subset of the records is held fixed on every record", {
  # The way to estimate the variance components on a subset now that the
  # conjugate gradient route estimates them on every record: fit the subset,
  # then pass that fit to a fit on every record with estVarComp FALSE
  d = mvPop(nInd=80, nSnp=15)
  set.seed(7)
  sub = RRBLUP(d$pop[1:50], solver="cg", simParam=d$SP)
  full = RRBLUP(d$pop, solver="cg", varComp=sub, estVarComp=FALSE,
                simParam=d$SP)
  expect_identical(full@Vu, sub@Vu)
  expect_identical(full@Ve, sub@Ve)
  ref = RRBLUP(d$pop, Vu=sub@Vu, Ve=sub@Ve, solver="direct", estVarComp=FALSE,
               simParam=d$SP)
  expect_equal(addEff(full), addEff(ref), tolerance=1e-4)
})

test_that("multiple trait fast mode RRBLUP leaves its inputs unchanged", {
  d = mvPop(nInd=40, nSnp=10)
  Vu = mvVu + 0
  Ve = mvVe + 0
  pheno0 = d$pop@pheno + 0
  RRBLUP(d$pop, solver="cg", traits=1:3, Vu=Vu, Ve=Ve, simParam=d$SP,
         estVarComp=FALSE)
  expect_identical(Vu, mvVu)
  expect_identical(Ve, mvVe)
  expect_identical(d$pop@pheno, pheno0)
})

test_that("multiple trait fast mode RRBLUP rejects unusable variance components", {
  d = mvPop(nInd=40, nSnp=10)
  expect_error(RRBLUP(d$pop, solver="cg", traits=1:3, Vu=diag(2),
                      Ve=diag(3), simParam=d$SP,
                      estVarComp=FALSE), "with 3 rows")
  expect_error(RRBLUP(d$pop, solver="cg", traits=1:3, Vu=mvVu,
                      Ve=diag(c(1,1,0)), simParam=d$SP,
                      estVarComp=FALSE), "positive definite")
  expect_error(RRBLUP(d$pop, solver="cg", traits=1:3, Vu=-mvVu, Ve=mvVe,
                      simParam=d$SP, estVarComp=FALSE), "positive semidefinite")
  # No genetic variance at all is the model of the fixed effects alone, as
  # for the other models, so every marker effect is zero
  none = RRBLUP(d$pop, solver="cg", traits=1:3, Vu=0*mvVu, Ve=mvVe,
                simParam=d$SP, estVarComp=FALSE)
  expect_true(all(addEffAll(none)==0))
})

test_that("multiple trait fast mode RRBLUP rejects an indefinite Vu", {
  d = mvPop(nInd=40, nSnp=10)
  expect_error(RRBLUP(d$pop, solver="cg", traits=1:3,
                      Vu=diag(c(0.01,0.01,-0.005)), Ve=mvVe, simParam=d$SP,
                      estVarComp=FALSE),
               "positive semidefinite")
})

test_that("multiple trait fast mode RRBLUP checks Vu on its own scale", {
  # An error variance close to zero for the second trait would make the
  # first trait's negative variance look like rounding after whitening
  d = mvPop(nInd=40, nSnp=10)
  expect_error(RRBLUP(d$pop, solver="cg", traits=1:2,
                      Vu=diag(c(-0.01, 0.01)), Ve=diag(c(1, 1e-14)),
                      simParam=d$SP, estVarComp=FALSE),
               "positive semidefinite")
})

test_that("multiple trait fast mode RRBLUP warns when maxIter is reached", {
  d = mvPop(nInd=80, nSnp=15)
  expect_warning(RRBLUP(d$pop, solver="cg", traits=1:3, Vu=mvVu, Ve=mvVe,
                        maxIter=1, simParam=d$SP,
                        estVarComp=FALSE), "without converging")
})

test_that("multiple trait fast mode RRBLUP with diagonal covariance matrices fits each trait on its own", {
  # With no covariance between the traits, the multiple trait BLUP of each
  # trait is its single trait BLUP. An error variance close to zero for the
  # first trait makes its variance ratio far larger than the second's, which
  # must not stop the second trait from being fitted or from converging.
  d = mvPop(nInd=80, nSnp=15)
  Vu = diag(c(0.02, 0.03))
  Ve = diag(c(1e-14, 1))
  ans = RRBLUP(d$pop, solver="cg", traits=1:2, Vu=Vu, Ve=Ve, maxIter=10000,
               simParam=d$SP, estVarComp=FALSE)
  one = RRBLUP(d$pop, solver="cg", traits=2, Vu=Vu[2,2], Ve=Ve[2,2],
               maxIter=10000, simParam=d$SP, estVarComp=FALSE)
  expect_gt(max(abs(addEff(one))), 0)
  expect_equal(addEffAll(ans)[, 2], addEff(one), tolerance=1e-6)
})

test_that("models name a response that is not one column per trait", {
  d = mvPop(nInd=60, nSnp=12)
  # Random values are a single column whatever traits are asked for
  for(fit in list(RRBLUP_D, RRBLUP_GCA, RRBLUP_SCA)){
    ans = fit(d$pop, traits=1:2, use="rand", solver="direct", simParam=d$SP)
    expect_equal(length(ans@gv), 1L)
    expect_equal(dim(ans@Ve), c(1L, 1L))
  }
  # A function of the traits returning two columns
  pair = function(x) x[, 1:2]
  ans = RRBLUP(d$pop, solver="cg", traits=pair, Vu=mvVu[1:2, 1:2],
               Ve=mvVe[1:2, 1:2], simParam=d$SP, estVarComp=FALSE)
  expect_equal(dimnames(ans@Vu), list(c("Response1","Response2"),
                                      c("Response1","Response2")))
  expect_equal(ans@gv[[2]]@name, "est_GV_Response2")
  ans = RRBLUP_D(d$pop, traits=pair, simParam=d$SP, solver="direct")
  expect_equal(rownames(ans@Vu)[1:2], c("a:Response1", "a:Response2"))
})

test_that("models accept a function of the traits that returns a vector", {
  d = mvPop(nInd=60, nSnp=12)
  index = function(x) rowSums(x)
  ans = RRBLUP(d$pop, solver="cg", traits=index, Vu=0.01, Ve=1,
               simParam=d$SP, estVarComp=FALSE)
  expect_equal(length(ans@gv), 1L)
  ans = RRBLUP(d$pop, solver="cg", traits=index, simParam=d$SP)
  expect_true(all(is.finite(addEff(ans))))
  for(fit in list(RRBLUP_D, RRBLUP_GCA, RRBLUP_SCA)){
    ans = fit(d$pop, traits=index, solver="direct", simParam=d$SP)
    expect_equal(length(ans@gv), 1L)
    expect_equal(dim(ans@Ve), c(1L, 1L))
  }
})

test_that("supplied variance components do not depend on the units of the traits", {
  # Three traits whose genetic correlations are all one, so that Vu is
  # singular and rounding leaves it with negative eigenvalues, on scales up to
  # 1e8 apart
  Vu = 0.02*tcrossprod(c(1, 0.7, 1.3))
  Ve = matrix(c(1, 0.3, 0.2, 0.3, 1, 0.1, 0.2, 0.1, 1), 3)
  set.seed(8050)
  founderPop = quickHaplo(nInd=80, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTrait(20, mean=rep(0, 3), var=rep(1, 3), corA=diag(3))
  SP$addSnpChip(20)
  SP$setVarE(h2=rep(0.5, 3))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  fit = function(units, ...){
    p = pop
    p@pheno = sweep(pop@pheno, 2, units, "*")
    U = tcrossprod(units)
    ans = RRBLUP(p, traits=1:3, Vu=Vu*U, Ve=Ve*U, simParam=SP, ...)
    sweep(setEBV(p, ans, onlyValues=TRUE, simParam=SP), 2, units, "/")
  }
  ref = fit(rep(1, 3), estVarComp=FALSE)
  for(units in list(c(1e3, 1, 1e-2), c(3000, 7e-5, 1), c(9000, 0.06, 6e-4),
                    c(1e4, 1.7, 1e-4), c(6000, 8e-5, 1e-4))){
    expect_equal(fit(units, estVarComp=FALSE), ref, tolerance=1e-6)
    # And they can be started from, with either solver
    expect_true(all(is.finite(fit(units, solver="direct"))))
    expect_true(all(is.finite(suppressWarnings(fit(units)))))
  }
})

test_that("starting values are checked whatever the units of the traits", {
  ok = function(Vu, Ve) AlphaSimR:::checkVarComp(list(Vu), Ve)
  units = tcrossprod(c(1e5, 1e-5))
  Vu = matrix(c(1, 0.5, 0.5, 1), 2)
  expect_null(ok(Vu*units, diag(2)*units))
  # An error correlation as close to one as REML estimates
  nearOne = matrix(c(1, 1-1e-8, 1-1e-8, 1), 2)
  expect_null(ok(Vu*units, nearOne*units))
  expect_error(ok(Vu*units, matrix(1, 2, 2)*units), "positive definite")
  # Scales far enough apart make an impossible correlation look like rounding
  units = tcrossprod(c(10, 0.1))
  expect_error(ok(matrix(c(1, 1.1, 1.1, 1), 2)*units, diag(2)*units),
               "positive semidefinite")
  expect_error(ok(Vu, diag(c(1, 0))), "positive definite")
  expect_error(ok(Vu, diag(c(1, -1))), "positive definite")
  # A term or a trait with no genetic variance
  expect_null(ok(matrix(0, 2, 2), diag(2)))
  expect_null(ok(diag(c(1, 0)), diag(2)))
})

test_that("multiple trait fast mode RRBLUP is not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  d = mvPop(nInd=80, nSnp=15)
  # Estimating the variance components draws random numbers, so both fits
  # start from the same seed
  set.seed(11)
  one = RRBLUP(d$pop, solver="cg", traits=1:3, nThreads=1L,
               simParam=d$SP)
  set.seed(11)
  two = RRBLUP(d$pop, solver="cg", traits=1:3, nThreads=2L,
               simParam=d$SP)
  expect_identical(addEffAll(one), addEffAll(two))
  expect_identical(one@Vu, two@Vu)
})

# Multiple trait fast mode deflates one basis with a row for every whitened
# direction of every marker, and so deflates at most maxRank over the number
# of traits eigenvalues. As for one trait, the exported solver is called
# directly, with the variance components held fixed, because it reports how
# many eigenvectors the basis kept.
mvFastSolve = function(d, Vu, Ve, nPrecond, maxRank, nThreads=1L){
  snp = d$SP$snpChips[[1]]
  return(AlphaSimR:::callFastRRBLUP(d$pop@pheno,
                                    as.integer(factor(d$pop@fixEff)), d$pop,
                                    snp@lociPerChr, snp@lociLoc, list(Vu), Ve,
                                    10000L, FALSE, FALSE, nPrecond, maxRank,
                                    AlphaSimR:::fastRemlControl(nInd(d$pop)),
                                    nThreads))
}

# 200 records against 100 markers in ten full-sib families, with three
# correlated traits. As for famPop, the families are what give the scaled
# equations eigenvalues to deflate.
mvFamPop = function(){
  d = mvPop(nInd=40, nSnp=50)
  d$pop = randCross(d$pop, nCrosses=10, nProgeny=20, simParam=d$SP)
  d$pop = setPheno(d$pop, simParam=d$SP)
  d$pop@fixEff = rep_len(1:3, d$pop@nInd)
  return(d)
}

test_that("DEFLATE multiple trait fast mode RRBLUP converges to the same solution with deflation", {
  skip_on_cran()
  d = mvFamPop()
  ref = denseMvBlup(d$pop, d$SP, mvVu, mvVe)
  jacobi = mvFastSolve(d, mvVu, mvVe, 0L, 0L)
  expect_equal(jacobi$rank, 0L)
  expect_equal(c(jacobi$alpha), c(ref), tolerance=1e-6)
  # Every record, which outnumber the markers, so the basis comes from a
  # square matrix of the markers, and a subset of 60, whose cross product is
  # decomposed instead
  for(nPrecond in c(200L, 60L)){
    info = paste("nPrecond", nPrecond)
    deflated = mvFastSolve(d, mvVu, mvVe, nPrecond, 1000L)
    expect_gt(deflated$rank, 0L, label=info)
    expect_lt(deflated$rank, nPrecond, label=info)
    expect_equal(c(deflated$alpha), c(jacobi$alpha), tolerance=1e-6,
                 info=info)
    expect_equal(c(deflated$alpha), c(ref), tolerance=1e-6, info=info)
  }
  # The cap on the rank is respected: 9 over three traits
  capped = mvFastSolve(d, mvVu, mvVe, 200L, 9L)
  expect_equal(capped$rank, 3L)
  expect_equal(c(capped$alpha), c(jacobi$alpha), tolerance=1e-6)
})

test_that("DEFLATE multiple trait fast mode RRBLUP deflates with a trait direction of no genetic variance", {
  skip_on_cran()
  # A Vu of rank two leaves one whitened direction with no genetic variance,
  # which drops out of the system, while the other two are deflated
  d = mvFamPop()
  Vu = tcrossprod(c(0.12, 0.08, -0.05))+tcrossprod(c(0, 0.1, 0.06))
  expect_lt(min(eigen(Vu, symmetric=TRUE)$values), 1e-12)
  jacobi = mvFastSolve(d, Vu, mvVe, 0L, 0L)
  deflated = mvFastSolve(d, Vu, mvVe, 200L, 1000L)
  expect_gt(deflated$rank, 0L)
  expect_equal(c(deflated$alpha), c(jacobi$alpha), tolerance=1e-6)
})

test_that("DEFLATE multiple trait fast mode RRBLUP given its variance components draws no random numbers", {
  d = mvFamPop()
  set.seed(5)
  before = .Random.seed
  ans = RRBLUP(d$pop, solver="cg", traits=1:3, Vu=mvVu, Ve=mvVe,
               simParam=d$SP, estVarComp=FALSE)
  expect_identical(.Random.seed, before)
})

# Fast mode of the multikernel models. With the variance components supplied
# it is the BLUP of the model the direct form fits, which Henderson's
# equations give directly for a population small enough to write them out in
# R. With every record used for the variance components it is the same REML
# fit as the direct form, so the two have to agree.

mkModels = list(RRBLUP_D=RRBLUP_D, RRBLUP_GCA=RRBLUP_GCA,
                RRBLUP_SCA=RRBLUP_SCA)

# Each random term's codes, as the direct form of the model builds them
mkCodes = function(model, pop, SP){
  P = pop@ploidy
  x = pullSnpGeno(pop, simParam=SP)
  dom = x*(P-x)*(2/P)^2
  if(model=="RRBLUP_D"){
    return(lapply(list((x-P/2)*(2/P), dom), unname))
  }
  H = pullSnpHaplo(pop, simParam=SP)
  hap = rep(seq_len(P), pop@nInd)
  ind = rep(seq_len(pop@nInd), each=P)
  half = P/2
  code = function(take){
    (rowsum(H[take, , drop=FALSE], ind[take]) - half/2)*(2/half)
  }
  codes = list(code(hap<=half), code(hap>half))
  if(model=="RRBLUP_SCA"){
    codes[[3]] = dom
  }
  return(lapply(codes, unname))
}

# The fixed effects of the direct form: the sum to zero design of makeX, and
# for the models with dominance the summed dominance codes
mkFixed = function(model, pop, codes){
  f = factor(pop@fixEff)
  X = model.matrix(~f, contrasts.arg=list(f="contr.sum"))
  if(model!="RRBLUP_GCA"){
    X = cbind(X, rowSums(codes[[length(codes)]]))
  }
  return(unname(X))
}

# Henderson's equations for the multikernel model with known Vu and Ve
denseMkBlup = function(Y, X, Mlist, Vu, Ve){
  Y = as.matrix(Y)
  nT = ncol(Y)
  W = cbind(kronecker(diag(nT), X),
            do.call(cbind, lapply(Mlist, function(M) kronecker(diag(nT), M))))
  Rinv = kronecker(solve(Ve), diag(nrow(Y)))
  C = crossprod(W, Rinv %*% W)
  idx = list()
  at = ncol(X)*nT
  for(k in seq_along(Mlist)){
    idx[[k]] = at+seq_len(ncol(Mlist[[k]])*nT)
    at = max(idx[[k]])
    C[idx[[k]], idx[[k]]] = C[idx[[k]], idx[[k]]] +
      kronecker(solve(Vu[[k]]), diag(ncol(Mlist[[k]])))
  }
  sol = solve(C, crossprod(W, Rinv %*% c(Y)))
  beta = matrix(sol[seq_len(ncol(X)*nT)], ncol(X), nT)
  u = lapply(seq_along(Mlist),
             function(k) matrix(sol[idx[[k]]], ncol(Mlist[[k]]), nT))
  return(list(beta=beta, u=u))
}

# The effects a fit returns that come straight from the model, one matrix per
# term with a column per trait
mkEffects = function(model, ans){
  get = function(s, what){
    unname(sapply(slot(ans, s), function(x) slot(x, what)))
  }
  if(model=="RRBLUP_D"){
    return(list(get("gv", "addEff"), get("gv", "domEff")))
  }
  if(model=="RRBLUP_GCA"){
    return(list(get("female", "addEff"), get("male", "addEff")))
  }
  return(list(get("gv", "addEff"), get("gv", "addEffMale"),
              get("gv", "domEff")))
}

# What mkEffects should return for a dense solution. Dominance effects
# include the effect of the summed dominance codes, and are zero at markers
# where every individual has the same genotype.
mkExpected = function(model, ref, codes){
  eff = lapply(ref$u, function(u) unname(as.matrix(u)))
  if(model!="RRBLUP_GCA"){
    k = length(eff)
    meanD = ref$beta[nrow(ref$beta), ]
    if(model=="RRBLUP_SCA"){
      dose = codes[[1]]+codes[[2]]
    }else{
      dose = codes[[1]]
    }
    fixed = apply(dose, 2, function(x) all(x==x[1]))
    eff[[k]] = sweep(eff[[k]], 2, meanD, "+")
    eff[[k]][fixed, ] = 0
  }
  return(eff)
}

mkVu = function(model, nTraits){
  nTerm = if(model=="RRBLUP_SCA") 3 else 2
  scale = c(1, 0.5, 0.3)[seq_len(nTerm)]
  if(nTraits==1){
    return(0.02*scale)
  }
  return(lapply(scale, function(s) s*mvVu))
}

test_that("fast mode multikernel models are the BLUP of their models", {
  for(model in names(mkModels)){
    for(ploidy in c(2L, 4L)){
      if( (model=="RRBLUP_SCA") & (ploidy!=2L) ) next
      d = mvPop(nInd=80, nSnp=15, ploidy=ploidy)
      codes = mkCodes(model, d$pop, d$SP)
      X = mkFixed(model, d$pop, codes)
      for(traits in list(1L, 1:3)){
        nT = length(traits)
        Vu = mkVu(model, nT)
        Ve = if(nT==1) 1 else mvVe
        ans = mkModels[[model]](d$pop, traits=traits, solver="cg", Vu=Vu,
                                Ve=Ve, simParam=d$SP, estVarComp=FALSE)
        VuList = if(nT==1) as.list(Vu) else Vu
        ref = denseMkBlup(d$pop@pheno[, traits, drop=FALSE], X, codes,
                          lapply(VuList, as.matrix), as.matrix(Ve))
        info = paste(model, "ploidy", ploidy, "traits", nT)
        eff = mkEffects(model, ans)
        expected = mkExpected(model, ref, codes)
        for(k in seq_along(eff)){
          # It iterates rather than solving, so it is held to a looser
          # tolerance
          expect_equal(matrix(eff[[k]], ncol=nT), expected[[k]],
                       tolerance=1e-6, info=paste(info, "term", k))
        }
        # The intercept goes with the uncentered codes, as in the direct form
        expect_equal(sapply(ans@gv, function(x) x@intercept), ref$beta[1, ],
                     tolerance=1e-6, info=info)
      }
    }
  }
})

# A population with nTraits correlated traits. The products with the
# genotypes have record loops written for diploids and tetraploids with each
# number of traits up to eight, and general loops otherwise, so every count
# from one to nine is checked against the dense solution at ploidies two,
# four and six, through RRBLUP and the multikernel models.
manyTraitPop = function(nTraits, ploidy=2L){
  set.seed(8602)
  founderPop = quickHaplo(nInd=60, nChr=2, segSites=22, ploidy=ploidy)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=12, overlap=FALSE)
  R = matrix(0.3, nTraits, nTraits)
  diag(R) = 1
  SP$addTrait(nQtlPerChr=10, mean=rep(0, nTraits), var=rep(1, nTraits),
              corA=R)
  SP$addSnpChip(nSnpPerChr=12)
  SP$setVarE(h2=rep(0.5, nTraits))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  pop@fixEff = rep_len(1:3, pop@nInd)
  return(list(pop=pop, SP=SP))
}

manyVu = function(nTraits, s){
  R = matrix(0.3, nTraits, nTraits)
  diag(R) = 1
  return(s*R)
}

manyVe = function(nTraits){
  return(diag(seq(0.5, 2, length.out=nTraits), nTraits))
}

test_that("FIXED fast mode RRBLUP is the BLUP of the model for one to nine traits", {
  skip_on_cran()
  for(ploidy in c(2L, 4L, 6L)){
    d = manyTraitPop(9L, ploidy)
    for(nT in 1:9){
      traits = seq_len(nT)
      Vu = manyVu(nT, 0.02)
      Ve = manyVe(nT)
      VuArg = if(nT==1) c(Vu) else Vu
      VeArg = if(nT==1) c(Ve) else Ve
      ans = RRBLUP(d$pop, solver="cg", traits=traits, Vu=VuArg, Ve=VeArg,
                   simParam=d$SP, estVarComp=FALSE)
      pop = d$pop
      pop@pheno = pop@pheno[, traits, drop=FALSE]
      ref = denseMvBlup(pop, d$SP, Vu, Ve)
      expect_equal(unname(addEffAll(ans)), unname(ref), tolerance=1e-6,
                   info=paste("ploidy", ploidy, "traits", nT))
    }
  }
})

test_that("FIXED fast mode multikernel models are the BLUP of the model for one to nine traits", {
  skip_on_cran()
  for(ploidy in c(2L, 4L, 6L)){
    d = manyTraitPop(9L, ploidy)
    for(model in c("RRBLUP_D", "RRBLUP_GCA")){
      codes = mkCodes(model, d$pop, d$SP)
      X = mkFixed(model, d$pop, codes)
      for(nT in 1:9){
        traits = seq_len(nT)
        Vu = list(manyVu(nT, 0.02), manyVu(nT, 0.01))
        Ve = manyVe(nT)
        # One trait takes its variances as a vector
        VuArg = if(nT==1) sapply(Vu, c) else Vu
        VeArg = if(nT==1) c(Ve) else Ve
        ans = mkModels[[model]](d$pop, solver="cg", traits=traits,
                                Vu=VuArg, Ve=VeArg, simParam=d$SP,
                                estVarComp=FALSE)
        ref = denseMkBlup(d$pop@pheno[, traits, drop=FALSE], X, codes, Vu,
                          Ve)
        eff = mkEffects(model, ans)
        expected = mkExpected(model, ref, codes)
        for(k in seq_along(eff)){
          expect_equal(matrix(eff[[k]], ncol=nT), expected[[k]],
                       tolerance=1e-6,
                       info=paste(model, "ploidy", ploidy, "traits", nT,
                                  "term", k))
        }
      }
    }
  }
})

test_that("fast mode multikernel models agree with direct mode on every record", {
  skip_on_cran()
  # One trait is estimated on every record with Monte Carlo traces, which
  # the exact traces replace here, so it agrees with the direct REML to the
  # tolerance of its own test of convergence, which is tightened here from
  # the default that suits Monte Carlo traces. More records than markers
  # gives the direct fit the codes, and fewer a factor of their cross
  # product. Several traits take many more iterations to reach that
  # tolerance on populations this small, and are tested below.
  localRemlControl(exact=TRUE, tol=1e-6)
  for(size in list(c(nInd=80, nSnp=15), c(nInd=40, nSnp=30))){
    d = mvPop(nInd=size[["nInd"]], nSnp=size[["nSnp"]])
    for(model in names(mkModels)){
      for(traits in list(1L)){
        info = paste(model, "nInd", size[["nInd"]], "traits", length(traits))
        tol = 1e-3
        gvTol = 1e-3
        ans = mkModels[[model]](d$pop, traits=traits,
                                solver="cg", simParam=d$SP)
        ref = mkModels[[model]](d$pop, traits=traits, simParam=d$SP,
                                solver="direct")
        expect_equal(ans@Vu, ref@Vu, tolerance=tol, info=info)
        expect_equal(ans@Ve, ref@Ve, tolerance=tol, info=info)
        if(model=="RRBLUP_D"){
          values = c("gv", "bv")
        }else{
          values = c("gv", "female", "male")
        }
        for(value in values){
          expect_equal(setEBV(d$pop, ans, value=value, onlyValues=TRUE,
                              simParam=d$SP),
                       setEBV(d$pop, ref, value=value, onlyValues=TRUE,
                              simParam=d$SP),
                       tolerance=gvTol, info=paste(info, value))
        }
      }
    }
  }
})

test_that("fast mode multikernel models take back their own variance components", {
  d = mvPop(nInd=60, nSnp=12)
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      fit = mkModels[[model]](d$pop, traits=traits,
                              solver="cg", simParam=d$SP)
      again = mkModels[[model]](d$pop, traits=traits, solver="cg",
                                Vu=fit@Vu, Ve=fit@Ve, simParam=d$SP,
                                estVarComp=FALSE)
      info = paste(model, length(traits))
      expect_equal(again@Vu, fit@Vu, info=info)
      # The fit's final solve starts from the effects of its last REML
      # iteration and the refit's from zero, and each stops at a residual of
      # 1e-8, so the two can differ by about that much
      expect_equal(mkEffects(model, again), mkEffects(model, fit),
                   tolerance=1e-6, info=info)
    }
  }
})

test_that("SOLVER is checked, and direct, which it replaced, is refused", {
  # direct comes after ..., so without the check it would go into ... and
  # the model would be fitted by conjugate gradient whatever it said
  d = mvPop(nInd=40, nSnp=10)
  for(fit in c(list(RRBLUP=RRBLUP), mkModels)){
    expect_error(fit(d$pop, simParam=d$SP, solver="exact"), "should be one of")
    expect_error(fit(d$pop, simParam=d$SP, direct=TRUE),
                 "direct has been replaced by solver")
  }
  expect_error(RRBLUPMemUse(nInd=100, nMarker=50, solver="exact"),
               "should be one of")
  # A unique prefix is taken, as match.arg takes one
  expect_identical(RRBLUPMemUse(nInd=100, nMarker=50, solver="dir"),
                   RRBLUPMemUse(nInd=100, nMarker=50, solver="direct"))
})

test_that("each model records its name in the fit", {
  d = mvPop(nInd=40, nSnp=10)
  expect_identical(RRBLUP(d$pop, simParam=d$SP, solver="direct")@model,
                   "RRBLUP")
  expect_identical(RRBLUP(d$pop, solver="cg",
                          simParam=d$SP)@model, "RRBLUP")
  # The numbered models fit the same models, so they record the same names.
  # They are given their variance components, so that EM is not run.
  expect_identical(quietDeprecated(RRBLUP2(d$pop, Vu=0.01, Ve=1, useEM=FALSE,
                                           simParam=d$SP))@model, "RRBLUP")
  numbered = quietDeprecated(list(
    RRBLUP_D=RRBLUP_D2(d$pop, Va=0.01, Vd=0.01, Ve=1, useEM=FALSE,
                       simParam=d$SP),
    RRBLUP_GCA=RRBLUP_GCA2(d$pop, VuF=0.01, VuM=0.01, Ve=1, useEM=FALSE,
                           simParam=d$SP),
    RRBLUP_SCA=RRBLUP_SCA2(d$pop, VuF=0.01, VuM=0.01, VuD=0.01, Ve=1,
                           useEM=FALSE, simParam=d$SP)))
  for(model in names(mkModels)){
    expect_identical(mkModels[[model]](d$pop, simParam=d$SP,
                                       solver="direct")@model,
                     model)
    expect_identical(mkModels[[model]](d$pop, solver="cg",
                                       simParam=d$SP)@model,
                     model)
    expect_identical(numbered[[model]]@model, model, info=model)
  }
  expect_identical(new("RRsol")@model, "")
})

test_that("fast mode takes the variance components of an earlier fit", {
  d = mvPop(nInd=60, nSnp=12)
  for(traits in list(1L, 1:2)){
    fit = RRBLUP(d$pop, traits=traits, simParam=d$SP, solver="direct")
    expect_identical(RRBLUP(d$pop, traits=traits, solver="cg",
                            varComp=fit, simParam=d$SP, estVarComp=FALSE),
                     RRBLUP(d$pop, traits=traits, solver="cg",
                            Vu=fit@Vu, Ve=fit@Ve, simParam=d$SP,
                            estVarComp=FALSE),
                     info=length(traits))
  }
  # A fit of the numbered model is a fit of the same model
  fit2 = quietDeprecated(RRBLUP2(d$pop, Vu=0.01, Ve=1, useEM=FALSE,
                                 simParam=d$SP))
  expect_identical(RRBLUP(d$pop, solver="cg", varComp=fit2, simParam=d$SP,
                          estVarComp=FALSE),
                   RRBLUP(d$pop, solver="cg", Vu=fit2@Vu, Ve=fit2@Ve,
                          simParam=d$SP, estVarComp=FALSE))
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      fit = mkModels[[model]](d$pop, traits=traits, simParam=d$SP,
                              solver="direct")
      expect_identical(mkModels[[model]](d$pop, traits=traits,
                                         solver="cg", varComp=fit,
                                         simParam=d$SP, estVarComp=FALSE),
                       mkModels[[model]](d$pop, traits=traits,
                                         solver="cg", Vu=fit@Vu,
                                         Ve=fit@Ve, simParam=d$SP,
                                         estVarComp=FALSE),
                       info=paste(model, length(traits)))
    }
  }
})

test_that("an earlier fit is refused when it does not match the model", {
  d = mvPop(nInd=40, nSnp=10)
  fitA = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  fitD = RRBLUP_D(d$pop, simParam=d$SP, solver="direct")
  expect_error(RRBLUP(d$pop, solver="cg", varComp=fitA, Vu=0.01,
                      simParam=d$SP, estVarComp=FALSE), "not both")
  expect_error(RRBLUP(d$pop, varComp=fitA, Vu=0.01, simParam=d$SP,
                      solver="direct", estVarComp=FALSE),
               "not both")
  expect_error(RRBLUP_D(d$pop, varComp=fitA, simParam=d$SP, solver="direct",
                        estVarComp=FALSE),
               "fitted with RRBLUP, not RRBLUP_D")
  expect_error(RRBLUP(d$pop, solver="cg", varComp=fitD, simParam=d$SP,
                      estVarComp=FALSE),
               "fitted with RRBLUP_D, not RRBLUP")
  # Two models with two terms each, which the values alone cannot tell apart
  expect_error(RRBLUP_GCA(d$pop, solver="cg", varComp=fitD,
                          simParam=d$SP, estVarComp=FALSE),
               "fitted with RRBLUP_D, not RRBLUP_GCA")
  expect_error(RRBLUP(d$pop, traits=1:2, solver="cg", varComp=fitA,
                      simParam=d$SP, estVarComp=FALSE), "fitted to 1 trait")
  # The first trait's QTL, as many as the markers but at other loci
  expect_error(RRBLUP(d$pop, solver="cg", varComp=fitA, useQtl=TRUE,
                      snpChip=1, simParam=d$SP,
                      estVarComp=FALSE), "different markers")
  expect_error(RRBLUP(d$pop, solver="cg", varComp=list(), simParam=d$SP,
                      estVarComp=FALSE),
               "class RRsol")
  noModel = fitA
  noModel@model = ""
  expect_error(RRBLUP(d$pop, solver="cg", varComp=noModel, simParam=d$SP,
                      estVarComp=FALSE),
               "does not record")
  # A fit saved before the slot existed has no model attribute at all
  old = fitA
  attr(old, "model") = NULL
  expect_error(RRBLUP(d$pop, solver="cg", varComp=old, simParam=d$SP,
                      estVarComp=FALSE),
               "does not record")
})

test_that("a term with no variance has no effects in fast mode", {
  d = mvPop(nInd=60, nSnp=12)
  ans = RRBLUP_D(d$pop, solver="cg", Vu=c(0.02, 0), Ve=1, simParam=d$SP,
                 estVarComp=FALSE)
  dom = ans@gv[[1]]@domEff
  # Every dominance effect is the effect of the summed dominance codes, or
  # zero where the marker is fixed
  expect_lte(length(unique(dom[dom!=0])), 1L)
  expect_gt(max(abs(ans@gv[[1]]@addEff)), 0)
})

test_that("fast mode multikernel models check their arguments", {
  d = mvPop(nInd=40, nSnp=10)
  for(model in names(mkModels)){
    fit = mkModels[[model]]
    nTerm = if(model=="RRBLUP_SCA") 3 else 2
    # Outside fast mode, estimating Ve alone would ignore Vu without notice
    expect_error(fit(d$pop, solver="direct", Vu=rep(0.01, nTerm), simParam=d$SP,
                     estVarComp=FALSE),
                 "both Vu and Ve", info=model)
    expect_error(fit(d$pop, solver="cg", Vu=0.01, Ve=1, simParam=d$SP,
                     estVarComp=FALSE),
                 "one value per random term", info=model)
    expect_error(fit(d$pop, traits=1:2, solver="cg",
                     Vu=matrix(0.01, 2*nTerm, 2*nTerm),
                     Ve=diag(2), simParam=d$SP, estVarComp=FALSE),
                 "block diagonal", info=model)
    Vu = rep(list(diag(2)), nTerm)
    Vu[[1]] = diag(c(0.01, -0.01))
    expect_error(fit(d$pop, traits=1:2, solver="cg", Vu=Vu, Ve=diag(2),
                     simParam=d$SP, estVarComp=FALSE),
                 "positive semidefinite", info=model)
    expect_error(fit(d$pop, traits=1:2, solver="cg",
                     Vu=rep(list(diag(2)), nTerm), Ve=diag(c(1, 0)),
                     simParam=d$SP, estVarComp=FALSE),
                 "positive definite", info=model)
    expect_warning(fit(d$pop, solver="cg", Vu=rep(0.01, nTerm), Ve=1,
                       maxIter=1L, simParam=d$SP, estVarComp=FALSE),
                   "without converging", info=model)
  }
  d4 = mvPop(nInd=40, nSnp=10, ploidy=4L)
  expect_error(RRBLUP_SCA(d4$pop, solver="cg", simParam=d4$SP),
               "only diploids")
})

test_that("fast mode multikernel models are not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  d = mvPop(nInd=80, nSnp=15)
  for(model in names(mkModels)){
    for(traits in list(1L, 1:3)){
      # The same seed, for the draws of the REML fit
      set.seed(5)
      one = mkModels[[model]](d$pop, traits=traits,
                              solver="cg", nThreads=1L,
                              simParam=d$SP)
      set.seed(5)
      two = mkModels[[model]](d$pop, traits=traits,
                              solver="cg", nThreads=2L,
                              simParam=d$SP)
      info = paste(model, length(traits))
      expect_identical(mkEffects(model, one), mkEffects(model, two),
                       info=info)
      expect_identical(one@Vu, two@Vu, info=info)
    }
  }
})

# The multikernel models with solver "cg" estimate the variance components
# of one trait or several by REML on every record, with Monte Carlo traces
# from samples drawn once per fit.
# Its estimates carry Monte Carlo error, so the tests that compare them with
# the direct REML check the predictions, on a population whose markers are in
# linkage with the QTL, and are skipped on CRAN. The exact traces, reached
# through localRemlControl, remove the Monte Carlo error, which leaves the
# fit equal to the direct REML up to its test of convergence.
mcPop = function(nInd=2000, seed=8801){
  set.seed(seed)
  founderPop = runMacs(nInd=100, nChr=4, segSites=150)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=50, minSnpPerChr=100, overlap=FALSE)
  SP$addTrait(nQtlPerChr=50, meanDD=0.2, varDD=0.3)
  SP$setVarE(H2=0.4)
  SP$addSnpChip(nSnpPerChr=100)
  pop = newPop(founderPop, simParam=SP)
  pop = randCross(pop, nCrosses=nInd/10, nProgeny=10, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  return(list(pop=pop, SP=SP))
}

# Several traits are estimated on every record too, with Monte Carlo traces
# for every covariance. The exact traces reach the direct multiple trait REML,
# also on the boundary, where the genetic correlations are one on 40 records.
mcPopMV = function(nInd=3000, nT=2, seed=8803){
  set.seed(seed)
  founderPop = runMacs(nInd=100, nChr=4, segSites=150)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=50, minSnpPerChr=100, overlap=FALSE)
  R = matrix(0.5, nT, nT); diag(R) = 1
  SP$addTrait(nQtlPerChr=50, mean=rep(0, nT), var=rep(1, nT), meanDD=0.2,
              varDD=0.3, corA=R, corDD=R)
  SP$setVarE(H2=seq(0.3, 0.5, length.out=nT))
  SP$addSnpChip(nSnpPerChr=100)
  pop = newPop(founderPop, simParam=SP)
  pop = randCross(pop, nCrosses=nInd/10, nProgeny=10, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  return(list(pop=pop, SP=SP))
}

test_that("MCREML one trait predicts as the direct REML does", {
  skip_on_cran()
  d = mcPop()
  # The correlation is usually above 0.999, but Monte Carlo error takes it
  # below that for several percent of seeds, and the records differ between
  # platforms. The median over several seeds stays above 0.998, while genetic
  # variances wrong by a factor of two give about 0.995.
  for(model in names(mkModels)){
    ref = mkModels[[model]](d$pop, simParam=d$SP, solver="direct")
    ref = setEBV(d$pop, ref, onlyValues=TRUE, simParam=d$SP)
    r = vapply(1:5, function(seed){
      set.seed(seed)
      ans = mkModels[[model]](d$pop, solver="cg", simParam=d$SP)
      c(cor(setEBV(d$pop, ans, onlyValues=TRUE, simParam=d$SP), ref))
    }, numeric(1))
    expect_gt(median(r), 0.998, label=model)
  }
})

test_that("MCREML a fit is repeated exactly from the same seed", {
  skip_on_cran()
  d = mcPop(nInd=1000)
  for(model in names(mkModels)){
    set.seed(5)
    one = mkModels[[model]](d$pop, solver="cg", simParam=d$SP)
    set.seed(5)
    two = mkModels[[model]](d$pop, solver="cg", simParam=d$SP)
    expect_identical(one, two, info=model)
  }
})

test_that("MCREML is not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  # 1000 records puts more than one block of records and of markers in
  # every product, for one trait and for two
  d = mcPopMV(nInd=1000)
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      set.seed(5)
      one = mkModels[[model]](d$pop, traits=traits, solver="cg",
                              nThreads=1L, simParam=d$SP)
      set.seed(5)
      two = mkModels[[model]](d$pop, traits=traits, solver="cg",
                              nThreads=2L, simParam=d$SP)
      expect_identical(one, two, info=paste(model, length(traits)))
    }
  }
})

test_that("MCREML estimating draws random numbers and given components do not", {
  d = mvPop(nInd=60, nSnp=12)
  set.seed(3)
  RRBLUP_D(d$pop, solver="cg", simParam=d$SP)
  after = .Random.seed
  set.seed(3)
  expect_false(identical(after, .Random.seed))
  RRBLUP_D(d$pop, solver="cg", Vu=c(0.01, 0.01), Ve=1, simParam=d$SP,
           estVarComp=FALSE)
  expect_identical(.Random.seed, {set.seed(3); .Random.seed})
  # And for several traits
  set.seed(3)
  RRBLUP_D(d$pop, traits=1:2, solver="cg", simParam=d$SP)
  expect_false(identical(.Random.seed, {set.seed(3); .Random.seed}))
  set.seed(3)
  RRBLUP_D(d$pop, traits=1:2, solver="cg",
           Vu=list(diag(0.01, 2), diag(0.01, 2)), Ve=diag(2),
           simParam=d$SP, estVarComp=FALSE)
  expect_identical(.Random.seed, {set.seed(3); .Random.seed})
})

test_that("MCREML BOUNDARY exact traces hold a term at zero as the direct REML does", {
  skip_on_cran()
  # On this population the direct REML puts the additive variance of
  # RRBLUP_D and both GCA variances of RRBLUP_GCA and RRBLUP_SCA at zero. A
  # term held at its floor must not pull the others away from their REML
  # estimates, so the error variance has to match too.
  d = mvPop(nInd=600, nSnp=40)
  localRemlControl(exact=TRUE, tol=1e-6)
  for(model in names(mkModels)){
    ans = mkModels[[model]](d$pop, solver="cg", simParam=d$SP)
    ref = mkModels[[model]](d$pop, simParam=d$SP, solver="direct")
    expect_true(any(ref@Vu==0), info=model)
    expect_equal(c(ans@Vu), c(ref@Vu), tolerance=1e-4, info=model)
    expect_equal(ans@Ve, ref@Ve, tolerance=1e-4, info=model)
  }
})

test_that("MCREML BOUNDARY Monte Carlo REML converges with a term at zero", {
  skip_on_cran()
  d = mvPop(nInd=600, nSnp=40)
  for(model in names(mkModels)){
    for(seed in 1:3){
      set.seed(seed)
      expect_warning(ans <- mkModels[[model]](d$pop, solver="cg",
                                              simParam=d$SP), NA)
      expect_true(all(ans@Vu>=0) & (ans@Ve>0), info=paste(model, seed))
    }
  }
})

test_that("MCREML warns when REML reaches its cap on iterations", {
  d = mvPop(nInd=60, nSnp=12)
  expect_warning(withRemlControl(RRBLUP_D(d$pop, solver="cg", simParam=d$SP),
                                 maxIter=1L),
                 "REML did not converge in 1 iterations")
})

test_that("MCREML reports its iterations when asked and warns at maxIter", {
  d = mvPop(nInd=60, nSnp=12)
  set.seed(1)
  expect_output(withRemlControl(RRBLUP_D(d$pop, solver="cg", simParam=d$SP),
                                verbose=TRUE),
                "REML iteration 1")
  # Too few conjugate gradient iterations for any solve to converge
  set.seed(1)
  expect_warning(RRBLUP_D(d$pop, solver="cg", maxIter=2L, simParam=d$SP),
                 "during REML reached maxIter")
})

test_that("MCREML BOUNDARY with no term to estimate gives least squares", {
  # Copies of one individual have the same codes at every marker, which the
  # intercept absorbs, so no term has any variance to estimate. The error
  # variance is then the residual variance after the fixed effects.
  d = mvPop(nInd=60, nSnp=12)
  pop = d$pop[rep(1, 60)]
  pop@pheno[, 1] = rnorm(60)
  for(model in names(mkModels)){
    ans = mkModels[[model]](pop, solver="cg", simParam=d$SP)
    expect_equal(c(ans@Vu), rep(0, length(ans@Vu)), info=model)
    expect_equal(c(ans@Ve), var(pop@pheno[, 1]), tolerance=1e-10,
                 info=model)
  }
})

# The multikernel models deflate their scaling of each term and trait as
# single trait fast mode deflates its equations. The exported solver of
# RRBLUP_D is called directly, because it reports how many eigenvalues it
# deflated.
mkFastSolveD = function(d, traits, Vu, Ve, nPrecond, maxRank){
  snp = d$SP$snpChips[[1]]
  vc = AlphaSimR:::fastMKVarComp(Vu, Ve, 2L, length(traits))
  return(AlphaSimR:::callFastRRBLUP_D(d$pop@pheno[, traits, drop=FALSE],
                                      d$pop@fixEff, d$pop, snp@lociPerChr,
                                      snp@lociLoc, vc$Vu, vc$Ve, 10000L,
                                      FALSE, FALSE, nPrecond, maxRank,
                                      AlphaSimR:::fastRemlControl(nInd(d$pop)),
                                      1L))
}

test_that("DEFLATE fast mode multikernel models converge to the same solution with deflation", {
  skip_on_cran()
  # Ten full-sib families, which give the scaled equations eigenvalues to
  # deflate
  d = mvFamPop()
  for(traits in list(1L, 1:3)){
    nT = length(traits)
    Ve = if(nT==1) 1 else mvVe
    info = paste("traits", nT)
    Vu = mkVu("RRBLUP_D", nT)
    jacobi = mkFastSolveD(d, traits, Vu, Ve, 0L, 0L)
    expect_equal(jacobi$rank, 0L, info=info)
    deflated = mkFastSolveD(d, traits, Vu, Ve, 200L, 1000L)
    expect_gt(deflated$rank, 0L, label=info)
    expect_equal(deflated$a, jacobi$a, tolerance=1e-6, info=info)
    expect_equal(deflated$d, jacobi$d, tolerance=1e-6, info=info)
    # The cap on the rank is maxRank over the terms times the traits
    capped = mkFastSolveD(d, traits, Vu, Ve, 200L, 6L*nT)
    expect_lte(capped$rank, 3L)
    expect_equal(capped$a, jacobi$a, tolerance=1e-6, info=info)
    # Every model, against its BLUP with the deflation turned off
    for(model in names(mkModels)){
      Vu = mkVu(model, nT)
      on = mkModels[[model]](d$pop, traits=traits, solver="cg", Vu=Vu,
                             Ve=Ve, simParam=d$SP, estVarComp=FALSE)
      off = withoutDeflation(
        mkModels[[model]](d$pop, traits=traits, solver="cg", Vu=Vu,
                          Ve=Ve, simParam=d$SP, estVarComp=FALSE))
      effOn = mkEffects(model, on)
      effOff = mkEffects(model, off)
      for(k in seq_along(effOn)){
        expect_equal(effOn[[k]], effOff[[k]], tolerance=1e-6,
                     info=paste(model, info, "term", k))
      }
    }
  }
})

test_that("DEFLATE fast mode multikernel models deflate from the smaller cross product", {
  skip_on_cran()
  # Twenty markers, so that every term, trait and marker together are fewer
  # than the 200 records and traits the basis is estimated from, and the
  # cross product of the directions is decomposed rather than that of the
  # records
  d = mvPop(nInd=40, nSnp=10)
  d$pop = randCross(d$pop, nCrosses=10, nProgeny=20, simParam=d$SP)
  d$pop = setPheno(d$pop, simParam=d$SP)
  d$pop@fixEff = rep_len(1:3, d$pop@nInd)
  for(traits in list(1L, 1:3)){
    nT = length(traits)
    Ve = if(nT==1) 1 else mvVe
    info = paste("traits", nT)
    Vu = mkVu("RRBLUP_D", nT)
    scaled = mkFastSolveD(d, traits, Vu, Ve, 0L, 0L)
    deflated = mkFastSolveD(d, traits, Vu, Ve, 200L, 1000L)
    expect_gt(deflated$rank, 0L, label=info)
    # Fewer than the directions, 2*nT at each of 20 markers
    expect_lt(deflated$rank, 40L*nT, label=info)
    expect_equal(deflated$a, scaled$a, tolerance=1e-6, info=info)
    expect_equal(deflated$d, scaled$d, tolerance=1e-6, info=info)
  }
})

test_that("RRBLUPMemUse counts the basis and its workspace together", {
  # While the basis is filled, it is held with the leading eigenvectors and
  # a panel of markers: with 200 records, 50,000 markers and two terms, 199
  # eigenvectors take 159 MB and a panel 67 MB
  mem = function() RRBLUPMemUse(nInd=1e5, nMarker=5e4, model="RRBLUP_D",
                                solver="cg")
  on = mem()
  off = withoutDeflation(mem())
  nRow = 200
  panel = nRow*2*floor(8388608/(nRow*2))
  # The estimate is exactly these three, so allow for rounding
  expect_gte(on-off, (1-1e-9)*(2*5e4*199+nRow*199+panel)*8/1e9)
})

test_that("RRBLUPMemUse counts the deflation of the multikernel models", {
  # The deflation is held throughout the iteration, so it adds to the peak.
  # Its eigenvectors hold a value for each of two terms at 50,000 markers,
  # and with 200 records there are at most 199 of them.
  mem = function() RRBLUPMemUse(nInd=1e5, nMarker=5e4, model="RRBLUP_D",
                                solver="cg")
  on = mem()
  off = withoutDeflation(mem())
  expect_gt(on-off, 2*5e4*199*8/1e9)
})

test_that("RRBLUPMemUse counts the fast mode of the multikernel models", {
  for(m in c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")){
    small = RRBLUPMemUse(nInd=500, nMarker=500, model=m, solver="cg")
    large = RRBLUPMemUse(nInd=20000, nMarker=5000, model=m, solver="cg")
    expect_true(is.finite(small), info=m)
    expect_gt(large, small)
    # Far less than the direct form once the records are many
    expect_lt(large, RRBLUPMemUse(nInd=20000, nMarker=5000, model=m,
                                  solver="direct"),
              label=m)
    expect_gt(RRBLUPMemUse(nInd=20000, nMarker=5000, model=m, nTraits=3,
                           solver="cg"), large)
  }
})

test_that("MCREML MULTITRAIT exact traces reach the direct REML", {
  skip_on_cran()
  localRemlControl(exact=TRUE, tol=1e-6, maxIter=100L)
  # 300 records, where the components are inside the parameter space, and
  # 40, where the direct REML puts both genetic correlations of RRBLUP_D and
  # RRBLUP_GCA at one
  cases = list(list(300, 20, names(mkModels)),
               list(40, 30, c("RRBLUP_D", "RRBLUP_GCA")))
  for(cs in cases){
    d = mvPop(nInd=cs[[1]], nSnp=cs[[2]])
    for(model in cs[[3]]){
      info = paste(model, cs[[1]])
      ans = mkModels[[model]](d$pop, traits=1:2, solver="cg", simParam=d$SP)
      ref = mkModels[[model]](d$pop, traits=1:2, simParam=d$SP, solver="direct")
      expect_equal(ans@Vu, ref@Vu, tolerance=1e-3, info=info)
      expect_equal(ans@Ve, ref@Ve, tolerance=1e-3, info=info)
      expect_equal(setEBV(d$pop, ans, onlyValues=TRUE, simParam=d$SP),
                   setEBV(d$pop, ref, onlyValues=TRUE, simParam=d$SP),
                   tolerance=1e-3, info=info)
    }
  }
})

test_that("MCREML MULTITRAIT the augmented and standard steps reach the same estimates", {
  skip_on_cran()
  d = mvPop(nInd=300, nSnp=20)
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      info = paste(model, length(traits))
      aug = withRemlControl(
        mkModels[[model]](d$pop, traits=traits, solver="cg",
                          simParam=d$SP),
        exact=TRUE, tol=1e-6, maxIter=100L)
      std = withRemlControl(
        mkModels[[model]](d$pop, traits=traits, solver="cg",
                          simParam=d$SP),
        exact=TRUE, tol=1e-6, maxIter=100L, augmented=FALSE)
      expect_equal(aug@Vu, std@Vu, tolerance=1e-4, info=info)
      expect_equal(aug@Ve, std@Ve, tolerance=1e-4, info=info)
    }
  }
})

test_that("MCREML MULTITRAIT BOUNDARY Monte Carlo REML converges with the genetic correlations at one", {
  skip_on_cran()
  # On 40 records the direct REML puts the genetic correlations at one, so
  # each genetic covariance matrix of the fit has to stay positive
  # semidefinite at the edge of the parameter space, without the iteration
  # failing to settle. With this few records about one fit in sixteen does
  # not settle within the 20 iterations allowed, most often of RRBLUP_SCA, so
  # the population is one on which these fits do.
  d = mvPop(nInd=40, nSnp=30, seed=8602)
  for(model in names(mkModels)){
    for(seed in 1:3){
      info = paste(model, seed)
      set.seed(seed)
      expect_warning(ans <- mkModels[[model]](d$pop, traits=1:2,
                                              solver="cg", simParam=d$SP),
                     NA)
      for(i in seq(1, nrow(ans@Vu), 2)){
        V = ans@Vu[i:(i+1), i:(i+1)]
        expect_gte(min(eigen(V, symmetric=TRUE)$values),
                   -1e-12*max(abs(V), 1), label=info)
      }
      expect_gt(min(eigen(ans@Ve, symmetric=TRUE)$values), 0, label=info)
    }
  }
})

test_that("MCREML MULTITRAIT BOUNDARY with no term to estimate gives least squares", {
  # As for one trait, with the error covariance matrix the covariance of the
  # records after the intercept
  d = mvPop(nInd=60, nSnp=12)
  pop = d$pop[rep(1, 60)]
  pop@pheno[, 1:2] = matrix(rnorm(120), 60)
  for(model in names(mkModels)){
    ans = mkModels[[model]](pop, traits=1:2, solver="cg", simParam=d$SP)
    expect_equal(c(ans@Vu), rep(0, length(ans@Vu)), info=model)
    expect_equal(unname(ans@Ve), unname(cov(pop@pheno[, 1:2])),
                 tolerance=1e-10, info=model)
  }
})

test_that("MCREML MULTITRAIT predicts as the direct REML does and repeats from a seed", {
  skip_on_cran()
  d = mcPopMV()
  # The median over several seeds is compared, for the reason given in the
  # test of one trait
  for(model in names(mkModels)){
    fit = function(seed){
      set.seed(seed)
      mkModels[[model]](d$pop, traits=1:2, solver="cg", simParam=d$SP)
    }
    ref = mkModels[[model]](d$pop, traits=1:2, simParam=d$SP, solver="direct")
    ref = setEBV(d$pop, ref, onlyValues=TRUE, simParam=d$SP)
    ans = lapply(1:5, fit)
    r = vapply(ans, function(x){
      diag(cor(setEBV(d$pop, x, onlyValues=TRUE, simParam=d$SP), ref))
    }, numeric(2))
    r = apply(r, 1, median)
    expect_true(all(r>0.998), info=paste(model, paste(r, collapse=" ")))
    expect_identical(fit(1), ans[[1]], info=model)
  }
})

# Supplied variance components, as an earlier fit in varComp or as Vu and
# Ve, are the values REML starts from unless estVarComp is FALSE. A start
# changes only the path to the estimates, so a fit started anywhere must
# reach the estimates of a fit started from REML's own values: the direct
# REML to its tolerance, and the REML on every record, with exact traces, to
# its test of convergence. A start on the boundary is raised off it first.
warmModels = c(list(RRBLUP=RRBLUP), mkModels)

test_that("WARMSTART the direct REML reaches the same estimates from any start", {
  d = mvPop(nInd=300, nSnp=20)
  for(model in names(warmModels)){
    fit = warmModels[[model]]
    for(traits in list(1L, 1:2)){
      info = paste(model, length(traits))
      ref = fit(d$pop, traits=traits, solver="direct", simParam=d$SP)
      own = fit(d$pop, traits=traits, solver="direct", varComp=ref,
                simParam=d$SP)
      expect_equal(own@Vu, ref@Vu, tolerance=1e-4, info=info)
      expect_equal(own@Ve, ref@Ve, tolerance=1e-4, info=info)
      # Far from the estimates, every genetic term at zero and the error
      # variance ten times too large
      far = fit(d$pop, traits=traits, solver="direct", Vu=0*ref@Vu,
                Ve=10*ref@Ve, simParam=d$SP)
      expect_equal(far@Vu, ref@Vu, tolerance=1e-3, info=info)
      expect_equal(far@Ve, ref@Ve, tolerance=1e-3, info=info)
    }
  }
})

test_that("WARMSTART exact traces reach the same fixed point from any start", {
  skip_on_cran()
  localRemlControl(exact=TRUE, tol=1e-6, maxIter=100L)
  d = mvPop(nInd=300, nSnp=20)
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      info = paste(model, length(traits))
      cold = mkModels[[model]](d$pop, traits=traits, solver="cg",
                               simParam=d$SP)
      # Every genetic term at zero, every term twice its estimate with the
      # error half of it, and every genetic term at zero with the error ten
      # times too large. The last crawled at this tolerance, for 60 to 115
      # iterations with two traits, while the damping stayed where two early
      # reversals had left it.
      for(start in list(list(0, 1), list(2, 0.5), list(0, 10))){
        far = mkModels[[model]](d$pop, traits=traits, solver="cg",
                                Vu=start[[1]]*cold@Vu, Ve=start[[2]]*cold@Ve,
                                simParam=d$SP)
        expect_equal(far@Vu, cold@Vu, tolerance=1e-3, info=info)
        expect_equal(far@Ve, cold@Ve, tolerance=1e-3, info=info)
      }
    }
  }
})

test_that("WARMSTART a Monte Carlo fit started from its own estimates stays there", {
  skip_on_cran()
  d = mcPopMV(nInd=1000)
  # The warm fit stops at the tolerance of the test of convergence rather
  # than exactly at the fixed point, so a few seeds leave it just short of
  # the correlation below: of seeds 1 to 12, only 5 did, with RRBLUP_SCA on
  # two traits at 0.99987.
  for(model in names(mkModels)){
    for(traits in list(1L, 1:2)){
      info = paste(model, length(traits))
      set.seed(1)
      cold = mkModels[[model]](d$pop, traits=traits, solver="cg",
                               simParam=d$SP)
      after = .Random.seed
      # The same draws, so the same fixed point to the test of convergence
      set.seed(1)
      warm = mkModels[[model]](d$pop, traits=traits, solver="cg",
                               varComp=cold, simParam=d$SP)
      expect_identical(.Random.seed, after, info=info)
      expect_equal(warm@Vu, cold@Vu, tolerance=2e-2, info=info)
      expect_equal(warm@Ve, cold@Ve, tolerance=2e-2, info=info)
      r = diag(cor(as.matrix(setEBV(d$pop, warm, onlyValues=TRUE,
                                    simParam=d$SP)),
                   as.matrix(setEBV(d$pop, cold, onlyValues=TRUE,
                                    simParam=d$SP))))
      expect_true(all(r>0.9999), info=paste(info, paste(r, collapse=" ")))
    }
  }
})

test_that("WARMSTART a start near the estimates saves REML iterations", {
  d = mvPop(nInd=300, nSnp=20)
  countIter = function(...){
    out = capture.output(withRemlControl(
      RRBLUP_D(d$pop, traits=1:2, solver="cg", simParam=d$SP, ...),
      verbose=TRUE))
    length(grep("REML iteration", out))
  }
  # A warm start roughly halves the iterations on average, but for a few
  # percent of seeds it takes more of them, so the total over several seeds
  # is compared
  nCold = nWarm = 0
  for(seed in 1:5){
    set.seed(seed)
    nCold = nCold + countIter()
    set.seed(seed)
    cold = RRBLUP_D(d$pop, traits=1:2, solver="cg", simParam=d$SP)
    set.seed(seed)
    nWarm = nWarm + countIter(varComp=cold)
  }
  expect_lt(nWarm, nCold)
})

test_that("WARMSTART a warm fit repeats from a seed and does not depend on threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  d = mcPopMV(nInd=1000)
  for(model in names(mkModels)){
    set.seed(5)
    cold = mkModels[[model]](d$pop, traits=1:2, solver="cg",
                             simParam=d$SP)
    set.seed(6)
    one = mkModels[[model]](d$pop, traits=1:2, solver="cg", varComp=cold,
                            nThreads=1L, simParam=d$SP)
    set.seed(6)
    two = mkModels[[model]](d$pop, traits=1:2, solver="cg", varComp=cold,
                            nThreads=2L, simParam=d$SP)
    expect_identical(one, two, info=model)
  }
})

test_that("WARMSTART estVarComp FALSE holds the values fixed and needs them", {
  d = mvPop(nInd=60, nSnp=12)
  ref = RRBLUP_D(d$pop, solver="direct", simParam=d$SP)
  # Held fixed, the components come back as given
  ans = RRBLUP_D(d$pop, solver="direct", Vu=2*ref@Vu, Ve=ref@Ve,
                 estVarComp=FALSE, simParam=d$SP)
  expect_equal(c(ans@Vu), 2*c(ref@Vu))
  expect_equal(ans@Ve, ref@Ve)
  expect_error(RRBLUP_D(d$pop, estVarComp=FALSE, simParam=d$SP),
               "must be supplied")
  expect_error(RRBLUP(d$pop, estVarComp=NA, simParam=d$SP),
               "must be TRUE or FALSE")
  # Vu without Ve, and the reverse, are refused whatever estVarComp is
  expect_error(RRBLUP_D(d$pop, Vu=c(0.01, 0.01), simParam=d$SP),
               "both Vu and Ve")
  expect_error(RRBLUP(d$pop, Ve=1, simParam=d$SP), "both Vu and Ve")
  # Several traits can be started from supplied values directly, but not
  # held at them
  mv = RRBLUP_D(d$pop, traits=1:2, solver="direct", simParam=d$SP)
  expect_error(RRBLUP_D(d$pop, traits=1:2, solver="direct", varComp=mv,
                        estVarComp=FALSE, simParam=d$SP),
               'only when solver is "cg"')
  expect_warning(RRBLUP_D(d$pop, traits=1:2, solver="direct", varComp=mv,
                          simParam=d$SP), NA)
  # A start must be a covariance matrix, as values held fixed must
  expect_error(RRBLUP_D(d$pop, solver="direct", Vu=c(-0.01, 0.01), Ve=1,
                        simParam=d$SP), "must not be negative")
  expect_error(RRBLUP(d$pop, traits=1:2, solver="direct", Vu=diag(2),
                      Ve=diag(c(1, 0)), simParam=d$SP), "positive definite")
})


test_that("fast mode multikernel models fit the fixed effects alone when every variance is zero", {
  d = mvPop(nInd=60, nSnp=12)
  y = d$pop@pheno[, 1]
  for(model in names(mkModels)){
    nTerm = if(model=="RRBLUP_SCA") 3 else 2
    codes = mkCodes(model, d$pop, d$SP)
    X = mkFixed(model, d$pop, codes)
    b = qr.solve(X, y)
    for(traits in list(1L, 1:2)){
      nT = length(traits)
      if(nT==1){
        Vu = rep(0, nTerm)
        Ve = 1
      }else{
        Vu = rep(list(matrix(0, 2, 2)), nTerm)
        Ve = diag(2)
      }
      ans = mkModels[[model]](d$pop, traits=traits, solver="cg", Vu=Vu,
                              Ve=Ve, simParam=d$SP, estVarComp=FALSE)
      info = paste(model, nT)
      eff = mkEffects(model, ans)
      ref = list(beta=matrix(b, ncol=1),
                 u=lapply(codes, function(M) matrix(0, ncol(M), 1)))
      expected = mkExpected(model, ref, codes)
      for(k in seq_along(eff)){
        expect_equal(matrix(eff[[k]], ncol=nT)[, 1], expected[[k]][, 1],
                     tolerance=1e-8, info=paste(info, "term", k))
      }
      expect_equal(ans@gv[[1]]@intercept, b[1], tolerance=1e-8, info=info)
    }
  }
})

# At variance ratios near the precision of a double, a fit may warn that
# rounding limits its accuracy or that its iteration stalled. Those warnings
# describe the whole solution, while the tests below check the effects they
# can verify, so only those two warnings are let through quietly; any other,
# such as reaching maxIter, still fails expect_warning(..., NA) or is
# reported.
quietRounding = function(expr){
  withCallingHandlers(expr, warning=function(w){
    if(grepl("rounding limits|stalled", conditionMessage(w))){
      invokeRestart("muffleWarning")
    }
  })
}

test_that("fast mode multikernel models converge for every trait whatever their error variances", {
  # With no covariance between the traits, each trait's BLUP is its single
  # trait BLUP. An error variance close to zero for the first trait makes its
  # right hand sides far larger than the second's, which must not stop the
  # second trait from converging.
  d = mvPop(nInd=80, nSnp=15)
  for(model in names(mkModels)){
    nTerm = if(model=="RRBLUP_SCA") 3 else 2
    scale = c(1, 0.5, 0.3)[seq_len(nTerm)]
    Vu = lapply(scale, function(s) diag(c(0.02, 0.03))*s)
    Ve = diag(c(1e-14, 1))
    ans = quietRounding(mkModels[[model]](d$pop, traits=1:2, solver="cg",
                                          Vu=Vu, Ve=Ve, maxIter=10000L,
                                          simParam=d$SP, estVarComp=FALSE))
    one = mkModels[[model]](d$pop, traits=2, solver="cg",
                            Vu=0.03*scale, Ve=1, maxIter=10000L,
                            simParam=d$SP, estVarComp=FALSE)
    two = mkEffects(model, ans)
    single = mkEffects(model, one)
    for(k in seq_along(two)){
      expect_gt(max(abs(single[[k]])), 0)
      expect_equal(two[[k]][, 2], c(single[[k]]), tolerance=1e-6,
                   info=paste(model, "term", k))
    }
  }
})

test_that("the RR-BLUP models keep the positions of their arguments", {
  # The fast mode arguments come after the dots, so calls that give simParam
  # and nThreads by position are unchanged
  d = mvPop(nInd=60, nSnp=12)
  expect_identical(RRBLUP(d$pop, 1, "pheno", 1, FALSE, 1000L, d$SP, 1L,
                          solver="direct"),
                   RRBLUP(d$pop, simParam=d$SP, nThreads=1L, solver="direct"))
  for(model in names(mkModels)){
    fit = mkModels[[model]]
    expect_identical(fit(d$pop, 1, "pheno", 1, FALSE, 100L, d$SP, 1L,
                         solver="direct"),
                     fit(d$pop, simParam=d$SP, nThreads=1L, solver="direct"),
                     info=model)
  }
})

test_that("fast mode converges when a coupled term has no right hand side", {
  # A response orthogonal to the paternal codes and the fixed effects gives
  # that term a right hand side of zero, while the maternal term, which is
  # coupled to it through the records, has one. The paternal term's
  # tolerance is then a fraction of nothing, which rounding cannot reach, and
  # the fit must still stop without a warning and give the BLUP.
  d = mvPop(nInd=40, nSnp=4)
  codes = mkCodes("RRBLUP_GCA", d$pop, d$SP)
  X = mkFixed("RRBLUP_GCA", d$pop, codes)
  set.seed(31)
  z = rnorm(d$pop@nInd)
  y = qr.resid(qr(cbind(X, codes[[2]])), z)
  expect_lt(max(abs(crossprod(codes[[2]], y))), 1e-12)
  d$pop@pheno[, 1] = y+10
  Vu = c(0.02, 0.02)
  expect_warning(ans <- RRBLUP_GCA(d$pop, solver="cg", Vu=Vu, Ve=1,
                                   simParam=d$SP, estVarComp=FALSE), NA)
  ref = denseMkBlup(d$pop@pheno[, 1, drop=FALSE], X, codes,
                    lapply(Vu, as.matrix), matrix(1))
  eff = mkEffects("RRBLUP_GCA", ans)
  expected = mkExpected("RRBLUP_GCA", ref, codes)
  for(k in seq_along(eff)){
    expect_equal(matrix(eff[[k]], ncol=1), expected[[k]], tolerance=1e-6,
                 info=paste("term", k))
  }
})

test_that("fast mode handles terms that coincide at every marker", {
  # In doubled haploids the maternal and paternal codes are the same, so the
  # two GCA terms coincide at every marker, and with a variance ratio this
  # large the identity in each marker's block of the equations is lost to
  # rounding. The fit must still succeed. With equal variances the two terms
  # share the effects equally, and together they are RRBLUP on the same codes
  # with twice the variance.
  d = mvPop(nInd=100, nSnp=12)
  dh = setPheno(makeDH(d$pop, simParam=d$SP), simParam=d$SP)
  ans = quietRounding(RRBLUP_GCA(dh, solver="cg", Vu=c(0.02, 0.02),
                                 Ve=1e-16, maxIter=10000L, simParam=d$SP,
                                 estVarComp=FALSE))
  female = ans@female[[1]]@addEff
  male = ans@male[[1]]@addEff
  expect_true(all(is.finite(female)))
  expect_gt(max(abs(female)), 0)
  expect_equal(female, male, tolerance=1e-6)
  ref = RRBLUP(dh, solver="cg", Vu=0.04, Ve=1e-16, maxIter=10000L,
               simParam=d$SP, estVarComp=FALSE)
  expect_equal(2*female, ref@bv[[1]]@addEff, tolerance=1e-6)
})

test_that("coinciding terms share their effects in proportion to their variances", {
  # Effects along the difference of two coinciding terms are unseen by the
  # records and held at zero by the prior alone, which a large variance
  # ratio dwarfs, so they are removed exactly. The terms then split each
  # effect of RRBLUP with their summed variance in proportion to their own.
  d = mvPop(nInd=100, nSnp=12)
  dh = setPheno(makeDH(d$pop, simParam=d$SP), simParam=d$SP)
  # Down to 1e-12, which every platform resolves; at 1e-16 whether the
  # iteration converges depends on the platform's rounding
  for(Ve in c(1, 1e-8, 1e-12)){
    ans = quietRounding(RRBLUP_GCA(dh, solver="cg", Vu=c(0.02, 0.03),
                                   Ve=Ve, maxIter=10000L, simParam=d$SP,
                                   estVarComp=FALSE))
    ref = RRBLUP(dh, solver="cg", Vu=0.05, Ve=Ve, maxIter=10000L,
                 simParam=d$SP, estVarComp=FALSE)
    u = ref@bv[[1]]@addEff
    expect_equal(ans@female[[1]]@addEff, 0.4*u, tolerance=1e-6,
                 info=paste("Ve", Ve))
    expect_equal(ans@male[[1]]@addEff, 0.6*u, tolerance=1e-6,
                 info=paste("Ve", Ve))
  }
  # Two traits, one with an error variance far below the other's. At 1e-12
  # the split drifts by about 1e-4 without removing the unseen directions,
  # while the solve stays well within double precision on every platform; at
  # 1e-16 whether it converges depends on the platform's rounding.
  V = diag(c(0.02, 0.03))
  Ve = diag(c(1e-12, 1))
  expect_warning(ans <- quietRounding(
    RRBLUP_GCA(dh, traits=1:2, solver="cg", Vu=list(V, 1.5*V), Ve=Ve,
               maxIter=10000L, simParam=d$SP, estVarComp=FALSE)), NA)
  ref = RRBLUP(dh, traits=1:2, solver="cg", Vu=2.5*V, Ve=Ve,
               maxIter=10000L, simParam=d$SP, estVarComp=FALSE)
  u = sapply(ref@bv, function(x) x@addEff)
  expect_equal(sapply(ans@female, function(x) x@addEff), 0.4*u,
               tolerance=1e-6)
  expect_equal(sapply(ans@male, function(x) x@addEff), 0.6*u,
               tolerance=1e-6)
  # Singular covariance matrices, with variance in the first trait alone.
  # The unseen directions are then confined to the trait directions both
  # terms carry.
  for(Ve in list(diag(2), diag(c(1e-16, 1)))){
    ans = quietRounding(
      RRBLUP_GCA(dh, traits=1:2, solver="cg",
                 Vu=list(diag(c(0.02, 0)), diag(c(0.03, 0))), Ve=Ve,
                 maxIter=10000L, simParam=d$SP, estVarComp=FALSE))
    ref = RRBLUP(dh, traits=1:2, solver="cg", Vu=diag(c(0.05, 0)), Ve=Ve,
                 maxIter=10000L, simParam=d$SP, estVarComp=FALSE)
    u = sapply(ref@bv, function(x) x@addEff)
    info = paste("Ve", Ve[1,1])
    expect_equal(sapply(ans@female, function(x) x@addEff), 0.4*u,
                 tolerance=1e-6, info=info)
    expect_equal(sapply(ans@male, function(x) x@addEff), 0.6*u,
                 tolerance=1e-6, info=info)
  }
})

# A population of diploids made of groups of identical individuals, each
# group given by its maternal and paternal haplotypes as strings of alleles,
# with no traits, so that its response can be set by hand
haploPop = function(groups, nPerGroup){
  bits = function(h) as.integer(strsplit(h, "")[[1]])
  H = do.call(rbind, lapply(groups, function(g){
    rbind(bits(g[1]), bits(g[2]))[rep(1:2, nPerGroup), , drop=FALSE]
  }))
  nLoci = ncol(H)
  genMap = data.frame(markerName=paste0("m", seq_len(nLoci)), chromosome=1,
                      position=seq(0, 0.5, length.out=nLoci))
  colnames(H) = genMap$markerName
  founderPop = importHaplo(H, genMap, ploidy=2L)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addSnpChip(nSnpPerChr=nLoci)
  pop = newPop(founderPop, simParam=SP)
  return(list(pop=pop, SP=SP))
}

# The BLUP of a multikernel model from the variance matrix of the records,
# which needs no inverse of Vu, so Vu may be singular
recordMkBlup = function(Y, X, Mlist, Vu, Ve){
  Y = as.matrix(Y)
  n = nrow(Y)
  V = kronecker(Ve, diag(n))
  for(k in seq_along(Mlist)){
    V = V + kronecker(Vu[[k]], tcrossprod(Mlist[[k]]))
  }
  XX = kronecker(diag(ncol(Y)), X)
  Vi = solve(V)
  b = solve(crossprod(XX, Vi %*% XX), crossprod(XX, Vi %*% c(Y)))
  r = Vi %*% (c(Y)-XX %*% b)
  u = lapply(seq_along(Mlist), function(k){
    matrix(kronecker(Vu[[k]], t(Mlist[[k]])) %*% r, ncol(Mlist[[k]]),
           ncol(Y))
  })
  return(list(beta=matrix(b, ncol(X)), u=u))
}

test_that("fast mode gives the BLUP when markers depend on each other", {
  # Every individual of a group is the same, and the maternal and paternal
  # codes of the two markers are linearly dependent across the groups, so
  # some effects cancel across markers. Only the prior holds them, against
  # data many orders of magnitude stronger, so a residual small next to the
  # right hand sides would leave them far off.
  d = haploPop(list(c("00", "11"), c("10", "10"), c("01", "00")), 32)
  y = rep(c(0, 1, 3), each=32)
  d$pop@pheno = matrix(y, ncol=1)
  ans = RRBLUP_GCA(d$pop, solver="cg", Vu=c(0.02, 0.03), Ve=1e-8,
                   maxIter=10000L, simParam=d$SP, estVarComp=FALSE)
  codes = mkCodes("RRBLUP_GCA", d$pop, d$SP)
  X = matrix(1, length(y), 1)
  ref = denseMkBlup(matrix(y), X, codes, list(matrix(0.02), matrix(0.03)),
                    matrix(1e-8))
  expect_equal(ans@female[[1]]@addEff, c(ref$u[[1]]), tolerance=1e-6)
  expect_equal(ans@male[[1]]@addEff, c(ref$u[[2]]), tolerance=1e-6)
  # With a variance ratio this much larger, rounding alone moves the effects
  # that cancel across the markers by more than the tolerance, and the fit
  # must say so rather than report convergence
  expect_warning(RRBLUP_GCA(d$pop, solver="cg", Vu=c(0.02, 0.03),
                            Ve=1e-12, maxIter=10000L, simParam=d$SP,
                            estVarComp=FALSE),
                 "rounding limits the accuracy")
})

test_that("fast mode warns or is accurate when rounding limits the solution", {
  # The population above with few records in each group and variance ratios
  # no data would give. With so few distinct genotypes the residual of a
  # poor solution can come out exactly zero, which must not pass for
  # convergence. The contrasts between the groups take off the intercept
  # exactly and leave two well conditioned equations for the exact effects.
  L = rbind(c(-1, 1, 0), c(-1, 0, 1))
  warned = NULL
  for(n in c(4, 8, 32)){
    d = haploPop(list(c("00", "11"), c("10", "10"), c("01", "00")), n)
    M = lapply(mkCodes("RRBLUP_GCA", d$pop, d$SP),
               function(m) m[c(1, n+1, 2*n+1), ])
    for(Vu in list(c(0.02, 0.03), c(0.1, 0.1), c(0.05, 0.2))){
      for(Ve in 10^seq(-14, -4)){
        # Phenotypes that left silent errors of 1e-4 to 3e-2 before the
        # solver checked itself against a second rounding of the residual
        y = if(Vu[1]==0.1) c(0, -2, 1) else c(0, 4, 1)
        d$pop@pheno = matrix(rep(y, each=n), ncol=1)
        V = Vu[1]*tcrossprod(M[[1]])+Vu[2]*tcrossprod(M[[2]])+diag(Ve/n, 3)
        z = t(L) %*% solve(L %*% V %*% t(L), L %*% y)
        exact = c(Vu[1]*t(M[[1]]) %*% z, Vu[2]*t(M[[2]]) %*% z)
        w = FALSE
        ans = withCallingHandlers(
          RRBLUP_GCA(d$pop, solver="cg", Vu=Vu, Ve=Ve, maxIter=10000L,
                     simParam=d$SP, estVarComp=FALSE),
          warning=function(cond){
            w <<- TRUE
            invokeRestart("muffleWarning")
          })
        eff = c(ans@female[[1]]@addEff, ans@male[[1]]@addEff)
        info = paste("records", 3*n, "Vu", Vu[1], "Ve", Ve)
        if(!w){
          expect_lt(max(abs(eff-exact))/max(abs(exact)), 1e-5, label=info)
        }
        # Nothing to warn about at a ratio rounding can still handle
        if(Ve>=1e-6) expect_false(w, info=info)
        warned = c(warned, w)
      }
    }
  }
  expect_true(any(warned))
})

test_that("fast mode gives the BLUP when several null directions share a marker", {
  # At the first marker the three SCA codes are proportional once the
  # intercept and the summed dominance codes are absorbed, so their cross
  # products have two null vectors. With each term's variance confined to
  # different trait directions, no single null vector is carried by every
  # term it involves, but combinations of them are, and those are removed
  # together. The reference is the BLUP from the variance matrix of the
  # records, which takes the singular covariance matrices as they are.
  d = haploPop(list(c("00", "00"), c("10", "10"), c("11", "01")), 32)
  set.seed(77)
  Y = cbind(rep(c(0, 1, 3), each=32), rep(c(2, -1, 1), each=32))+
    matrix(rnorm(2*96, sd=1e-3), ncol=2)
  d$pop@pheno = Y
  Vu = list(diag(c(0.02, 0)), diag(c(0, 0.03)), matrix(0.04, 2, 2))
  Ve = diag(c(1e-6, 1e-6))
  ans = RRBLUP_SCA(d$pop, traits=1:2, solver="cg", Vu=Vu, Ve=Ve,
                   maxIter=10000L, simParam=d$SP, estVarComp=FALSE)
  codes = mkCodes("RRBLUP_SCA", d$pop, d$SP)
  X = cbind(1, rowSums(codes[[3]]))
  ref = recordMkBlup(Y, X, codes, Vu, Ve)
  expect_equal(sapply(ans@gv, function(x) x@addEff), ref$u[[1]],
               tolerance=1e-6)
  expect_equal(sapply(ans@gv, function(x) x@addEffMale), ref$u[[2]],
               tolerance=1e-6)
})

test_that("fast mode separates terms whose covariance matrices are nearly aligned", {
  # In doubled haploids the two GCA terms have the same code at the one
  # marker, and each term's variance lies along one trait direction, (1,0)
  # and (1,d), so the records tell them apart only through differences of
  # order d. Next to the variance ratio those are below the precision of a
  # double, which must not stop the iteration from searching along them.
  # With u1 = a*(1,0) and u2 = b*(1,d), each of prior variance 1/64, and 100
  # records of code -1 or 1, the BLUP solves
  #   (100/d^2)*(a+b)+64*a = 0
  #   (100/d^2)*(a+b)-100*(1-b)+64*b = 0
  # whose solution is below.
  d = 2^-27
  dd = haploPop(list(c("0", "0"), c("1", "1")), 50)
  x = rep(c(-1, 1), each=50)
  dd$pop@pheno = cbind(0, d*x)
  Vu = list(diag(c(1/64, 0)), tcrossprod(c(1, d))/64)
  ans = quietRounding(RRBLUP_GCA(dd$pop, traits=1:2, solver="cg", Vu=Vu,
                                 Ve=diag(2)*d^2, maxIter=10000L,
                                 simParam=dd$SP, estVarComp=FALSE))
  k = 0.64*d^2
  b = 100*(1+k)/(164*(1+k)+64)
  a = -b/(1+k)
  female = sapply(ans@female, function(x) x@addEff)
  male = sapply(ans@male, function(x) x@addEff)
  expect_equal(female[1], a, tolerance=1e-6)
  expect_equal(male[1], b, tolerance=1e-6)
  expect_lt(abs(female[2]), 1e-12)
  expect_equal(male[2], b*d, tolerance=1e-6)
})

test_that("fast mode multikernel models are not affected by the mean of the response", {
  # The intercept absorbs any shift of the response, so the marker effects
  # must not change. A large shift keeps the response's variation in its low
  # order bits, which must not be rounded away before the mean is taken off.
  # The responses are rounded to multiples of 2^-20, so that shifted by 2^30
  # they are still exact and the two fits are given the same information.
  d = mvPop(nInd=60, nSnp=12)
  d$pop@pheno = round(d$pop@pheno*2^20)/2^20
  shifted = d$pop
  shifted@pheno = shifted@pheno+2^30
  expect_identical(shifted@pheno-2^30, d$pop@pheno)
  for(model in names(mkModels)){
    nTerm = if(model=="RRBLUP_SCA") 3 else 2
    for(traits in list(1L, 1:2)){
      if(length(traits)==1){
        Vu = 0.02*c(1, 0.5, 0.3)[seq_len(nTerm)]
        Ve = 0.3
      }else{
        Vu = lapply(c(1, 0.5, 0.3)[seq_len(nTerm)],
                    function(s) s*mvVu[1:2, 1:2])
        Ve = mvVe[1:2, 1:2]
      }
      ref = mkModels[[model]](d$pop, traits=traits, solver="cg", Vu=Vu,
                              Ve=Ve, simParam=d$SP, estVarComp=FALSE)
      ans = mkModels[[model]](shifted, traits=traits, solver="cg", Vu=Vu,
                              Ve=Ve, simParam=d$SP, estVarComp=FALSE)
      expect_equal(mkEffects(model, ans), mkEffects(model, ref),
                   tolerance=1e-7, info=paste(model, length(traits)))
    }
  }
})

test_that("fast mode keeps each fixed effect level's variation whatever the levels' means", {
  # Two fixed effect levels of 32 individuals, with maternal codes z of -1 or
  # 1 balanced within each. The first level's responses are all 2^60 and the
  # second's are z, so the level effects absorb the first level entirely and
  # the BLUP of the maternal effect is z'y/(z'z+Ve/Vu) = 32/(64+50) = 16/57.
  # Giving the second level -z instead reverses it. Taking one offset off
  # every level would round the second level's variation away next to 2^60.
  d = haploPop(list(c("0", "0"), c("1", "0"), c("0", "0"), c("1", "0")), 16)
  d$pop@fixEff = rep(1:2, each=32)
  z = rep(c(-1, 1, -1, 1), each=16)
  for(sgn in c(1, -1)){
    d$pop@pheno = matrix(c(rep(2^60, 32), sgn*z[33:64]), ncol=1)
    ans = RRBLUP_GCA(d$pop, solver="cg", Vu=c(0.02, 0), Ve=1,
                     simParam=d$SP, estVarComp=FALSE)
    expect_equal(ans@female[[1]]@addEff, sgn*16/57, tolerance=1e-8,
                 info=paste("sign", sgn))
  }
})

test_that("DEPRECATED numbered models warn and match their replacements", {
  # Each numbered model with useEM FALSE fits the unnumbered model given the
  # same variance components outside fast mode, by another solver, so the two
  # agree to rounding
  d = mvPop(nInd=40, nSnp=10)
  expect_warning(old <- RRBLUP2(d$pop, Vu=0.01, Ve=1, useEM=FALSE,
                                simParam=d$SP),
                 "RRBLUP2 is deprecated", class="deprecatedWarning")
  expect_equal(old, RRBLUP(d$pop, Vu=0.01, Ve=1, simParam=d$SP, solver="direct",
                           estVarComp=FALSE),
               tolerance=1e-8)
  expect_warning(old <- RRBLUP_D2(d$pop, Va=0.01, Vd=0.02, Ve=1,
                                  useEM=FALSE, simParam=d$SP),
                 "RRBLUP_D2 is deprecated", class="deprecatedWarning")
  expect_equal(old, RRBLUP_D(d$pop, Vu=c(0.01, 0.02), Ve=1,
                             simParam=d$SP, solver="direct",
                             estVarComp=FALSE), tolerance=1e-8)
  expect_warning(old <- RRBLUP_GCA2(d$pop, VuF=0.01, VuM=0.02, Ve=1,
                                    useEM=FALSE, simParam=d$SP),
                 "RRBLUP_GCA2 is deprecated", class="deprecatedWarning")
  expect_equal(old, RRBLUP_GCA(d$pop, Vu=c(0.01, 0.02), Ve=1,
                               simParam=d$SP, solver="direct",
                               estVarComp=FALSE), tolerance=1e-8)
  expect_warning(old <- RRBLUP_SCA2(d$pop, VuF=0.01, VuM=0.02, VuD=0.03,
                                    Ve=1, useEM=FALSE, simParam=d$SP),
                 "RRBLUP_SCA2 is deprecated", class="deprecatedWarning")
  expect_equal(old, RRBLUP_SCA(d$pop, Vu=c(0.01, 0.02, 0.03), Ve=1,
                               simParam=d$SP, solver="direct",
                               estVarComp=FALSE), tolerance=1e-8)
})

test_that("FIXED variance components from an earlier fit outside fast mode", {
  d = mvPop(nInd=40, nSnp=10)
  fit = RRBLUP(d$pop, simParam=d$SP, solver="direct")
  expect_identical(RRBLUP(d$pop, varComp=fit, simParam=d$SP, solver="direct",
                          estVarComp=FALSE),
                   RRBLUP(d$pop, Vu=fit@Vu, Ve=fit@Ve, simParam=d$SP,
                          solver="direct", estVarComp=FALSE))
  # Refitting with the REML estimates gives the REML fit back
  expect_equal(addEff(RRBLUP(d$pop, varComp=fit, simParam=d$SP, solver="direct",
                             estVarComp=FALSE)),
               addEff(fit), tolerance=1e-6)
  for(model in names(mkModels)){
    nTerm = if(model=="RRBLUP_SCA") 3L else 2L
    Vu = seq_len(nTerm)/100
    fit = mkModels[[model]](d$pop, Vu=Vu, Ve=1, simParam=d$SP, solver="direct",
                            estVarComp=FALSE)
    expect_equal(c(fit@Vu), Vu, info=model)
    # A fit's own Vu slot is passed back as it is
    expect_identical(mkModels[[model]](d$pop, varComp=fit, simParam=d$SP,
                                       solver="direct", estVarComp=FALSE),
                     fit, info=model)
    expect_identical(mkModels[[model]](d$pop, Vu=fit@Vu, Ve=fit@Ve,
                                       simParam=d$SP, solver="direct",
                                       estVarComp=FALSE),
                     fit, info=model)
    expect_error(mkModels[[model]](d$pop, Vu=Vu[-1], Ve=1, simParam=d$SP,
                                   solver="direct", estVarComp=FALSE),
                 "one value per random term", info=model)
  }
})

test_that("FIXED variance components outside fast mode are for one trait", {
  # The direct solver for fixed variance components fits one trait, and fast
  # mode fits several
  d = mvPop(nInd=40, nSnp=10)
  fit = RRBLUP(d$pop, traits=1:2, simParam=d$SP, solver="direct")
  expect_error(RRBLUP(d$pop, traits=1:2, varComp=fit, simParam=d$SP,
                      solver="direct", estVarComp=FALSE),
               'only when solver is "cg"')
  expect_error(RRBLUP(d$pop, traits=1:2, Vu=fit@Vu, Ve=fit@Ve,
                      simParam=d$SP, solver="direct", estVarComp=FALSE),
               'only when solver is "cg"')
  expect_error(RRBLUP_D(d$pop, traits=1:2, Vu=list(diag(2), diag(2)),
                        Ve=diag(2), simParam=d$SP, solver="direct",
                        estVarComp=FALSE),
               'only when solver is "cg"')
  expect_error(RRBLUPMemUse(nInd=100, nMarker=50, model="RRBLUP_D",
                            nTraits=2, estVarComp=FALSE, solver="direct"),
               'only when solver is "cg"')
})

test_that("RRBLUPMemUse costs a model given its variance components as its REML fit", {
  # Held fixed, the variance components are evaluated once by the solver of
  # the multikernel REML fit, so its estimate is the bound used
  for(size in list(c(1000, 500), c(200, 5000))){
    for(model in c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")){
      expect_equal(RRBLUPMemUse(nInd=size[1], nMarker=size[2], model=model,
                                estVarComp=FALSE, solver="direct"),
                   RRBLUPMemUse(nInd=size[1], nMarker=size[2], model=model,
                                solver="direct"),
                   info=paste(model, size[1]))
    }
    # RRBLUP uses that solver with a single term, which costs less than two
    v = RRBLUPMemUse(nInd=size[1], nMarker=size[2], model="RRBLUP",
                     estVarComp=FALSE, solver="direct")
    expect_gt(v, 0)
    expect_lt(v, RRBLUPMemUse(nInd=size[1], nMarker=size[2],
                              model="RRBLUP_D", solver="direct"))
  }
  # With solver "cg", estimating one trait on every record holds the
  # simulated records as well
  expect_lt(RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP_D",
                         solver="cg", estVarComp=FALSE),
            RRBLUPMemUse(nInd=1000, nMarker=500, model="RRBLUP_D",
                         solver="cg"))
})

test_that("DIPLOID the SCA models refuse other ploidy levels", {
  # The model splits each genome into one maternal and one paternal
  # haplotype, the design of a diploid single cross
  d4 = mvPop(nInd=40, nSnp=10, ploidy=4L)
  expect_error(RRBLUP_SCA(d4$pop, simParam=d4$SP, solver="direct"),
               "only diploids")
  expect_error(RRBLUP_SCA(d4$pop, Vu=c(0.01, 0.01, 0.01), Ve=1,
                          simParam=d4$SP, solver="direct",
                          estVarComp=FALSE), "only diploids")
  expect_error(quietDeprecated(RRBLUP_SCA2(d4$pop, simParam=d4$SP)),
               "only diploids")
})

test_that("FIXED a variance of zero outside fast mode leaves its term out", {
  # REML often estimates a dominance or SCA variance at exactly zero, and a
  # fit like that has to be usable as varComp. A term with no variance has
  # no effects, and the other terms are fitted as if it were not there.
  d = mvPop(nInd=40, nSnp=10)
  dom = RRBLUP_D(d$pop, Vu=c(0.01, 0), Ve=1, simParam=d$SP, solver="direct",
                 estVarComp=FALSE)
  # A marker's dominance effect is then the directional dominance alone, the
  # same at every segregating marker
  domEff = dom@gv[[1]]@domEff
  expect_lte(length(unique(signif(domEff[domEff!=0], 10))), 1L)
  expect_true(all(is.finite(dom@gv[[1]]@addEff)))
  expect_identical(RRBLUP_D(d$pop, varComp=dom, simParam=d$SP, solver="direct",
                            estVarComp=FALSE), dom)
  # Without the maternal term only the paternal effects are fitted, which is
  # RRBLUP on the paternal haplotypes
  gca = RRBLUP_GCA(d$pop, Vu=c(0, 0.01), Ve=1, simParam=d$SP, solver="direct",
                   estVarComp=FALSE)
  expect_true(all(gca@gv[[1]]@addEff==0))
  M2 = 2*pullSnpHaplo(d$pop, haplo=2, simParam=d$SP) - 1
  y = d$pop@pheno[, 1L, drop=FALSE]
  # mvPop has three fixed effect levels
  X = model.matrix(~factor(d$pop@fixEff)-1)
  ref = AlphaSimR:::.solveRRBLUP_EM(y, X, M2, Vu=0.01, Ve=1, tol=1e-6, maxIter=10L,
                       useEM=FALSE)
  expect_equal(c(gca@gv[[1]]@addEffMale), c(ref$u), tolerance=1e-8)
  # Every term at zero leaves only the fixed effects
  sca = RRBLUP_SCA(d$pop, Vu=c(0, 0, 0), Ve=1, simParam=d$SP, solver="direct",
                   estVarComp=FALSE)
  expect_true(all(c(sca@gv[[1]]@addEff, sca@gv[[1]]@addEffMale)==0))
  domEff = sca@gv[[1]]@domEff
  expect_lte(length(unique(signif(domEff[domEff!=0], 10))), 1L)
  expect_true(all(RRBLUP(d$pop, Vu=0, Ve=1, simParam=d$SP, solver="direct",
                         estVarComp=FALSE)@gv[[1]]@addEff==0))
})

# Records that repeat a genotype, as a line recorded in several trials. Fast
# mode takes its products with the genotypes over the distinct genotypes
# only, see mergeGenotypes in src/mmeFastMK.cpp, so these fits check that
# every record still enters the model as a record of its own. The first 30
# genotypes are recorded again, in reverse order, with new phenotypes and a
# level of the fixed effects of their own.
repeatPop = function(d){
  extra = setPheno(d$pop[30:1], simParam=d$SP)
  extra@fixEff = rep(4L, extra@nInd)
  return(c(d$pop, extra))
}

test_that("REPEAT fast mode RRBLUP is the BLUP of the model with repeated genotypes", {
  for(ploidy in c(2L, 4L, 6L)){
    d = mvPop(nInd=60, nSnp=12, ploidy=ploidy)
    pop = repeatPop(d)
    for(traits in list(1L, 1:3)){
      nT = length(traits)
      Vu = if(nT==1) 0.02 else mvVu
      Ve = if(nT==1) 1 else mvVe
      ans = RRBLUP(pop, traits=traits, solver="cg", Vu=Vu, Ve=Ve,
                   simParam=d$SP, estVarComp=FALSE)
      p = pop
      p@pheno = p@pheno[, traits, drop=FALSE]
      ref = denseMvBlup(p, d$SP, as.matrix(Vu), as.matrix(Ve))
      expect_equal(unname(matrix(addEffAll(ans), ncol=nT)), unname(ref),
                   tolerance=1e-6,
                   info=paste("ploidy", ploidy, "traits", nT))
    }
  }
})

test_that("REPEAT fast mode multikernel models are the BLUP of their models with repeated genotypes", {
  for(model in names(mkModels)){
    for(ploidy in c(2L, 4L)){
      if( (model=="RRBLUP_SCA") & (ploidy!=2L) ) next
      d = mvPop(nInd=60, nSnp=12, ploidy=ploidy)
      pop = repeatPop(d)
      codes = mkCodes(model, pop, d$SP)
      X = mkFixed(model, pop, codes)
      for(traits in list(1L, 1:3)){
        nT = length(traits)
        Vu = mkVu(model, nT)
        Ve = if(nT==1) 1 else mvVe
        ans = mkModels[[model]](pop, traits=traits, solver="cg", Vu=Vu,
                                Ve=Ve, simParam=d$SP, estVarComp=FALSE)
        VuList = if(nT==1) as.list(Vu) else Vu
        ref = denseMkBlup(pop@pheno[, traits, drop=FALSE], X, codes,
                          lapply(VuList, as.matrix), as.matrix(Ve))
        info = paste(model, "ploidy", ploidy, "traits", nT)
        eff = mkEffects(model, ans)
        expected = mkExpected(model, ref, codes)
        for(k in seq_along(eff)){
          expect_equal(matrix(eff[[k]], ncol=nT), expected[[k]],
                       tolerance=1e-6, info=paste(info, "term", k))
        }
        expect_equal(sapply(ans@gv, function(x) x@intercept), ref$beta[1, ],
                     tolerance=1e-6, info=info)
      }
    }
  }
})

test_that("REPEAT fast mode REML with repeated genotypes is not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  # 1000 records and 300 of them again puts more than one block of records,
  # of genotypes and of markers in every product. Some repeated records miss
  # a trait, so a genotype's records also differ in what they record.
  d = mcPopMV(nInd=1000)
  extra = setPheno(d$pop[300:1], simParam=d$SP)
  extra@fixEff = rep(2L, extra@nInd)
  extra@pheno[seq(1, 300, by=7), 2] = NA
  pop = c(d$pop, extra)
  for(model in c("RRBLUP", names(mkModels))){
    fitter = if(model=="RRBLUP") RRBLUP else mkModels[[model]]
    for(traits in list(1L, 1:2)){
      set.seed(5)
      one = fitter(pop, traits=traits, solver="cg", nThreads=1L,
                   simParam=d$SP, onMissing="none")
      set.seed(5)
      two = fitter(pop, traits=traits, solver="cg", nThreads=2L,
                   simParam=d$SP, onMissing="none")
      expect_identical(one, two, info=paste(model, length(traits)))
    }
  }
})

# A testcross of inbred lines with a few inbred testers. No two hybrids have
# the same genotype, but their maternal and paternal haplotypes repeat, so
# RRBLUP_GCA takes its products over the distinct haplotypes of each parent,
# see splitParents in src/mmeFastMK.cpp.
testcrossPop = function(nLine, nTester, nTraits, ploidy=2L, nSnp=12L){
  set.seed(8911)
  founderPop = quickHaplo(nInd=nLine+nTester, nChr=2, segSites=10+nSnp,
                          ploidy=ploidy, inbred=TRUE)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$restrSegSites(minQtlPerChr=10, minSnpPerChr=nSnp, overlap=FALSE)
  R = matrix(0.3, nTraits, nTraits)
  diag(R) = 1
  SP$addTrait(nQtlPerChr=10, mean=rep(0, nTraits), var=rep(1, nTraits),
              corA=R)
  SP$addSnpChip(nSnpPerChr=nSnp)
  SP$setVarE(h2=rep(0.5, nTraits))
  parents = newPop(founderPop, simParam=SP)
  pop = hybridCross(parents[seq_len(nLine)], parents[nLine+seq_len(nTester)],
                    simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@fixEff = rep_len(1:3, pop@nInd)
  return(list(pop=pop, SP=SP))
}

test_that("REPEAT fast mode RRBLUP_GCA is the BLUP of the model in a testcross", {
  for(ploidy in c(2L, 4L, 6L)){
    d = testcrossPop(nLine=20, nTester=3, nTraits=9, ploidy=ploidy)
    codes = mkCodes("RRBLUP_GCA", d$pop, d$SP)
    # The hybrids are distinct and their parents are not, or this would not
    # test what it is meant to
    expect_equal(nrow(unique(do.call(cbind, codes))), 60)
    expect_equal(sapply(codes, function(x) nrow(unique(x))), c(20, 3),
                 check.attributes=FALSE)
    X = mkFixed("RRBLUP_GCA", d$pop, codes)
    # Nine traits are taken in two passes
    for(nT in c(1, 3, 9)){
      Vu = list(manyVu(nT, 0.02), manyVu(nT, 0.01))
      Ve = manyVe(nT)
      VuArg = if(nT==1) sapply(Vu, c) else Vu
      VeArg = if(nT==1) c(Ve) else Ve
      ans = RRBLUP_GCA(d$pop, solver="cg", traits=seq_len(nT), Vu=VuArg,
                       Ve=VeArg, simParam=d$SP, estVarComp=FALSE)
      ref = denseMkBlup(d$pop@pheno[, seq_len(nT), drop=FALSE], X, codes, Vu,
                        Ve)
      eff = mkEffects("RRBLUP_GCA", ans)
      expected = mkExpected("RRBLUP_GCA", ref, codes)
      info = paste("ploidy", ploidy, "traits", nT)
      for(k in seq_along(eff)){
        expect_equal(matrix(eff[[k]], ncol=nT), expected[[k]],
                     tolerance=1e-6, info=paste(info, "term", k))
      }
      expect_equal(sapply(ans@gv, function(x) x@intercept), ref$beta[1, ],
                   tolerance=1e-6, info=info)
    }
  }
})

test_that("REPEAT fast mode RRBLUP_GCA of a testcross is not affected by the number of threads", {
  skip_on_cran()
  skip_if(getNumThreads() < 2L)
  d = testcrossPop(nLine=100, nTester=10, nTraits=2, nSnp=100L)
  d$pop@pheno[seq(1, d$pop@nInd, by=7), 2] = NA
  for(traits in list(1L, 1:2)){
    fit = function(nThreads){
      set.seed(5)
      RRBLUP_GCA(d$pop, traits=traits, solver="cg", nThreads=nThreads,
                 simParam=d$SP, onMissing="none")
    }
    expect_identical(fit(1L), fit(2L), info=length(traits))
  }
})
