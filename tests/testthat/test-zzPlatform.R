# TEMPORARY: prints checksums of large simulations, to compare between the
# logs of the platforms. Remove before merging.
test_that("TEMPORARY large platform comparison", {
  skip_on_cran()
  say = function(...) cat("\nBIGCMP", ..., "\n")
  md5 = function(x){
    f = tempfile(); on.exit(unlink(f)); writeBin(x, f)
    unname(tools::md5sum(f))
  }
  genoSum = function(pop) md5(as.raw(unlist(lapply(pop@geno, as.integer))))
  num = function(x) sprintf("%.17g", x)
  run = function(name, nInd, nSites, nProg, ploidy=2L, setup=function(SP) NULL){
    set.seed(9001)
    f = quickHaplo(nInd=nInd, nChr=10, segSites=nSites, ploidy=ploidy)
    SP = SimParam$new(f)
    SP$nThreads = 1L
    setup(SP)
    pop = newPop(f, simParam=SP)
    for(i in 1:5){
      pop = randCross(pop, nCrosses=nProg, simParam=SP)
      say(name, "cycle", i, "meioses", 2*nProg*10, genoSum(pop))
    }
    if(ploidy == 2L) say(name, "DH", genoSum(makeDH(pop[1:1000], nDH=5, simParam=SP)))
  }
  say("platform", R.version$platform)
  run("default", 200, 5000, 20000)
  run("haldane", 200, 5000, 20000, setup=function(SP) SP$v = 1)
  run("mixed", 200, 5000, 20000, setup=function(SP){ SP$v = 4.3; SP$p = 0.2 })
  run("tetraploid", 100, 2000, 5000, ploidy=4L,
      setup=function(SP) SP$quadProb = 0.5)

  # Selection on phenotypes and on predictions, where a difference in
  # rounding could change who is selected
  set.seed(9002)
  f = quickHaplo(nInd=200, nChr=10, segSites=1000)
  SP = SimParam$new(f)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=100, meanDD=0.2, varDD=0.1)
  SP$addSnpChip(100)
  SP$setVarE(h2=0.3)
  pop = newPop(f, simParam=SP)
  for(i in 1:30){
    pop = selectCross(pop, nInd=50, nCrosses=1000, simParam=SP)
    if(i %% 5 == 0) say("selection cycle", i, genoSum(pop), num(mean(gv(pop))),
                        num(mean(pheno(pop))))
  }
  for(i in 1:3){
    pop = setEBV(pop, RRBLUP(pop, simParam=SP), simParam=SP)
    pop = selectCross(pop, nInd=50, nCrosses=1000, use="ebv", simParam=SP)
    say("RRBLUP cycle", i, genoSum(pop), num(mean(gv(pop))))
  }
  for(species in c("GENERIC", "MAIZE")) for(seed in 1:3){
    set.seed(seed)
    f = runMacs(nInd=50, nChr=2, segSites=500, species=species, nThreads=1L)
    say("runMacs", species, seed, genoSum(f), num(sum(unlist(f@genMap))))
  }
  expect_true(TRUE)
})
