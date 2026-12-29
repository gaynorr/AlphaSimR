context("simFounders")

# A small model, so that most of these tests take a fraction of a second
smallModel = function(...){
  args = list(Ne=100, histNe=1000, histGen=50, bp=1e6, genLen=0.1,
              mutRate=1e-7)
  new = list(...)
  args[names(new)] = new
  do.call(founderModel, args)
}

endsMap = data.frame(phys=c(0,0.2,0.8,1), gen=c(0,0.45,0.55,1))

# Haplotypes of one chromosome, one row each. An inbred individual has the
# same haplotype several times and is given one row.
getHaplos = function(pop, chr=1){
  H = pullSegSiteHaplo(pop, chr=chr)
  if(pop@inbred){
    H = H[seq(1, nrow(H), by=pop@ploidy),,drop=FALSE]
  }
  storage.mode(H) = "double"
  H
}

# Mean number of generations since two haplotypes shared an ancestor, from
# integrating the probability that they have not yet done so
meanPairTime = function(Ne, histNe=NULL, histGen=NULL){
  size = c(Ne,histNe)
  time = c(0,histGen,Inf)
  apart = 1
  total = 0
  for(i in seq_along(size)){
    left = exp(-(time[i+1]-time[i])/(2*size[i]))
    total = total + apart*2*size[i]*(1-left)
    apart = apart*left
  }
  total
}

# Expected share of differences per site between two haplotypes of a preset
presetDiversity = function(name){
  m = AlphaSimR:::.founderPresets[[name]]
  2*m$mutRate*meanPairTime(m$Ne, m$histNe, m$histGen)
}

# Adds up a value for each site over each chromosome
sumByChr = function(pop, x){
  chr = factor(rep(seq_len(pop@nChr), pop@nLoci), levels=seq_len(pop@nChr))
  as.vector(rowsum(x, chr, reorder=TRUE)[,1])
}

# 1. The population returned ----

test_that("OUTPUT is a valid MapPop with the requested dimensions", {
  set.seed(1)
  pop = simFounders(nInd=7, nChr=3, segSites=c(10,17,8), model=smallModel(),
                    nThreads=1L)
  expect_true(validObject(pop))
  expect_equal(pop@nInd, 7L)
  expect_equal(pop@nChr, 3L)
  expect_equal(pop@ploidy, 2L)
  expect_equal(pop@nLoci, c(10L,17L,8L))
  expect_equal(unname(lengths(pop@genMap)), c(10L,17L,8L))
  expect_equal(names(pop@genMap[[2]])[17], "2_17")
  expect_equal(pop@genLen, rep(0.1,3))
  expect_equal(pop@centromere, rep(0.05,3))
  for(chr in 1:3){
    expect_equal(dim(getHaplos(pop, chr)), c(14L, pop@nLoci[chr]))
    expect_false(is.unsorted(pop@genMap[[chr]], strictly=TRUE))
    expect_true(all(pop@genMap[[chr]]>=0 & pop@genMap[[chr]]<=0.1))
  }
})

test_that("OUTPUT sites all segregate", {
  set.seed(2)
  freq = colMeans(getHaplos(simFounders(nInd=5, model=smallModel(),
                                        nThreads=1L)))
  expect_gt(length(freq), 10)
  expect_true(all(freq>0 & freq<1))
})

test_that("OUTPUT can start a simulation", {
  set.seed(3)
  pop = simFounders(nInd=4, nChr=2, segSites=20, model=smallModel(),
                    nThreads=1L)
  SP = SimParam$new(pop)
  SP$nThreads = 1L
  SP$addTrait(5)
  progeny = randCross(newPop(pop, simParam=SP), nCrosses=3, simParam=SP)
  expect_equal(progeny@nInd, 3L)
})

test_that("INBRED individuals have identical chromosome copies", {
  set.seed(4)
  pop = simFounders(nInd=5, segSites=20, inbred=TRUE, ploidy=4L,
                    model=smallModel(), nThreads=1L)
  expect_true(pop@inbred)
  H = pullSegSiteHaplo(pop)
  expect_equal(nrow(H), 20L)
  first = rep(seq(1, 20, by=4), each=4)
  expect_equal(unname(H), unname(H[first,]))
  # The copies are of different haplotypes in different individuals
  expect_gt(nrow(unique(H)), 1)
})

test_that("SEGSITES of NULL can return a chromosome without sites", {
  set.seed(5)
  pop = simFounders(nInd=2, nChr=2, model=smallModel(mutRate=1e-15),
                    nThreads=1L)
  expect_equal(pop@nLoci, c(0L,0L))
})

test_that("GENLEN of zero gives a chromosome without recombination", {
  set.seed(6)
  pop = simFounders(nInd=10, model=smallModel(genLen=0), nThreads=1L)
  H = getHaplos(pop)[,1:30]
  # Without recombination no pair of sites has all four combinations of
  # alleles
  nComb = combn(ncol(H), 2, function(i) nrow(unique(H[,i])))
  expect_true(all(nComb<4))
  expect_true(all(pop@genMap[[1]]==0))
})

# 2. Reproducibility ----

test_that("SEED gives the same founders again", {
  run = function(seed, nThreads=1L){
    set.seed(seed)
    simFounders(nInd=6, nChr=4, segSites=30, model=smallModel(recMap=endsMap),
                nThreads=nThreads)
  }
  expect_identical(run(7), run(7))
  expect_false(identical(run(7), run(8)))
})

test_that("SEED gives the same founders with any number of threads", {
  skip_if(getNumThreads() < 2)
  run = function(nThreads){
    set.seed(9)
    simFounders(nInd=6, segSites=c(30,20,10),
                model=smallModel(bp=c(1e6,5e5,2e6), genLen=c(0.1,0.05,0.2)),
                nThreads=nThreads)
  }
  expect_identical(run(1L), run(2L))
})

test_that("SEED advances R's random number stream", {
  set.seed(10)
  pop1 = simFounders(nInd=4, segSites=20, model=smallModel(), nThreads=1L)
  pop2 = simFounders(nInd=4, segSites=20, model=smallModel(), nThreads=1L)
  expect_false(identical(pop1@geno, pop2@geno))
})

# 3. Models ----

test_that("MODEL sets each chromosome's length, centromere and map", {
  set.seed(11)
  model = smallModel(bp=c(1e6,2e6), genLen=c(0.1,0.3), centromere=c(0.2,0.5),
                     recMap=list(endsMap, data.frame(phys=0:1,gen=0:1)))
  pop = simFounders(nInd=4, segSites=20, model=model, nThreads=1L)
  expect_equal(pop@nChr, 2L)
  expect_equal(pop@genLen, c(0.1,0.3))
  # The first centromere is where the map changes, at 0.45 of its length
  expect_equal(pop@centromere, c(0.045,0.15))
})

test_that("PRESET names work in any case and set the genome", {
  presets = AlphaSimR:::.founderPresets
  nChr = c(generic=1, cattle=29, maizeLandrace=10, maizeElite=10,
           wheatLandraceAB=14, wheatLandraceD=7, wheatEliteAB=14,
           wheatEliteD=7, soybeanLandrace=20, soybeanElite=20, riceIndica=12,
           riceJaponica=12, barleyLandrace=7, barleyElite=7, oat=21,
           rapeseedA=10, rapeseedC=9, cottonLandraceA=13, cottonLandraceD=13,
           cottonEliteA=13, cottonEliteD=13, potato=12, pig=18, sheep=26,
           chickenBroiler=38, chickenLayer=38)
  expect_equal(names(presets), names(nChr))
  for(i in seq_along(presets)){
    whole = founderPreset(toupper(names(presets)[i]))
    one = AlphaSimR:::.getFounderPreset(names(presets)[i], FALSE)
    expect_length(whole$bp, nChr[i])
    expect_length(one$bp, 1)
    # The one chromosome is the average of the others
    expect_equal(one$bp, mean(whole$bp), tolerance=1e-6)
    expect_equal(one$genLen, mean(whole$genLen), tolerance=1e-6)
    expect_true(all(whole$centromere>=0 & whole$centromere<=1))
    # A typing error in a length would give an unusual recombination rate. The
    # range is that of these species, in Morgans per base pair.
    rate = whole$genLen/whole$bp
    expect_true(all(rate>1e-9 & rate<3e-7))
    # Each is a model that founderModel accepts
    fields = names(formals(founderModel))
    expect_silent(do.call(founderModel, unclass(whole)[intersect(names(whole),fields)]))
    expect_equal(whole$histNe, one$histNe)
    nEpochs = length(whole$histNe)+1
    expect_true(is.null(whole$histRec) || length(whole$histRec)==nEpochs)
    expect_true(is.null(whole$secondNe) || length(whole$secondNe)==nEpochs)
  }
})

test_that("PRESET chromosomes are alike unless founderPreset is used", {
  set.seed(24)
  run = function(...) simFounders(nInd=4, inbred=TRUE, nThreads=1L, ...)
  pop = run(nChr=7, segSites=5, model="wheatEliteD")
  expect_equal(pop@genLen, rep(11.485/7,7))
  expect_equal(pop@nLoci, rep(5L,7))
  expect_equal(run(segSites=5, model="wheatEliteD")@nChr, 1L)
  model = founderPreset("wheatEliteD")
  pop = run(segSites=1:7, model=model)
  expect_equal(pop@genLen, model$genLen)
  expect_equal(pop@nLoci, 1:7)
  expect_equal(length(unique(pop@centromere/pop@genLen)), 7L)
})

test_that("PRESET models are checked after they are changed", {
  run = function(...){
    model = founderPreset("maizeElite")
    new = list(...)
    model[names(new)] = new
    simFounders(nInd=4, segSites=5, model=model, nThreads=1L)
  }
  expect_error(run(Ne=-1), "Ne must be")
  expect_error(run(histNe=1000, histGen=10), "histRec must have")
  expect_error(run(secondNe=5), "secondNe must have")
  expect_error(run(split=-1), "split must be")
  expect_error(run(mutrate=1), "unknown elements: mutrate")
})

test_that("PRESET of every kind runs", {
  # Chromosomes a thousandth as long keep this quick. The shortest of them can
  # be left with hardly any sites, so all are kept.
  for(name in names(AlphaSimR:::.founderPresets)){
    model = founderPreset(name)
    model$bp = model$bp/1000
    model$genLen = model$genLen/1000
    set.seed(12)
    pop = simFounders(nInd=6, inbred=TRUE, model=model,
                      ploidy=if(is.null(model$ploidy)) 2L else model$ploidy,
                      mapWeight=0, nThreads=1L)
    expect_true(validObject(pop))
    expect_equal(pop@nChr, length(model$bp))
    expect_equal(pop@genLen, model$genLen)
    expect_gt(sum(pop@nLoci), 0)
  }
})

test_that("PRESET histories have the diversity they were made for", {
  diversity = presetDiversity
  # The D genome of common wheat in Niu et al. (2023), and the 29.1 percent
  # that elite wheat has lost since the landraces
  expect_equal(diversity("wheatLandraceD"), 0.000201, tolerance=0.01)
  expect_equal(diversity("wheatEliteD")/diversity("wheatLandraceD"), 0.709,
               tolerance=0.01)
  expect_equal(diversity("wheatEliteAB")/diversity("wheatLandraceAB"), 0.709,
               tolerance=0.01)
  # Shared breeding loses 5 percent and the first group another 27 percent
  expect_equal(diversity("maizeElite")/diversity("maizeLandrace"), 0.95*0.73,
               tolerance=0.01)
})

test_that("PRESET diversity of each species is the published one", {
  # The history of maizeLandrace is used as published and gives more than the
  # 0.0069 that was observed
  published = c(maizeLandrace=0.0119, soybeanLandrace=0.0012, soybeanElite=0.0012*0.72,
                riceIndica=0.0016, riceJaponica=0.0006,
                barleyLandrace=0.0058*0.73, barleyElite=0.0058*0.73*0.98,
                oat=0.00103, rapeseedA=0.00054, rapeseedC=0.000497,
                cottonLandraceA=0.00209, cottonLandraceD=0.00209,
                cottonEliteA=0.00103, cottonEliteD=0.00103, pig=0.00165,
                sheep=0.00105, chickenBroiler=0.004)
  for(name in names(published)){
    m = founderPreset(name)
    expect_equal(2*m$mutRate*meanPairTime(m$Ne, m$histNe, m$histGen),
                 published[[name]], tolerance=0.01, info=name)
  }
  # A population of tetraploids has twice the chromosome copies
  m = founderPreset("potato")
  expect_equal(2*m$mutRate*meanPairTime(2*m$Ne, 2*m$histNe, m$histGen), 0.018,
               tolerance=0.01)
})

test_that("PRESET chromosomes add up to the published genetic lengths", {
  # In Morgans. A single wrong length in a table changes the total.
  total = c(cattle=24.01, maizeLandrace=14.76, wheatEliteAB=23.578,
            wheatEliteD=11.485, soybeanElite=25.467, riceIndica=14.308,
            barleyElite=11.373, oat=26.883, rapeseedA=11.935, rapeseedC=12.839,
            cottonEliteA=17.268, cottonEliteD=16.531, potato=8.22, pig=19.54)
  for(name in names(total)){
    expect_equal(sum(founderPreset(name)$genLen), total[[name]],
                 tolerance=1e-3, info=name)
  }
})

test_that("PRESET recombination was higher before selfing evolved", {
  # Inbreeding fell from 0.98 to 0.85 in soybean and from 0.54 to 0 in rapeseed
  # looking back in time, and recombination is proportional to one minus it
  m = founderPreset("soybeanLandrace")
  expect_equal(m$histRec, ifelse(c(0,m$histGen)>=15000, 0.15/0.02, 1))
  m = founderPreset("rapeseedA")
  expect_equal(m$histRec, c(1, 1, 1, 1/0.46))
})

test_that("PRESET chromosome 2 of potato recombines only away from its start", {
  map = founderPreset("potato")$recMap[[2]]
  expect_lt(approx(map$phys, map$gen, 0.3)$y, 0.01)
})

test_that("PRESET for potato needs tetraploids", {
  expect_error(simFounders(nInd=2, segSites=5, model="potato"), "ploidy=4")
  set.seed(27)
  model = AlphaSimR:::.getFounderPreset("potato", FALSE)
  model$bp = model$bp/1000
  model$genLen = model$genLen/1000
  pop = simFounders(nInd=2, segSites=5, model=model, ploidy=4L, nThreads=1L)
  expect_equal(pop@ploidy, 4L)
})

test_that("PRESET recombination of livestock is lowest in the middle", {
  rates = function(x) diff(x$gen)/diff(x$phys)
  for(name in c("cattle","pig","sheep","chickenBroiler","chickenLayer")){
    whole = founderPreset(name)
    expect_length(whole$recMap, length(whole$bp))
    one = AlphaSimR:::.getFounderPreset(name, FALSE)
    # The same at both ends, although most centromeres are at one of them
    expect_equal(one$recMap[[1]], whole$recMap[[1]])
    r = rates(whole$recMap[[1]])
    expect_equal(r, rev(r))
    expect_true(r[1]>r[2] && r[2]>r[3])
  }
  # Only the large chromosomes of chicken have this pattern
  isUniform = vapply(whole$recMap, nrow, 1L)==2
  expect_equal(which(!isUniform), 1:9)
})

test_that("PRESET recombination of plants is lowest at the centromeres", {
  for(name in c("maizeElite","wheatEliteAB","wheatEliteD","soybeanElite",
                "riceIndica","riceJaponica","barleyElite","oat","rapeseedA",
                "rapeseedC","cottonEliteA","cottonEliteD","potato")){
    model = founderPreset(name)
    for(i in seq_along(model$bp)){
      map = model$recMap[[i]]
      central = which.min(diff(map$gen)/diff(map$phys))
      inside = model$centromere[i]
      expect_true(map$phys[central]<=inside && inside<=map$phys[central+1],
                  info=paste(name, i))
    }
  }
})

test_that("ZONEMAP moves with the centromere and keeps rates", {
  zones = AlphaSimR:::.founderPresets$wheatEliteAB$zones
  make = function(x) do.call(AlphaSimR:::.zoneMap, c(as.list(zones),centromere=x))
  rates = function(x) diff(x$gen)/diff(x$phys)
  expect_equal(rates(make(0.5)), rates(make(0.3)))
  # Metacentric maps are symmetric
  expect_equal(make(0.5)$gen, 1-rev(make(0.5)$gen))
  # A centromere at the end leaves one arm
  expect_equal(nrow(make(0)), 4)
  expect_equal(unlist(make(0)[4,], use.names=FALSE), c(1,1))
})

test_that("BLOCKS keep the recombination of the map when there are many", {
  zones = AlphaSimR:::.founderPresets$wheatEliteAB$zones
  map = do.call(AlphaSimR:::.zoneMap, c(as.list(zones), centromere=0.5))
  blocks = AlphaSimR:::.founderBlocks(bp=7e8, genLen=1.5, mutRate=1e-8,
                                      selfing=0, recMap=map, centromere=0.5,
                                      segSites=5e5, mapWeight=0)$settings
  expect_length(blocks$recWeight, blocks$nBlocks+1)
  # The share of recombination between two points in the middle, where a block
  # has so little that rounding each one would distort the total
  between = findInterval(c(0.4,0.6), blocks$length/blocks$nBlocks)
  expect_equal(diff(blocks$recWeight[between])/1e9,
               diff(approx(map$phys, map$gen, c(0.4,0.6))$y), tolerance=1e-3)
})

# 4. Which sites are kept ----

test_that("MAPWEIGHT spreads sites over the genetic or the physical map", {
  # A fifth of the chromosome at each end has 45 percent of recombination
  position = function(mapWeight){
    set.seed(13)
    pop = simFounders(nInd=10, nChr=40, segSites=100,
                      model=smallModel(recMap=endsMap, mutRate=1e-6),
                      mapWeight=mapWeight, nThreads=1L)
    unlist(pop@genMap)/0.1
  }
  inEnds = function(x) mean(x<0.45 | x>0.55)
  # Sites on a chromosome share genealogies, so these tolerances are wider
  # than for independent samples
  expect_equal(inEnds(position(1)), 0.9, tolerance=0.05)
  expect_equal(inEnds(position(0)), 0.4, tolerance=0.1)
})

test_that("MAPWEIGHT has no effect on a uniform map or with every site kept", {
  run = function(mapWeight, ...){
    set.seed(14)
    simFounders(nInd=5, mapWeight=mapWeight, nThreads=1L, ...)
  }
  expect_identical(run(0, segSites=20, model=smallModel()),
                   run(1, segSites=20, model=smallModel()))
  expect_identical(run(0, model=smallModel(recMap=endsMap)),
                   run(1, model=smallModel(recMap=endsMap)))
  # Asking for exactly as many sites as there are keeps every one too
  model = smallModel(recMap=endsMap)
  model$recMap = list(endsMap)
  nSites = run(1, model=model)@nLoci
  expect_equal(run(1, segSites=nSites, model=model)@nLoci, nSites)
})

test_that("MAPWEIGHT cannot keep more sites than a region has", {
  # Without recombination the genealogy is the same everywhere, so the limit
  # is the inverse of the mean weight
  settings = AlphaSimR:::.founderBlocks(bp=1e5, genLen=0.1, mutRate=1e-5,
                                        selfing=0, recMap=endsMap,
                                        centromere=0.5, segSites=10,
                                        mapWeight=1)$settings
  run = function(settings){
    set.seed(15)
    AlphaSimR:::simCoalescent(list(settings), nHap=10L, nSecond=0L,
                              nCopies=1L, ploidy=2L, epochStart=0,
                              epochSize=1000, epochSecondSize=1000,
                              epochRec=1, splitTime=-1, switchTime=1000,
                              nThreads=1L)
  }
  meanWeight = settings$siteWeight[length(settings$siteWeight)]
  still = settings
  still$recRate = 0
  expect_equal(run(still)$maxWeight, 1/meanWeight)
  # With recombination, the limit follows the genealogies that were simulated
  expect_false(isTRUE(all.equal(run(settings)$maxWeight, 1/meanWeight)))
  # Nothing is weighted when every site is kept
  settings$maxSites = 0
  expect_equal(run(settings)$maxWeight, 1)
})

test_that("INTERRUPT is seen while other threads finish", {
  skip_on_cran()
  skip_if(getNumThreads()<4)
  # One chromosome takes far longer than the limit and three finish before it,
  # so the thread R runs on is usually left waiting. R checks a time limit in
  # the same place as an interrupt.
  model = founderModel(Ne=1e5, bp=1e8, genLen=c(1,0.03,0.03,0.03))
  on.exit(setTimeLimit())
  outcome = NULL
  time = system.time({
    setTimeLimit(elapsed=1, transient=TRUE)
    outcome = tryCatch({
      simFounders(nInd=50, segSites=10, model=model, nThreads=4L)
      "finished"
    }, interrupt=function(e) "stopped", error=function(e) "stopped")
    setTimeLimit()
  })[["elapsed"]]
  expect_equal(outcome, "stopped")
  expect_lt(time, 5)
})

# 5. Agreement with theory ----

test_that("THEORY mean number of sites and diversity", {
  skip_on_cran()
  # The history reaches past 1,000 generations, so it covers SMC' too
  model = founderModel(Ne=200, histNe=c(1000,3000), histGen=c(100,1500),
                       bp=1e5, genLen=0.02, mutRate=1e-7)
  uneven = model
  uneven$recMap = list(endsMap)
  expected = predictSegSitesMoments(n=20, Ne=200, bp=1e5, mutRate=1e-7,
                                    histNe=c(1000,3000), histGen=c(100,1500))
  diversity = 2*1e-7*1e5*meanPairTime(200, c(1000,3000), c(100,1500))
  for(m in list(model, uneven)){
    set.seed(15)
    pop = simFounders(nInd=10, nChr=1000, model=m, nThreads=1L)
    nSites = pop@nLoci
    p = colMeans(pullSegSiteHaplo(pop))
    het = sumByChr(pop, 2*p*(1-p))*20/19
    z = function(x, mean) (mean(x)-mean)/(sd(x)/sqrt(length(x)))
    expect_lt(abs(z(nSites, expected$expectedS)), 3.5)
    expect_lt(abs(z(het, diversity)), 3.5)
  }
})

test_that("THEORY variance of the number of sites depends on recombination", {
  skip_on_cran()
  # For two haplotypes, the covariance of coalescence times at two loci is
  # known (Griffiths 1981, Hudson 1983), and averaging it over the chromosome
  # gives the variance of the number of sites. It is sensitive to how much
  # recombination there is. With a size of 100 nearly all of the history is
  # simulated exactly, and with 5,000 nearly all of it with SMC'. That
  # approximation gives a variance about 4 percent too low here, measured
  # over 200,000 chromosomes, so it has a wider tolerance.
  # Its chromosome is longer because SMC' counts pairs of lineages in another
  # way on chromosomes of more than two million base pairs.
  for(Ne in c(100,5000)){
    bp = if(Ne==100) 1e4 else 3e6
    genLen = 10/(4*Ne)
    theta = 20
    rho = 4*Ne*genLen
    covariance = function(x) 2*(1-x)*(rho*x+18)/((rho*x)^2+13*rho*x+18)
    expected = theta + theta^2*integrate(covariance, 0, 1)$value
    set.seed(16)
    pop = simFounders(nInd=2, nChr=20000, inbred=TRUE, nThreads=1L,
                      model=founderModel(Ne=Ne, bp=bp, genLen=genLen,
                                         mutRate=theta/(4*Ne*bp)))
    expect_equal(mean(pop@nLoci), theta, tolerance=0.02)
    expect_equal(var(pop@nLoci), expected, tolerance=if(Ne==100) 0.05 else 0.1)
    # Without recombination the variance would be much larger
    expect_lt(var(pop@nLoci), 0.8*(theta+theta^2))
  }
})

test_that("THEORY recombination can differ between periods", {
  skip_on_cran()
  # Two haplotypes at two loci start as two lineages that carry both. A
  # crossover splits one, giving three lineages, and another gives four. The
  # matrix has the rates between these states while neither locus has
  # coalesced. The size is constant, so the mean product of the coalescence
  # times is 4*Ne times the integral of the probability of being in them.
  Ne = 100
  change = 100
  covariance = function(d, rec){
    rates = function(r){
      coal = 1/(2*Ne)
      matrix(c(-2*r-coal, 2*r, 0,
               coal, -r-3*coal, r,
               0, 4*coal, -6*coal), ncol=3, byrow=TRUE)
    }
    recent = rates(d*rec[1])
    decay = eigen(recent)
    after = Re(decay$vectors%*%diag(exp(decay$values*change))%*%
                 solve(decay$vectors))
    integral = solve(recent, after-diag(3)) - after%*%solve(rates(d*rec[2]))
    4*Ne*sum(integral[1,]) - (2*Ne)^2
  }
  genLen = 0.05
  theta = 20
  bp = 1e4
  mutRate = theta/(4*Ne*bp)
  variance = function(rec){
    f = Vectorize(function(x) 2*(1-x)*covariance(x*genLen, rec))
    theta + (2*mutRate*bp)^2*integrate(f, 0, 1)$value
  }
  # Agrees with the known result when recombination is constant
  rho = 4*Ne*genLen
  known = function(x) 2*(1-x)*(rho*x+18)/((rho*x)^2+13*rho*x+18)
  expect_equal(variance(c(1,1)), theta+theta^2*integrate(known, 0, 1)$value,
               tolerance=1e-6)
  model = founderModel(Ne=Ne, histNe=Ne, histGen=change, bp=bp,
                       genLen=genLen, mutRate=mutRate)
  for(rec in list(c(4,0.1), c(0.1,4))){
    model$histRec = rec
    set.seed(25)
    pop = simFounders(nInd=2, nChr=20000, inbred=TRUE, model=model,
                      nThreads=1L)
    expect_equal(var(pop@nLoci), variance(rec), tolerance=0.05)
  }
  # The two orders are far enough apart for the test to tell them from each
  # other
  expect_gt(abs(log(variance(c(4,0.1))/variance(c(0.1,4)))), 0.15)
})

test_that("THEORY ploidy scales population sizes", {
  skip_on_cran()
  set.seed(17)
  run = function(ploidy){
    pop = simFounders(nInd=4, nChr=800, inbred=TRUE, ploidy=ploidy,
                      model=founderModel(Ne=200, bp=1e5, genLen=0.05,
                                         mutRate=1e-6), nThreads=1L)
    mean(pop@nLoci)
  }
  # The haplotype number is the same, so the number of sites doubles
  expect_equal(run(4L)/run(2L), 2, tolerance=0.08)
})

test_that("SELFING lowers recombination in the history but not on the map", {
  skip_on_cran()
  # A selfing rate of 18/19 gives an inbreeding coefficient of 0.9, which
  # matches a genetic map a tenth as long
  run = function(...){
    set.seed(18)
    simFounders(nInd=10, nChr=3, segSites=50, nThreads=1L,
                model=smallModel(mutRate=1e-6, ...))
  }
  selfing = run(selfing=18/19)
  short = run(genLen=0.01)
  expect_equal(selfing@geno, short@geno)
  expect_equal(selfing@genLen, rep(0.1,3))
  expect_equal(selfing@genMap, lapply(short@genMap, `*`, 10))
})

# 6. Population splits ----

test_that("SPLIT divides whole individuals into two populations", {
  # The populations are small and separated long ago, so every individual
  # belongs clearly to one of them. The first has the odd individual.
  set.seed(19)
  pop = simFounders(nInd=5, split=2000, nThreads=1L,
                    model=founderModel(Ne=20, bp=1e6, genLen=0.1, mutRate=1e-7))
  H = getHaplos(pop)
  group = rep(1:2, c(6,4))
  distance = as.matrix(dist(H, method="manhattan"))
  same = outer(group, group, "==")
  expect_lt(max(distance[same]), min(distance[!same]))
})

test_that("SPLIT separates populations by the expected amount", {
  skip_on_cran()
  set.seed(20)
  pop = simFounders(nInd=10, nChr=800, split=300, nThreads=1L,
                    model=founderModel(Ne=200, bp=1e5, genLen=0.05,
                                       mutRate=1e-6))
  H = pullSegSiteHaplo(pop)
  p1 = colMeans(H[1:10,])
  p2 = colMeans(H[11:20,])
  within = sum(2*p1*(1-p1))*10/9/pop@nChr
  between = sum(p1*(1-p2)+p2*(1-p1))/pop@nChr
  # Haplotypes from different populations have an extra 300 generations each
  expect_equal(within, 2*0.1*400, tolerance=0.05)
  expect_equal(between, 2*0.1*700, tolerance=0.05)
})

test_that("SPLIT in the model is replaced by the argument", {
  model = AlphaSimR:::.getFounderPreset("maizeElite", FALSE)
  model$bp = 1e6
  model$genLen = 0.01
  run = function(...){
    set.seed(21)
    simFounders(nInd=10, segSites=50, inbred=TRUE, model=model, nThreads=1L,
                ...)
  }
  # The groups keep their own sizes, so giving the same split changes nothing
  expect_identical(run()@geno, run(split=6)@geno)
  expect_false(identical(run()@geno, run(split=60)@geno))
  expect_true(validObject(run(split=0)))
})

test_that("SPLIT populations can have different sizes", {
  skip_on_cran()
  model = AlphaSimR:::.getFounderPreset("maizeElite", FALSE)
  model$bp = 5e3
  model$genLen = 1e-3
  set.seed(23)
  pop = simFounders(nInd=20, nChr=2000, inbred=TRUE, model=model, nThreads=1L)
  H = getHaplos(pop, chr=NULL)
  for(i in 1:2){
    p = colMeans(H[1:10+10*(i-1),])
    het = sumByChr(pop, 2*p*(1-p))*10/9
    size = if(i==1) c(model$Ne,model$histNe) else model$secondNe
    expected = 2*model$mutRate*model$bp*
      meanPairTime(size[1], size[-1], model$histGen)
    expect_lt(abs(mean(het)-expected)/(sd(het)/sqrt(length(het))), 3.5)
  }
})

# 7. Errors ----

test_that("ERRORS for invalid models", {
  expect_error(founderModel(Ne=0), "Ne must be")
  expect_error(founderModel(Ne=c(1,2)), "Ne must be")
  expect_error(founderModel(Ne=100, mutRate=-1), "mutRate must be")
  expect_error(founderModel(Ne=100, histNe=1000), "same length")
  expect_error(founderModel(Ne=100, histNe=c(10,20), histGen=c(5,5)),
               "increasing")
  expect_error(founderModel(Ne=100, bp=0), "bp must be")
  expect_error(founderModel(Ne=100, genLen=-1), "genLen must be")
  expect_error(founderModel(Ne=100, selfing=1), "selfing must be")
  expect_error(founderModel(Ne=100, centromere=1.1), "centromere must be")
  expect_error(founderModel(Ne=100, recMap=data.frame(phys=0:1)), "recMap must be")
  expect_error(founderModel(Ne=100, recMap=data.frame(phys=c(0,0.5), gen=0:1)),
               "recMap must be")
  expect_error(founderModel(Ne=100, recMap=list()), "recMap must be")
  expect_error(founderModel(Ne=100, bp=c(1e6,2e6), genLen=c(1,2,3)),
               "one per chromosome")
})

test_that("ERRORS for invalid arguments", {
  model = smallModel()
  run = function(nInd=4, ..., model=smallModel()){
    simFounders(nInd=nInd, model=model, nThreads=1L, ...)
  }
  expect_error(run(nInd=0), "nInd must be")
  expect_error(run(nInd=2.5), "nInd must be")
  expect_error(run(nInd=NA), "nInd must be")
  expect_error(run(nChr=0), "nChr must be")
  expect_error(run(ploidy=0), "ploidy must be")
  expect_error(run(inbred=NA), "inbred must be")
  expect_error(run(mapWeight=-1), "mapWeight must be")
  expect_error(run(segSites=0), "segSites must be")
  expect_error(run(segSites=c(1,2,3), nChr=2), "segSites must be")
  expect_error(run(split=-1), "split must be")
  expect_error(run(nInd=1, split=10), "at least two individuals")
  expect_error(run(nInd=1, inbred=TRUE), "at least two haplotypes")
  expect_error(run(nInd=2^30, ploidy=4L), "too large")
  expect_error(run(nChr=3, model=smallModel(bp=c(1e6,2e6))), "describes 2")
  expect_error(run(model=list(Ne=100)), "model must be")
  expect_error(simFounders(4, nThreads=0), "nThreads must be")
  expect_error(run(model="barley"), "the presets are generic")
  expect_error(run(model=c("generic","cattle")), "the presets are generic")
  expect_error(run(model="WHEAT"), "wheatEliteAB")
  expect_error(run(model="maize"), "maizeElite")
})

test_that("ERRORS when too few sites are simulated", {
  set.seed(22)
  expect_error(simFounders(nInd=4, segSites=1e5, model=smallModel(),
                           nThreads=1L), "Reduce segSites")
  # There are enough sites in all, but not where the weights are largest
  # The message names the chromosome that has too few
  expect_error(simFounders(nInd=4, segSites=c(1,1e5), nThreads=1L,
                           model=smallModel(bp=c(1e5,1e6))),
               "on chromosome 2, and segSites asks for 1e\\+05")
  steep = data.frame(phys=c(0,0.01,1), gen=c(0,0.9,1))
  expect_error(simFounders(nInd=4, segSites=200, nThreads=1L,
                           model=smallModel(recMap=steep, mutRate=1e-6)),
               "Reduce segSites or mapWeight")
  # A large power does not overflow
  hot = data.frame(phys=c(0,0.5,0.5001,1), gen=c(0,0.05,0.95,1))
  expect_error(simFounders(nInd=4, segSites=200, nThreads=1L, mapWeight=500,
                           model=smallModel(recMap=hot, mutRate=1e-6)),
               "Reduce segSites or mapWeight")
})

test_that("CHROMOSOMES without sites can be pulled", {
  set.seed(26)
  pop = simFounders(nInd=2, nChr=3, nThreads=1L,
                    model=founderModel(Ne=10, bp=1e4, genLen=0.1,
                                       mutRate=1e-15))
  expect_equal(pop@nLoci, rep(0L,3))
  expect_equal(dim(pullSegSiteHaplo(pop)), c(4L,0L))
  expect_equal(dim(pullSegSiteGeno(pop)), c(2L,0L))
  other = quickHaplo(nInd=2, nChr=1, segSites=5)
  both = cChr(pop, other)
  expect_equal(unname(pullSegSiteHaplo(both)), unname(pullSegSiteHaplo(other)))
})
