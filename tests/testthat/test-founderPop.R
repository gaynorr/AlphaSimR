context("Founder population edge cases")

test_that("REFUSE inconsistent haplotype dimensions", {
  expect_error(newMapPop(list(c(0.2,0.8),c(0.2,0.8)),
                         list(matrix(0,4,2),matrix(0,6,2))),
               "Number of rows must be equal")
  expect_error(newMapPop(list(c(0.2,0.8)),list(matrix(0,3,2))),
               "divisible by ploidy")
  expect_error(newMapPop(list(c(0.2,0.8)),list(matrix(0,4,3))),
               "segregating sites.*don't match")
})

test_that("Sampling inbred founders preserves source haplotypes and maps", {
  # Distinct haplotypes let us check sampling without replacement directly.
  h = diag(4)
  pop = newMapPop(list(chrA=c(0.1,0.3,0.5,0.8)),list(h),genLen=1)
  set.seed(6012)
  out = sampleHaplo(pop,nInd=4,inbred=TRUE,ploidy=4,replace=FALSE)
  sampled = pullSegSiteHaplo(out,nThreads=1)
  expect_true(out@inbred)
  expect_equal(out@ploidy,4L)
  for(i in seq_len(4)){
    rows = (i-1)*4+seq_len(4)
    expect_equal(unname(sampled[rows,,drop=FALSE]),
                 matrix(sampled[rows[1],],4,4,byrow=TRUE))
  }
  expect_equal(unname(sort(apply(sampled[seq(1,16,4),],1,paste,collapse=""))),
               sort(apply(h,1,paste,collapse="")))
  expect_equal(out@genMap,pop@genMap)
  expect_equal(out@genLen,pop@genLen)
  expect_error(sampleHaplo(pop,nInd=5,inbred=TRUE,replace=FALSE))
  expect_error(sampleHaplo(pop,nInd=3,inbred=FALSE,replace=FALSE))
})

test_that("Adding named sites updates inbred status only for heterozygotes", {
  pop = newMapPop(list(chrA=c(left=0.2,right=0.8)),
                  list(matrix(c(0,1,1,0),2,2)),inbred=TRUE,genLen=1)
  homo = addSegSite(pop,"homo","chrA",0.5,c(0,0,1,1))
  expect_true(homo@inbred)
  expect_equal(as.vector(pullMarkerGeno(homo,"homo",nThreads=1)),c(0,2))
  hetero = addSegSite(pop,"hetero","chrA",0.5,c(0,1,1,1),nThreads=1)
  expect_false(hetero@inbred)
  expect_equal(as.vector(pullMarkerGeno(hetero,"hetero",nThreads=1)),c(1,2))
  expect_equal(homo@genLen,pop@genLen)
  expect_equal(unname(homo@genMap[[1]]),c(0.2,0.5,0.8))
  expect_equal(pullMarkerGeno(homo,c("left","right"),nThreads=1),
               pullMarkerGeno(pop,c("left","right"),nThreads=1))
  expect_error(addSegSite(pop,"left",1,0.5,c(0,0,1,1),nThreads=1),
               "already in use")
})

test_that("MaCS rejects unknown presets and missing manual map lengths", {
  expect_error(runMacs(2,species="unknown",nThreads=1),"No rules for species")
  expect_error(runMacs(2,manualCommand="1000 -t 0.01",nThreads=1),
               "must define manualGenLen")
})

test_that("MaCS inputs that would hang or crash are refused first", {
  # One inbred individual is a single haplotype, which cannot segregate
  expect_error(runMacs(1,inbred=TRUE,segSites=5,nThreads=1),
               "at least two haplotypes")
  expect_error(runMacs(1,ploidy=1,segSites=5,nThreads=1),
               "at least two haplotypes")
  expect_error(runMacs(0,nThreads=1),"nInd")
  expect_error(runMacs(10,ploidy=0,nThreads=1),"ploidy")
  expect_error(runMacs(10,nChr=0,nThreads=1),"nChr")
  expect_error(runMacs(10,segSites=-1,nThreads=1),"segSites")
  expect_error(runMacs(10,manualCommand="-t 0.01 -r 0.01",
                       manualGenLen=-1,nThreads=1),"genetic length")
  expect_error(runMacs2(20,Ne=-5,nThreads=1),"Ne")
  expect_error(runMacs2(10,genLen=-1,nThreads=1),"genLen")
  expect_error(runMacs2(10,bp=0,nThreads=1),"bp")
  expect_error(runMacs2(10,mutRate=0,nThreads=1),"mutRate")
  expect_error(runMacs2(20,histNe=c(-200,1000),histGen=c(50,500),
                        nThreads=1),"histNe")
  expect_error(runMacs2(20,histNe=c(200,1000),histGen=c(-5,500),
                        nThreads=1),"histGen")
  # One genetic length is used for every chromosome
  expect_error(runMacs2(10,nChr=2,genLen=c(1,2),nThreads=1),"genLen")
  for(split in list(-100,NA_real_,c(50,100))){
    expect_error(runMacs(10,split=split,nThreads=1),"split")
    expect_error(runMacs2(10,split=split,nThreads=1),"split")
  }
})

test_that("A genetic length of zero gives a chromosome without recombination", {
  set.seed(6016)
  pop = runMacs2(4,segSites=5,genLen=0,nThreads=1)
  expect_equal(unname(pop@genMap[[1]]),rep(0,5))
  pop = runMacs(4,segSites=5,manualGenLen=0,nThreads=1)
  expect_equal(unname(pop@genMap[[1]]),rep(0,5))
})

test_that("A histGen of zero sets the population size from the present", {
  pop = runMacs2(4,segSites=5,histNe=c(500,1500),histGen=c(0,500),nThreads=1)
  expect_equal(pop@nLoci,5L)
})

test_that("Two inbred individuals give the smallest valid inbred sample", {
  set.seed(6015)
  pop = runMacs(2,inbred=TRUE,segSites=5,nThreads=1)
  one = pop[1]
  expect_equal(one@nInd,1L)
  expect_equal(one@nLoci,5L)
})

test_that("Small samples exercise all presets with valid full chromosome lengths", {
  lengths = c(GENERIC=1,CATTLE=round(2.8e9/30)*9.26e-9,WHEAT=1.43,MAIZE=2)
  for(species in names(lengths)){
    # Two haplotypes and five retained sites keep this suitable for routine CI.
    set.seed(6013)
    pop = runMacs(1,segSites=5,species=species,nThreads=1)
    expect_equal(pop@nLoci,5L,info=species)
    expect_equal(pop@genLen,unname(lengths[species]),info=species)
    expect_true(all(pop@genMap[[1]]>=0 & pop@genMap[[1]]<=pop@genLen))
    expect_equal(as.vector(colSums(pullSegSiteHaplo(pop,nThreads=1))),rep(1,5))
  }
})

test_that("Split commands scale with ploidy and sample inbred founders correctly", {
  for(inbred in c(FALSE,TRUE)){
    cmd = runMacs2(nInd=4,ploidy=4,inbred=inbred,Ne=100,bp=1000,
                   genLen=0.1,mutRate=1e-8,histNe=200,histGen=80,
                   split=40,returnCommand=TRUE)
    tokens = strsplit(cmd," +")[[1]]
    flag_args = function(flag,n) tokens[match(flag,tokens)+seq_len(n)]
    expect_equal(as.numeric(flag_args("-t",1)),8e-6)
    expect_equal(as.numeric(flag_args("-r",1)),0.08)
    expect_equal(as.numeric(flag_args("-eN",2)),c(0.1,2))
    expect_equal(as.numeric(flag_args("-I",3)),c(2,rep(if(inbred) 2 else 8,2)))
    expect_equal(as.numeric(flag_args("-ej",3)),c(0.050001,2,1))
  }
  set.seed(6014)
  pop = runMacs(2,segSites=5,split=100,nThreads=1)
  expect_equal(pop@nInd,2L)
  expect_equal(pop@nLoci,5L)
  expect_error(runMacs(3,inbred=TRUE,split=100,nThreads=1))
})

test_that("cChr keeps chromosome and locus names unique", {
  pop = cChr(quickHaplo(nInd=5, nChr=1, segSites=3),
             quickHaplo(nInd=5, nChr=1, segSites=3))
  expect_identical(names(pop@genMap), c("1","2"))
  lociNames = unlist(lapply(pop@genMap, names), use.names=FALSE)
  expect_identical(lociNames, c("1_1","1_2","1_3","2_1","2_2","2_3"))
  # Names that are already unique are kept
  a = newMapPop(list(A=c(a1=0,a2=0.5)), list(matrix(0L, 2, 2)))
  b = newMapPop(list(B=c(b1=0,b2=0.5)), list(matrix(1L, 2, 2)))
  ab = cChr(a, b)
  expect_identical(names(ab@genMap), c("A","B"))
  expect_identical(names(ab@genMap[[2]]), c("b1","b2"))
})

test_that("newMapPop refuses alleles other than 0 and 1", {
  genMap = list(c(0, 0.5, 1))
  expect_error(newMapPop(genMap, list(matrix(c(0L,1L,2L,1L,0L,1L), nrow=2))),
               "only 0 and 1")
  expect_error(newMapPop(genMap, list(matrix(c(0L,1L,-1L,1L,0L,1L), nrow=2))),
               "only 0 and 1")
  expect_error(newMapPop(genMap, list(matrix(c(0L,1L,NA,1L,0L,1L), nrow=2))),
               "only 0 and 1")
  pop = newMapPop(genMap, list(matrix(c(0L,1L,1L,1L,0L,0L), nrow=2)))
  expect_identical(pop@nInd, 1L)
})

test_that("quickHaplo samples independent alleles with a frequency of one half", {
  # More sites than one draw of the generator covers, and not a multiple of 8
  set.seed(4101)
  f1 = quickHaplo(nInd=4, nChr=2, segSites=c(77, 5), ploidy=4L)
  set.seed(4101)
  f2 = quickHaplo(nInd=4, nChr=2, segSites=c(77, 5), ploidy=4L)
  set.seed(4102)
  f3 = quickHaplo(nInd=4, nChr=2, segSites=c(77, 5), ploidy=4L)
  expect_identical(f1, f2)
  expect_false(identical(f1@geno, f3@geno))
  expect_equal(dim(f1@geno[[1]]), c(10L, 4L, 4L))
  expect_equal(dim(pullSegSiteHaplo(f1)), c(16L, 82L))

  # Chromosomes do not repeat each other's draws
  f = quickHaplo(nInd=10, nChr=2, segSites=80)
  expect_false(identical(f@geno[[1]], f@geno[[2]]))

  # Every copy of an inbred individual's chromosome is the same
  f = quickHaplo(nInd=5, nChr=1, segSites=100, inbred=TRUE)
  H = pullSegSiteHaplo(f)
  expect_equal(unname(H[c(TRUE, FALSE), ]), unname(H[c(FALSE, TRUE), ]))

  # No bytes are left over when the number is not a multiple of eight
  expect_equal(length(AlphaSimR:::sampleBytes(0)), 0L)
  expect_equal(length(AlphaSimR:::sampleBytes(13)), 13L)
})

test_that("quickHaplo refuses sizes that are missing or negative", {
  expect_error(quickHaplo(nInd=NA_integer_, nChr=1, segSites=8), "missing")
  expect_error(quickHaplo(nInd=-1, nChr=1, segSites=8), "negative")
  expect_error(quickHaplo(nInd=2, nChr=2, segSites=c(8, NA)), "missing")
  # The C++ function checks its length as well
  for(n in list(NA_real_, NaN, Inf, -1, 2.5, 2^60)){
    expect_error(AlphaSimR:::sampleBytes(n), "whole number")
  }
})

test_that("quickHaplo gives every value of a byte equally often", {
  skip_on_cran()
  set.seed(4103)
  x = as.integer(AlphaSimR:::sampleBytes(256*4000))
  counts = tabulate(x+1L, 256L)
  # The chi-squared statistic has 255 degrees of freedom
  expect_gt(pchisq(sum((counts-4000)^2)/4000, 255, lower.tail=FALSE), 1e-4)
  # Neighboring bytes, within a draw and between draws, are independent
  expect_lt(abs(cor(x[-1L], x[-length(x)])), 0.005)
  expect_lt(abs(cor(x[-(1:8)], x[seq_len(length(x)-8L)])), 0.005)
})
