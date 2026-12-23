context("addTrait")

#Population with 2 individuals, 1 chromosome and 1 QTL
#Population is fully inbred and p=q=0.5
founderPop = newMapPop(list(c(0)),
                       list(matrix(c(1,1,0,0),
                                   nrow=4,ncol=1)))

test_that("EFFECTS A trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=1,mean=0,var=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(abs(SP$traits[[1]]@addEff),1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@intercept),0,tolerance=1e-6)
  expect_equal(SP$varA,1,tolerance=1e-6)
  expect_equal(SP$varG,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
  expect_equal(unname(c(ans$varD)),0,tolerance=1e-6)
  expect_equal(unname(c(ans$varG)),1,tolerance=1e-6)
  expect_equal(unname(ans$genicVarA),0.5,tolerance=1e-6)
  expect_equal(unname(ans$genicVarD),0,tolerance=1e-6)
  expect_equal(unname(ans$genicVarG),0.5,tolerance=1e-6)
})

test_that("EFFECTS AD trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=1,mean=0,var=1,meanDD=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(abs(SP$traits[[1]]@addEff),1,tolerance=1e-6)
  expect_equal(SP$traits[[1]]@domEff,1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@intercept),0,tolerance=1e-6)
  expect_equal(SP$varA,1,tolerance=1e-6)
  expect_equal(SP$varG,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
  expect_equal(unname(c(ans$varD)),0,tolerance=1e-6)
  expect_equal(unname(c(ans$varG)),1,tolerance=1e-6)
  expect_equal(unname(ans$genicVarA),0.5,tolerance=1e-6)
  expect_equal(unname(ans$genicVarD),0.25,tolerance=1e-6)
  expect_equal(unname(ans$genicVarG),0.75,tolerance=1e-6)
})

test_that("EFFECTS AG trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=1,mean=0,var=1,varEnv=1,varGxE=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(abs(SP$traits[[1]]@addEff),1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@gxeEff),1,tolerance=1e-6)
  expect_equal(SP$traits[[1]]@envVar,1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@gxeInt-1),0,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@intercept),0,tolerance=1e-6)
})

test_that("EFFECTS ADG trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=1,mean=0,var=1,meanDD=1,varEnv=1,varGxE=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(abs(SP$traits[[1]]@addEff),1,tolerance=1e-6)
  expect_equal(SP$traits[[1]]@domEff,1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@gxeEff),1,tolerance=1e-6)
  expect_equal(SP$traits[[1]]@envVar,1,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@gxeInt-1),0,tolerance=1e-6)
  expect_equal(abs(SP$traits[[1]]@intercept),0,tolerance=1e-6)
})

#Population with 2 individuals, 1 chromosome and 2 QTL
#Population is fully inbred and p=q=0.5
founderPop = newMapPop(list(c(0,0)),
                       list(cbind(c(1,1,0,0),c(1,1,0,0))))

test_that("EFFECTS AE trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=2,mean=0,var=1,relAA=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(SP$varA,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
})

test_that("EFFECTS ADE trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=2,mean=0,var=1,meanDD=1,relAA=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(SP$varA,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
})

test_that("EFFECTS AEG trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=2,mean=0,var=1,varEnv=1,varGxE=1,relAA=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(SP$varA,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
})

test_that("EFFECTS ADEG trait",{
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  SP$addTrait(nQtlPerChr=2,mean=0,var=1,meanDD=1,varEnv=1,varGxE=1,relAA=1)
  pop = newPop(founderPop,simParam=SP)
  expect_equal(SP$varA,1,tolerance=1e-6)
  ans = genParam(pop,simParam=SP)
  expect_equal(unname(c(ans$varA)),1,tolerance=1e-6)
})


local({
  # Pair membership is checked whatever other effects the trait has.
  types = c("AE", "ADE", "AEG", "ADEG", "AEI", "ADEI")
  makeTrait = function(type, epiEff) {
    args = list(Class="Trait", nLoci=4L, lociPerChr=4L, lociLoc=1:4,
                addEff=c(1, 2, 3, 4), intercept=10, epiEff=epiEff)
    if(grepl("D", type)) args$domEff = rep(1, 4)
    if(grepl("I", type)) args$impEff = rep(1, 4)
    if(grepl("G", type)) {
      args$gxeEff = rep(1, 4)
      args$gxeInt = 0
      args$envVar = 1
    }
    do.call(new, args)
  }
  pairs = rbind(c(1, 2, 0.5), c(3, 4, -0.2))

  test_that("epistatic traits allow arbitrary pair orientation and row order", {
    for(type in types) {
      for(rows in list(1:2, 2:1)) {
        for(columns in list(1:3, c(2, 1, 3))) {
          expect_true(validObject(makeTrait(type, pairs[rows, columns])))
        }
      }
      # Integer matrices are also valid; the third column contains effects.
      expect_true(validObject(makeTrait(type, matrix(c(4L, 2L, 1L, 3L, -1L, 0L), 2))))
    }
  })

  test_that("all epistatic traits reject malformed locus indices", {
    invalid = list(
      overlap = rbind(c(1, 2, 0.5), c(1, 3, -0.2)),
      self_pair = rbind(c(1, 1, 0.5), c(3, 4, -0.2)),
      duplicate_pair = rbind(c(1, 2, 0.5), c(1, 2, -0.2))
    )
    for(value in list(0, -1, 5, 1.5, NA_real_, NaN, Inf, -Inf, "1", 1+1i)) {
      bad = pairs
      bad[1, 1] = value
      invalid[[length(invalid)+1]] = bad
    }
    for(type in types) {
      for(bad in invalid) {
        expect_error(makeTrait(type, bad), "each locus index as numeric 1:nLoci exactly once", fixed=TRUE)
      }
      # Also check an existing object after direct slot modification.
      trait = makeTrait(type, pairs)
      trait@epiEff = invalid$overlap
      expect_error(validObject(trait), "each locus index as numeric 1:nLoci exactly once", fixed=TRUE)
    }
  })

  test_that("epistatic traits retain their matrix dimension checks", {
    for(type in types) {
      expect_error(makeTrait(type, pairs[, 1, drop=FALSE]), "ncol(epiEff)!=3", fixed=TRUE)
      expect_error(makeTrait(type, pairs[1, , drop=FALSE]), "nLoci!=2*nrow(epiEff)", fixed=TRUE)
    }
  })
})

# Correlation arguments must be valid correlation matrices. A covariance
# matrix used to be accepted silently, and for gamma distributed effects it
# distorted the marginal distribution.
test_that("REJECT correlation arguments that are not correlation matrices",{
  checkCorMat = AlphaSimR:::checkCorMat
  R = matrix(c(1,0.5,0.5,1),nrow=2)
  expect_silent(checkCorMat(R,2))
  expect_silent(checkCorMat(diag(3),3))
  expect_error(checkCorMat(1,1),"numeric matrix")
  expect_error(checkCorMat(matrix("a"),1),"numeric matrix")
  expect_error(checkCorMat(R,3),"3 by 3")
  expect_error(checkCorMat(matrix(c(1,NA,NA,1),nrow=2),2),"missing")
  expect_error(checkCorMat(matrix(c(1,0.5,0.4,1),nrow=2),2),"symmetric")
  expect_error(checkCorMat(2*R,2),"diagonal")
  expect_error(checkCorMat(matrix(c(1,1.5,1.5,1),nrow=2),2),"outside")

  # Every correlation argument of addTrait is checked
  SP = SimParam$new(founderPop=founderPop)
  SP$nThreads = 1L
  bad = 2*R
  for(a in c("corA","corDD","corAA","corID","corGxE")){
    call = list(nQtlPerChr=2,mean=c(0,0),var=c(1,1),meanDD=0,relAA=0,
                meanID=0,varGxE=1)
    call[[a]] = bad
    expect_error(do.call(SP$addTrait,call),paste(a,"must have ones"),
                 info=a)
  }
})

# The checks and wrappers below need founders with several loci
effectSP = function(){
  set.seed(2718)
  founderPop = quickHaplo(nInd=20,nChr=2,segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP
}

test_that("EFFECTS are modeled when an argument is given, even as zero",{
  has = function(...){
    SP = effectSP()
    SP$addTrait(10,...)
    slots = c("domEff","epiEff","impEff","gxeEff")
    slots[vapply(slots,function(s) AlphaSimR:::.hasEffect(SP$traits[[1]],s),
                 logical(1))]
  }
  expect_identical(has(),character())
  expect_identical(has(meanDD=0),"domEff")
  expect_identical(has(varDD=0),"domEff")
  expect_identical(has(relAA=0),"epiEff")
  expect_identical(has(meanID=0),"impEff")
  expect_identical(has(varID=0),"impEff")
  expect_identical(has(varGxE=0),"gxeEff")
  expect_identical(has(meanDD=0.5,relAA=0.5,meanID=0.5,varGxE=1),
                   c("domEff","epiEff","impEff","gxeEff"))
})

test_that("EFFECTS a zero value draws the same random numbers as another",{
  draw = function(meanDD){
    SP = effectSP()
    SP$addTrait(10,meanDD=meanDD)
    a = SP$traits[[1]]@addEff
    list(loci=SP$traits[[1]]@lociLoc,ratio=a/a[1],after=runif(1))
  }
  expect_equal(draw(0),draw(0.7))
})

test_that("REJECT settings of an effect that is not modeled",{
  SP = effectSP()
  R = diag(1)
  expect_error(SP$addTrait(10,corDD=R),"corDD needs meanDD or varDD")
  expect_error(SP$addTrait(10,corAA=R),"corAA needs relAA")
  expect_error(SP$addTrait(10,corID=R),"corID needs meanID or varID")
  expect_error(SP$addTrait(10,corGxE=R),"need varGxE")
  expect_error(SP$addTrait(10,varEnv=1),"need varGxE")
  expect_error(SP$addTrait(10,mean=c(0,0,0),var=c(1,1,1),meanDD=c(0,1)),
               "meanDD must have one value per trait")
  expect_equal(SP$nTraits,0)
})

test_that("RECYCLE one value of varGxE across traits",{
  one = effectSP()
  one$addTrait(10,mean=c(0,0),var=c(1,1),varGxE=2)
  each = effectSP()
  each$addTrait(10,mean=c(0,0),var=c(1,1),varGxE=c(2,2))
  expect_identical(one$traits,each$traits)
})

# The wrappers have to give the traits, variances and random number stream of
# addTrait with every effect they name, including when only defaults are used.
test_that("DEPRECATED functions warn and give the same traits",{
  zero = list(D=list(meanDD=0),E=list(relAA=0),G=list(varGxE=1e-6))
  set = list(D=list(meanDD=0.3,varDD=0.2),E=list(relAA=0.4),
             G=list(varGxE=2,varEnv=0.5))
  run = function(f,args){
    SP = effectSP()
    do.call(SP[[f]],c(list(c(6,4),mean=3,var=2,gamma=TRUE,shape=0.7),args))
    list(SP$traits,SP$varA,SP$varG,runif(1))
  }
  for(type in c("","D","E","DE","G","DG","EG","DEG")){
    old = paste0("addTraitA",type)
    effects = strsplit(type,"")[[1]]
    args = function(x) do.call(c,unname(x[effects]))
    expect_warning(ans <- run(old,NULL),paste0(old," is deprecated"))
    expect_identical(ans,run("addTrait",args(zero)),info=old)
    expect_warning(ans <- run(old,args(set)),paste0(old," is deprecated"))
    expect_identical(ans,run("addTrait",args(set)),info=old)
  }
})

test_that("LATENT correlation leaves normal traits and zero targets alone",{
  R = matrix(c(1,0.5,0,
               0.5,1,-0.3,
               0,-0.3,1),nrow=3)
  # All normal: nothing to adjust
  expect_identical(AlphaSimR:::gammaLatentCorr(R,rep(FALSE,3),rep(1,3)),R)
  # Gamma traits: zero stays zero and the adjustment moves away from zero
  Rz = AlphaSimR:::gammaLatentCorr(R,c(TRUE,TRUE,FALSE),c(0.5,0.5,1))
  expect_equal(Rz[1,3],0)
  expect_equal(diag(Rz),rep(1,3))
  expect_true(isSymmetric(Rz))
  expect_true(Rz[1,2]>0.5)
  expect_true(Rz[2,3]< -0.3)
  # Two traits with the same shape can be perfectly correlated
  R1 = matrix(1,nrow=2,ncol=2)
  expect_equal(AlphaSimR:::gammaLatentCorr(R1,c(TRUE,TRUE),c(0.2,0.2)),R1)
})

test_that("WARN when a correlation cannot be reached",{
  # A normal trait and a gamma trait with shape 0.2 correlate at most 0.78
  R = matrix(c(1,0.9,0.9,1),nrow=2)
  expect_warning(Rz <- AlphaSimR:::gammaLatentCorr(R,c(FALSE,TRUE),c(1,0.2)),
                 "cannot be reached")
  expect_equal(Rz[1,2],1)
})

# The gamma transform shrinks correlations toward zero, by 0.15 at shape 0.2
# and a target of 0.6. With 2e5 loci the sampling standard deviation of the
# correlation is about 0.003, so a tolerance of 0.02 separates the corrected
# and uncorrected methods while almost never failing by chance.
test_that("GAMMA effects reach the requested correlation",{
  skip_on_cran()
  set.seed(4417)
  nLoci = 200000L
  qtlLoci = new("LociMap",nLoci=nLoci,lociPerChr=nLoci,lociLoc=seq_len(nLoci))
  # The adjusted latent matrix must itself be a valid correlation matrix for
  # the target to be reached exactly. With a correlation of -0.4 between the
  # first and third traits it is not, and transMat's smoothing leaves the
  # result about 0.03 away.
  R = matrix(c(1,0.6,-0.3,
               0.6,1,0.2,
               -0.3,0.2,1),nrow=3)
  gamma = c(TRUE,TRUE,FALSE)
  shape = c(0.2,0.5,1)

  addEff = AlphaSimR:::sampAddEff(qtlLoci=qtlLoci,nTraits=3,corr=R,
                                  gamma=gamma,shape=shape)
  expect_lt(max(abs(cor(addEff)-R)),0.02)

  epiEff = AlphaSimR:::sampEpiEff(qtlLoci=qtlLoci,nTraits=3,corr=R,
                                  gamma=gamma,shape=shape,relVar=rep(1,3))
  expect_lt(max(abs(cor(epiEff)-R)),0.02)
})
