context("missingTraits")

# Multiple trait models with some traits missing on some records. The direct
# solvers are checked against the model written out on the recorded values
# alone, which is what they must fit.

# ---- 1. Helpers ----

# Three traits, two terms and a fixed effect with three levels
simMissing = function(n=90, seed=7301){
  set.seed(seed)
  nT = 3
  M1 = matrix(rbinom(n*30, 2, 0.5)-1, n)
  M2 = matrix(rbinom(n*20, 1, 0.5), n)
  x = rep(1:3, length.out=n)
  X = cbind(1, (x==1)-(x==3), (x==2)-(x==3))
  LG = matrix(c(1, 0.4, -0.3, 0, 0.9, 0.2, 0, 0, 0.8), nT)
  LE = matrix(c(1, 0.5, 0.3, 0, 0.8, 0.4, 0, 0, 0.9), nT)
  Y = X %*% matrix(c(5, 1, 0, -20, 0, 2, 0, 0.5, -1), 3) +
    M1 %*% matrix(rnorm(30*nT, sd=0.25), 30) %*% t(LG) +
    M2 %*% matrix(rnorm(20*nT, sd=0.4), 20) %*% t(LG) +
    matrix(rnorm(n*nT), n) %*% t(LE)
  return(list(Y=Y, X=X, x=x, Mlist=list(M1, M2)))
}

# The patterns of missing values that breeding programs produce
missingPatterns = function(d){
  n = nrow(d$Y)
  staged = random = apart = level = d$Y
  # Later traits only on a subset advanced from the stage before
  staged[46:n, 2] = NA
  staged[31:n, 3] = NA
  set.seed(7302)
  random[sample(length(random), 60)] = NA
  # Traits 2 and 3 never on the same individual
  odd = seq_len(n)%%2==1
  apart[odd, 2] = NA
  apart[!odd, 3] = NA
  # Trait 2 never in the third level of the fixed effect
  level[d$x==3, 2] = NA
  level[1:10, 1] = NA
  return(list(staged=staged, random=random, apart=apart, level=level))
}

# The restricted likelihood and the solutions at given variance components,
# from the recorded values. Each trait keeps the columns of X that are
# independent on its own records.
denseFit = function(Y, X, Mlist, Vu, Ve){
  n = nrow(Y)
  nT = ncol(Y)
  take = which(!is.na(Y))
  V = kronecker(Ve, diag(n))
  for(i in seq_along(Mlist)){
    V = V + kronecker(Vu[[i]], tcrossprod(Mlist[[i]]))
  }
  Vi = solve(V[take, take])
  Xo = matrix(0, length(take), 0)
  for(j in seq_len(nT)){
    obs = !is.na(Y[, j])
    q = qr(X[obs, , drop=FALSE])
    Xj = matrix(0, n*nT, q$rank)
    Xj[(j-1)*n+which(obs), ] = X[obs, q$pivot[seq_len(q$rank)]]
    Xo = cbind(Xo, Xj[take, , drop=FALSE])
  }
  y = Y[take]
  A = t(Xo) %*% Vi %*% Xo
  b = solve(A, t(Xo) %*% Vi %*% y)
  Py = matrix(0, n, nT)
  Py[take] = Vi %*% (y-Xo %*% b)
  fitX = matrix(NA_real_, n, nT)
  fitX[take] = Xo %*% b
  LL = -0.5*((length(y)-ncol(Xo))*log(2*pi) - determinant(Vi)$modulus +
               determinant(A)$modulus + sum(y*Py[take]))
  u = lapply(seq_along(Mlist), function(i) t(Mlist[[i]]) %*% Py %*% Vu[[i]])
  return(list(LL=as.numeric(LL), u=u, fitX=fitX))
}

# On the record side by default, or with side 2 the coefficient side
fitMissing = function(Y, d, side=1L){
  AlphaSimR:::.solveMultiKernel(Y, d$X, d$Mlist, list(), TRUE, 500L, 1e-10,
                                side)
}

# A population with two correlated traits, two fixed effect levels and some
# records missing
missingTraitPop = function(seed=7303, nInd=80){
  set.seed(seed)
  founderPop = quickHaplo(nInd=40, nChr=2, segSites=50)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitAD(20, mean=c(0,0), var=c(1,1), meanDD=c(0,0),
                varDD=c(0.2,0.2), corA=matrix(c(1,0.5,0.5,1),2),
                corDD=diag(2))
  SP$addSnpChip(20)
  SP$setVarE(h2=c(0.5,0.5))
  pop = randCross(newPop(founderPop, simParam=SP), nInd, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@fixEff = rep(1:2, length.out=nInd)
  return(list(pop=pop, SP=SP))
}

# ---- 2. The direct solver against the model written out ----

test_that("DENSE the likelihood and solutions are those of the recorded values", {
  d = simMissing()
  pat = missingPatterns(d)
  for(i in names(pat)) for(side in 1:2){
    Y = pat[[i]]
    ans = fitMissing(Y, d, side)
    expect_equal(ans$side, side)
    ref = denseFit(Y, d$X, d$Mlist, ans$Vu, ans$Ve)
    if(i!="level"){
      # LL depends on which columns of X are kept when it loses rank
      expect_equal(ans$LL, ref$LL, tolerance=1e-8, info=i)
    }
    for(k in 1:2){
      expect_equal(ans$u[[k]], ref$u[[k]], tolerance=1e-6, info=i)
    }
    fitX = d$X %*% ans$beta
    fitX[is.na(Y)] = NA
    expect_equal(fitX, ref$fitX, tolerance=1e-6, info=i)
  }
})

test_that("DENSE the two sides give the same fit", {
  # They compute the same likelihood, scores and information, so they must
  # take the same steps
  d = simMissing()
  pat = missingPatterns(d)
  for(i in names(pat)){
    for(term in list(1:2, 1L)){
      e = d
      e$Mlist = d$Mlist[term]
      a = fitMissing(pat[[i]], e, 1L)
      b = fitMissing(pat[[i]], e, 2L)
      expect_equal(a$iter, b$iter, info=i)
      expect_equal(a$LL, b$LL, tolerance=1e-8, info=i)
      for(x in c("Vu", "Ve", "beta", "u")){
        expect_equal(a[[x]], b[[x]], tolerance=1e-5, info=paste(i, x))
      }
    }
  }
})

test_that("DENSE the cheaper side is chosen", {
  # Many more recorded values than effects, and then the reverse
  d = simMissing(n=600)
  Y = d$Y
  Y[301:600, 2] = NA
  few = list(matrix(rnorm(600*2), 600))
  side = function(Mlist){
    AlphaSimR:::.solveMultiKernel(Y, d$X, Mlist, list(), TRUE, 100L, 1e-4,
                                  0L)$side
  }
  expect_equal(side(few), 2)
  d = simMissing(n=90)
  Y = missingPatterns(d)$staged
  expect_equal(side(d$Mlist), 1)
})

test_that("DENSE the estimates maximize the likelihood of the recorded values", {
  d = simMissing()
  pat = missingPatterns(d)
  for(i in names(pat)){
    ans = fitMissing(pat[[i]], d)
    V = c(ans$Vu, list(ans$Ve))
    top = denseFit(pat[[i]], d$X, d$Mlist, ans$Vu, ans$Ve)$LL
    # Moving the factor of any covariance matrix, which keeps it a covariance
    # matrix, must not raise the likelihood by more than the tolerance
    set.seed(7304)
    for(g in 1:3){
      for(rep in 1:10){
        B = diag(3) + matrix(rnorm(9, sd=0.02), 3)
        W = V
        W[[g]] = B %*% V[[g]] %*% t(B)
        expect_lt(denseFit(pat[[i]], d$X, d$Mlist, W[1:2], W[[3]])$LL,
                  top+1e-5)
      }
    }
  }
})

test_that("DENSE a record with nothing recorded changes nothing", {
  # The added record sends complete data through the code for missing values
  d = simMissing()
  ref = AlphaSimR:::.solveMultiKernel(d$Y, d$X, d$Mlist, list(), TRUE, 500L,
                                      1e-10, 1L)
  e = d
  e$X = rbind(d$X, c(1, 1, 0))
  e$Mlist = lapply(d$Mlist, function(M) rbind(M, 1))
  for(side in 1:2){
    ans = fitMissing(rbind(d$Y, NA), e, side)
    expect_equal(ans$LL, ref$LL, tolerance=1e-8)
    expect_equal(ans$Vu, ref$Vu, tolerance=1e-4)
    expect_equal(ans$Ve, ref$Ve, tolerance=1e-4)
    expect_equal(ans$beta, ref$beta, tolerance=1e-4)
    expect_equal(ans$u, ref$u, tolerance=1e-4)
  }
})

# ---- 3. Traits never recorded together ----

test_that("APART the residual covariance is the one of largest determinant", {
  d = simMissing()
  Y = missingPatterns(d)$apart
  ans = fitMissing(Y, d)
  expect_gt(min(eigen(ans$Ve)$values), 0)
  # An element of the inverse of zero is what maximizes the determinant
  P = solve(ans$Ve)
  expect_lt(abs(P[2,3])/sqrt(P[2,2]*P[3,3]), 1e-6)
  # The likelihood does not depend on it
  W = ans$Ve
  W[2,3] = W[3,2] = W[2,3]+0.01
  expect_equal(denseFit(Y, d$X, d$Mlist, ans$Vu, W)$LL,
               denseFit(Y, d$X, d$Mlist, ans$Vu, ans$Ve)$LL, tolerance=1e-10)
  # For two traits it is zero
  two = fitMissing(Y[, 2:3], d)
  expect_equal(two$Ve[1,2], 0, tolerance=1e-10)
  expect_true(all(is.finite(unlist(two$u))))
})

# ---- 4. Models ----

test_that("MODELS fit partial records with the direct solver", {
  # Enough records that Ve is not estimated as singular, which a fit could
  # not be started from
  d = missingTraitPop(nInd=200)
  pop = d$pop
  pop@pheno[121:200, 2] = NA
  pop@pheno[1:5, 1] = NA
  pop@pheno[3, ] = NA
  for(model in c("RRBLUP", "RRBLUP_D", "RRBLUP_GCA", "RRBLUP_SCA")){
    ans = get(model)(pop, traits=1:2, solver="direct", onMissing="none",
                     simParam=d$SP)
    ebv = setEBV(pop, ans, onlyValues=TRUE, simParam=d$SP)
    expect_equal(dim(ebv), c(200L, 2L), info=model)
    expect_true(all(is.finite(ebv)), info=model)
    expect_true(all(is.finite(ans@Vu)) && all(is.finite(ans@Ve)), info=model)
    # An earlier fit can be the start
    again = get(model)(pop, traits=1:2, solver="direct", onMissing="none",
                       varComp=ans, simParam=d$SP)
    ebv2 = setEBV(pop, again, onlyValues=TRUE, simParam=d$SP)
    expect_gt(min(diag(cor(ebv, ebv2))), 0.999)
  }
})

test_that("MODELS RRBLUP is the one term model of solveRRBLUPMK", {
  d = missingTraitPop()
  pop = d$pop
  pop@pheno[41:80, 2] = NA
  ans = RRBLUP(pop, traits=1:2, solver="direct", onMissing="none",
               simParam=d$SP)
  M = pullSnpGeno(pop, simParam=d$SP)-1
  X = cbind(1, ifelse(pop@fixEff==1, 1, -1))
  ref = solveRRBLUPMK(pop@pheno, X, list(M), maxIter=1000L)
  expect_equal(unname(ans@Ve), unname(ref$Ve), tolerance=1e-6)
  expect_equal(unname(ans@Vu), unname(ref$Vu[[1]]), tolerance=1e-6)
  for(i in 1:2){
    expect_equal(ans@gv[[i]]@addEff, unname(ref$u[[1]][, i]),
                 tolerance=1e-6)
    expect_equal(ans@gv[[i]]@intercept, unname(ref$beta[1, i]),
                 tolerance=1e-6)
  }
})

test_that("MODELS a trait's intercept is the mean of the levels it is in", {
  # A trait recorded in only one level has that level's effect as its
  # intercept, whichever level it is, and renaming levels changes nothing
  d = missingTraitPop()
  pop = d$pop
  pop@fixEff = rep(1:3, length.out=80)
  pop@pheno[pop@fixEff!=3, 2] = NA
  gvMean = function(pop, model){
    ans = get(model)(pop, traits=1:2, solver="direct", onMissing="none",
                     simParam=d$SP)
    c(colMeans(setEBV(pop, ans, value="gv", onlyValues=TRUE, simParam=d$SP)))
  }
  moved = pop
  moved@fixEff = c(2L, 3L, 1L)[pop@fixEff]
  for(model in c("RRBLUP", "RRBLUP_D", "RRBLUP_GCA", "RRBLUP_SCA")){
    expect_equal(gvMean(pop, model), gvMean(moved, model), tolerance=1e-4,
                 info=model)
  }
})

# ---- 5. Conjugate gradient ----

# The models with the settings of their REML replaced; see test-GS.R
realRemlControl = AlphaSimR:::fastRemlControl
withRemlControl = function(expr, ...){
  args = list(...)
  testthat::with_mocked_bindings(expr,
    fastRemlControl=function(nRecords){
      do.call(realRemlControl, c(list(nRecords=nRecords), args))
    },
    .package="AlphaSimR")
}

# Three traits, fixed effects far apart, and a pattern of missing values
cgMissingPop = function(pattern, seed=7310, n=150){
  set.seed(seed)
  founderPop = quickHaplo(nInd=40, nChr=2, segSites=60)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  C = matrix(0.4, 3, 3)
  diag(C) = 1
  SP$addTraitAD(25, mean=c(0, 50, -9), var=rep(1, 3), meanDD=rep(0, 3),
                varDD=rep(0.2, 3), corA=C, corDD=diag(3))
  SP$addSnpChip(15)
  SP$setVarE(h2=rep(0.5, 3), corE=C)
  pop = randCross(newPop(founderPop, simParam=SP), n, simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@fixEff = rep(1:3, length.out=n)
  pop@pheno = pop@pheno + c(0, 100, -40)[pop@fixEff]
  pat = missingPatterns(list(Y=pop@pheno, x=pop@fixEff))
  pop@pheno = pat[[pattern]]
  return(list(pop=pop, SP=SP))
}

allModels = c("RRBLUP", "RRBLUP_D", "RRBLUP_GCA", "RRBLUP_SCA")

test_that("CG gives the direct predictions with the same components", {
  for(pattern in c("staged", "random", "apart", "level")){
    d = cgMissingPop(pattern)
    for(model in allModels){
      fit = function(...) get(model)(d$pop, traits=1:3, onMissing="none",
                                     simParam=d$SP, ...)
      pred = function(ans) setEBV(d$pop, ans, value="gv", onlyValues=TRUE,
                                  simParam=d$SP)
      a = fit(solver="direct", maxIter=500L)
      b = fit(solver="cg", varComp=a, estVarComp=FALSE)
      expect_equal(pred(b), pred(a), tolerance=1e-6,
                   info=paste(pattern, model))
    }
  }
})

test_that("CG REML with exact traces reaches the direct likelihood", {
  skip_on_cran()
  # The likelihoods are compared rather than the estimates, because where the
  # likelihood is flat, as it is for a component near zero, estimates that
  # differ by several percent are equally good. Populations from several
  # seeds are fitted, because the solver's failures depend on the data. The
  # staged records of RRBLUP_D are the hardest: the error covariance is often
  # estimated as singular, where CG has stopped up to 0.9 below the direct
  # solver. The seeds of those are ones where it did on x86-64. Of 320 fits by
  # a working solver, the worst was 0.05 below.
  logLik = function(d, model, ans){
    M = pullSnpGeno(d$pop, simParam=d$SP)-1
    X = model.matrix(~factor(d$pop@fixEff))
    if(model=="RRBLUP"){
      return(denseFit(d$pop@pheno, X, list(M), list(ans@Vu), ans@Ve)$LL)
    }
    H = 1-abs(M)
    denseFit(d$pop@pheno, cbind(X, rowMeans(H)), list(M, H),
             list(ans@Vu[1:3, 1:3], ans@Vu[4:6, 4:6]), ans@Ve)$LL
  }
  for(pattern in c("staged", "random", "apart", "level")){
    for(model in c("RRBLUP", "RRBLUP_D")){
      hard = (pattern=="staged") && (model=="RRBLUP_D")
      for(seed in if(hard) c(8, 11, 22, 27) else 1:2){
        d = cgMissingPop(pattern, seed=seed)
        fit = function(...) get(model)(d$pop, traits=1:3, onMissing="none",
                                       simParam=d$SP, ...)
        a = fit(solver="direct", maxIter=500L)
        # A component near zero can keep the iteration from settling to this
        # tolerance, which the likelihood does not depend on
        b = suppressWarnings(withRemlControl(fit(solver="cg"), exact=TRUE,
                                             maxIter=100L, tol=1e-5))
        expect_equal(logLik(d, model, b), logLik(d, model, a),
                     tolerance=0.15, scale=1,
                     info=paste(pattern, model, "seed", seed))
      }
    }
  }
})

test_that("CG the standard step reaches what the augmented one does", {
  skip_on_cran()
  d = cgMissingPop("apart")
  fit = function(augmented){
    withRemlControl(RRBLUP(d$pop, traits=1:3, onMissing="none",
                           simParam=d$SP), exact=TRUE, maxIter=200L,
                    tol=1e-6, augmented=augmented)
  }
  a = fit(TRUE)
  b = fit(FALSE)
  expect_equal(a@Ve, b@Ve, tolerance=1e-3)
  expect_equal(a@Vu, b@Vu, tolerance=1e-2)
})

test_that("CG is repeated by its seed and does not depend on nThreads", {
  d = cgMissingPop("random")
  fit = function(nThreads){
    set.seed(7311)
    RRBLUP_D(d$pop, traits=1:3, onMissing="none", nThreads=nThreads,
             simParam=d$SP)
  }
  a = suppressWarnings(fit(1L))
  expect_identical(suppressWarnings(fit(1L)), a)
  skip_if(getNumThreads() < 2)
  expect_identical(suppressWarnings(fit(2L)), a)
})

test_that("CG predicts as the direct solver does on linked markers", {
  skip_on_cran()
  set.seed(7312)
  founderPop = runMacs(nInd=50, nChr=5, segSites=150)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  C = matrix(c(1, 0.5, 0.5, 1), 2)
  SP$addTraitA(30, mean=c(0, 0), var=c(1, 1), corA=C)
  SP$addSnpChip(80)
  SP$setVarE(h2=c(0.4, 0.4), corE=C)
  pop = randCross(newPop(founderPop, simParam=SP), 100, nProgeny=8,
                  simParam=SP)
  pop = setPheno(pop, simParam=SP)
  pop@pheno[401:800, 2] = NA
  a = RRBLUP(pop, traits=1:2, solver="direct", onMissing="none", simParam=SP)
  b = RRBLUP(pop, traits=1:2, onMissing="none", simParam=SP)
  ebv = function(ans) setEBV(pop, ans, onlyValues=TRUE, simParam=SP)
  expect_gt(min(diag(cor(ebv(a), ebv(b)))), 0.98)
})

test_that("CG estimates the error variance when no marker varies", {
  # Identical inbreds leave nothing to estimate but the errors. The second
  # trait is recorded only on the best third for the first, so its variance,
  # covariance and mean are right only if the two are fitted together.
  set.seed(7314)
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=40)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10, mean=c(0, 0), var=c(1, 1), corA=diag(2))
  SP$addSnpChip(20)
  SP$setVarE(h2=c(0.5, 0.5))
  pop = makeDH(newPop(founderPop, simParam=SP)[1], 1, simParam=SP)
  pop = self(pop, nProgeny=120, simParam=SP)
  pop@fixEff = rep(1:2, 60)
  z = rnorm(120)
  y = cbind(z, 0.9*z+sqrt(1-0.81)*rnorm(120)) + 5*pop@fixEff
  worst = order(z)[1:80]
  y[worst, 2] = NA
  pop@pheno = unname(y)
  # What every solver says when no term can be estimated
  fit = function(model, solver){
    expect_warning(ans <- get(model)(pop, traits=1:2, solver=solver,
                                     onMissing="none", simParam=SP),
                   "no random term can be estimated")
    ans
  }
  for(model in allModels){
    a = fit(model, "direct")
    b = fit(model, "cg")
    expect_true(all(b@Vu==0), info=model)
    expect_equal(unname(b@Ve), unname(a@Ve), tolerance=1e-4, info=model)
    for(i in 1:2){
      expect_equal(b@gv[[i]]@intercept, a@gv[[i]]@intercept,
                   tolerance=1e-4, info=model)
    }
  }
  # The records of the second trait alone understate both
  expect_gt(b@Ve[2, 2], var(resid(lm(y[, 2]~pop@fixEff))))
  expect_gt(b@Ve[1, 2], 0.6)
})

test_that("CG fits polyploids", {
  set.seed(7313)
  founderPop = quickHaplo(nInd=80, nChr=2, segSites=40, ploidy=4L)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(20, mean=c(0, 0), var=c(1, 1), corA=diag(2))
  SP$addSnpChip(20)
  SP$setVarE(h2=c(0.5, 0.5))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)
  pop@pheno[51:80, 2] = NA
  pop@pheno[1:8, 1] = NA
  for(model in c("RRBLUP", "RRBLUP_D", "RRBLUP_GCA")){
    a = get(model)(pop, traits=1:2, solver="direct", onMissing="none",
                   maxIter=500L, simParam=SP)
    b = get(model)(pop, traits=1:2, varComp=a, estVarComp=FALSE,
                   onMissing="none", simParam=SP)
    pred = function(ans) setEBV(pop, ans, value="gv", onlyValues=TRUE,
                                simParam=SP)
    expect_equal(pred(b), pred(a), tolerance=1e-6, info=model)
  }
})

# ---- 6. Input ----

test_that("INPUT partial records follow onMissing", {
  d = missingTraitPop()
  pop = d$pop
  pop@pheno[1:8, 2] = NA
  expect_error(RRBLUP(pop, traits=1:2, solver="direct", simParam=d$SP),
               "missing values")
  expect_warning(RRBLUP(pop, traits=1:2, solver="direct",
                        onMissing="warning", simParam=d$SP),
                 "8 of 80 individuals fitted have only some of the traits")
  expect_silent(RRBLUP(pop, traits=1:2, solver="direct", onMissing="none",
                       simParam=d$SP))
})

test_that("INPUT a trait with too few records is named", {
  d = missingTraitPop()
  pop = d$pop
  pop@pheno[3:80, 2] = NA
  expect_error(RRBLUP_GCA(pop, traits=1:2, solver="direct",
                          onMissing="none", simParam=d$SP),
               "Trait2 is recorded on too few individuals")
  Y = simMissing()$Y
  Y[, 2] = NA
  s = simMissing()
  expect_error(solveRRBLUPMK(Y, s$X, s$Mlist), "trait 2 must have more")
  Y[1, 1] = Inf
  expect_error(solveRRBLUPMK(Y, s$X, s$Mlist), "infinite")
})

# ---- 7. The exported solvers ----

# Two kernels on fewer levels than records, the second singular
simKernels = function(seed=7320){
  set.seed(seed)
  n = 120
  m = 70
  Z = diag(m)[rep(1:m, length.out=n), ]
  K1 = tcrossprod(matrix(rnorm(m*150), m))/150
  F2 = matrix(rnorm(m*30), m)/sqrt(30)
  F1 = t(chol(K1))
  X = cbind(1, rnorm(n))
  LG = matrix(c(1, 0.5, 0, 0.8), 2)
  Y = X %*% matrix(c(3, 1, -2, 0.5), 2) +
    Z %*% F1 %*% matrix(rnorm(m*2), m) %*% t(LG) +
    Z %*% F2 %*% matrix(rnorm(30*2), 30) %*% t(LG) +
    matrix(rnorm(n*2), n)
  part = Y
  part[71:n, 2] = NA
  part[1:10, 1] = NA
  return(list(Y=Y, part=part, X=X, Z=Z, K1=K1, K2=tcrossprod(F2), F1=F1,
              F2=F2))
}

test_that("SOLVERS solveMKM fits several traits", {
  d = simKernels()
  Zlist = list(d$Z, d$Z)
  Klist = list(d$K1, d$K2)
  for(Y in list(d$Y, d$part)){
    ans = solveMKM(Y, d$X, Zlist, Klist, maxIter=200L, tol=1e-9)
    expect_equal(dim(ans$u[[2]]), c(70L, 2L))
    # The model written out, with the factor of K in the place of markers
    ref = denseFit(Y, d$X, list(d$Z %*% d$F1, d$Z %*% d$F2), ans$Vu, ans$Ve)
    expect_equal(ans$LL, ref$LL, tolerance=1e-8)
    expect_equal(ans$u[[1]], d$F1 %*% ref$u[[1]], tolerance=1e-6)
    expect_equal(ans$u[[2]], d$F2 %*% ref$u[[2]], tolerance=1e-6)
    # Both sides, and a design that is not an incidence matrix
    for(side in 1:2){
      a = AlphaSimR:::.solveMultiKernel(Y, d$X, Zlist, Klist, FALSE, 200L,
                                        1e-9, side)
      expect_equal(a$side, side)
      expect_equal(a$u, ans$u, tolerance=1e-4)
    }
    b = solveMKM(Y, d$X, list(2*d$Z, d$Z), list(d$K1/4, d$K2),
                 maxIter=200L, tol=1e-9)
    expect_equal(b$LL, ans$LL, tolerance=1e-7)
  }
})

test_that("SOLVERS solveMKM with one kernel is the model of solveMVM", {
  d = simKernels()
  for(Y in list(d$Y, d$part)){
    a = solveMKM(Y, d$X, list(d$Z), list(d$K1), maxIter=200L, tol=1e-9)
    b = solveMVM(Y, d$X, d$Z, d$K1, tol=1e-9)
    expect_equal(a$LL, b$LL, tolerance=1e-7)
    expect_equal(a$Vu[[1]], b$Vu, tolerance=1e-3)
    expect_equal(a$Ve, b$Ve, tolerance=1e-3)
    expect_equal(a$beta, b$beta, tolerance=1e-3)
    expect_equal(a$u[[1]], b$u, tolerance=1e-3)
  }
})

test_that("SOLVERS solveMKM accepts a kernel of zeros", {
  d = simKernels()
  zero = matrix(0, 70, 70)
  for(Y in list(d$Y, d$part)){
    a = solveMKM(Y, d$X, list(d$Z, d$Z), list(d$K1, zero), maxIter=200L,
                 tol=1e-9)
    b = solveMKM(Y, d$X, list(d$Z), list(d$K1), maxIter=200L, tol=1e-9)
    expect_equal(a$Vu[[2]], matrix(0, 2, 2))
    expect_equal(a$u[[2]], matrix(0, 70, 2))
    expect_equal(a$LL, b$LL, tolerance=1e-7)
  }
})

test_that("SOLVERS solveRRBLUPMV and solveMVM fit missing values", {
  d = simKernels()
  M = d$Z %*% d$F1
  a = solveRRBLUPMV(d$part, d$X, M, tol=1e-9)
  ref = solveRRBLUPMK(d$part, d$X, list(M), maxIter=200L)
  expect_equal(names(a), c("Vu", "Ve", "beta", "u", "LL", "iter"))
  expect_equal(names(a), names(solveRRBLUPMV(d$Y, d$X, M)))
  expect_equal(a$LL, ref$LL, tolerance=1e-7)
  expect_equal(a$Vu, ref$Vu[[1]], tolerance=1e-3)
  expect_equal(a$u, ref$u[[1]], tolerance=1e-3)
  b = solveMVM(d$part, d$X, d$Z, d$K1, tol=1e-9)
  expect_equal(names(b), names(solveMVM(d$Y, d$X, d$Z, d$K1)))
  expect_equal(b$LL, a$LL, tolerance=1e-7)
  expect_equal(b$u, d$F1 %*% a$u, tolerance=1e-3)
})

test_that("SOLVERS missing values are refused where they cannot be fitted", {
  d = simKernels()
  M = d$Z %*% d$F1
  y = d$part[, 1, drop=FALSE]
  Z = list(d$Z)
  K = list(d$K1)
  expect_error(solveMKM(y, d$X, Z, K), "missing")
  expect_error(solveRRBLUPMK(y, d$X, list(M)), "missing")
  expect_error(solveMVM(y, d$X, d$Z, d$K1), "missing")
  expect_error(solveRRBLUPMV(y, d$X, M), "missing")
  expect_error(solveUVM(y, d$X, d$Z, d$K1), "missing")
  expect_error(solveRRBLUP(y, d$X, M), "missing")
  X = d$X
  X[2, 2] = NA
  expect_error(solveMVM(d$part, X, d$Z, d$K1), "missing")
  expect_error(solveMKM(d$part, X, Z, K), "missing")
  Y = d$part
  Y[30, 1] = Inf
  expect_error(solveMVM(Y, d$X, d$Z, d$K1), "infinite")
  expect_error(solveMKM(Y, d$X, Z, K), "infinite")
  K[[1]] = K[[1]] - 5*diag(70)
  expect_error(solveMKM(d$part, d$X, Z, K), "positive semidefinite")
  expect_error(solveMVM(d$part, d$X, d$Z, K[[1]]), "positive semidefinite")
})

test_that("SOLVERS the EM solvers refuse missing values", {
  d = simKernels()
  M = d$Z %*% d$F1
  y = d$Y[, 1, drop=FALSE]
  bad = function(A){
    A[2, 1] = NA
    A
  }
  em1 = function(y, X, M, useEM){
    AlphaSimR:::.solveRRBLUP_EM(y, X, M, 1, 1, 1e-4, 5L, useEM)
  }
  em2 = function(y, X, M, useEM){
    AlphaSimR:::.solveRRBLUP_EM2(y, X, M, M^2, 1, 1, 1, 1e-4, 5L, useEM)
  }
  em3 = function(y, X, M, useEM){
    AlphaSimR:::.solveRRBLUP_EM3(y, X, M, M^2, M^3, 1, 1, 1, 1, 1e-4, 5L,
                                 useEM)
  }
  for(fit in list(em1, em2, em3)){
    for(useEM in c(TRUE, FALSE)){
      expect_error(fit(bad(y), d$X, M, useEM), "missing")
      expect_error(fit(y, bad(d$X), M, useEM), "missing")
      expect_error(fit(y, d$X, bad(M), useEM), "missing")
    }
    expect_true(all(is.finite(unlist(fit(y, d$X, M, FALSE)))))
  }
})

# ---- 8. Memory ----

test_that("MEMORY RRBLUPMemUse counts missing records", {
  for(model in allModels){
    for(solver in c("cg", "direct")){
      use = function(...) RRBLUPMemUse(nInd=1000, nMarker=2000, model=model,
                                       nTraits=3, solver=solver, ...)
      # Every value recorded is the complete case
      expect_equal(use(nRecords=3000), use())
      expect_true(is.finite(use(nRecords=2000)) && use(nRecords=2000)>0)
    }
    # More recorded values make a larger matrix of them
    expect_lt(RRBLUPMemUse(1000, 2000, model, 3, solver="direct",
                           nRecords=1500),
              RRBLUPMemUse(1000, 2000, model, 3, solver="direct",
                           nRecords=2900))
  }
  # With far more records than markers it grows with the markers
  expect_lt(RRBLUPMemUse(50000, 200, "RRBLUP", 3, solver="direct",
                         nRecords=90000), 5)
  expect_error(RRBLUPMemUse(100, 50, nTraits=2, nRecords=50), "nRecords")
  expect_error(RRBLUPMemUse(100, 50, nTraits=2, nRecords=201), "nRecords")
})

test_that("MEMORY RRBLUPMemUse covers the measured peaks of direct fits", {
  # Peak private memory against the memory in use before the fit, measured as
  # for complete records in test-GS.R, with about 60 percent of the values
  # recorded. The first two fits work with the recorded values and the others
  # with the marker effects.
  covers = function(measured, nRecords, ...){
    expect_gt(RRBLUPMemUse(..., solver="direct", nRecords=nRecords), measured)
  }
  covers(0.315, 2700, nInd=2000, nMarker=3000, nTraits=2)
  covers(0.226, 2200, nInd=1200, nMarker=2000, nTraits=3, model="RRBLUP_D")
  covers(0.504, 11900, nInd=6000, nMarker=1000, nTraits=3)
  covers(0.798, 9900, nInd=5000, nMarker=500, nTraits=3, model="RRBLUP_SCA")
})
