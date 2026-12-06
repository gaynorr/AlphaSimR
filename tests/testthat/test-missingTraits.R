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

fitMissing = function(Y, d, Mlist=d$Mlist){
  AlphaSimR:::.solveMultiKernel(Y, d$X, Mlist, list(), TRUE, 500L, 1e-10, 0L)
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
  for(i in names(pat)){
    Y = pat[[i]]
    ans = fitMissing(Y, d)
    expect_equal(ans$side, 1)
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
  ans = fitMissing(rbind(d$Y, NA), e)
  expect_equal(ans$LL, ref$LL, tolerance=1e-8)
  expect_equal(ans$Vu, ref$Vu, tolerance=1e-4)
  expect_equal(ans$Ve, ref$Ve, tolerance=1e-4)
  expect_equal(ans$beta, ref$beta, tolerance=1e-4)
  expect_equal(ans$u, ref$u, tolerance=1e-4)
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

# ---- 5. Input ----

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
  expect_error(AlphaSimR:::.solveMultiKernel(missingPatterns(s)$staged, s$X,
                                             s$Mlist, list(), TRUE, 10L,
                                             1e-6, 2L), "record side")
})
