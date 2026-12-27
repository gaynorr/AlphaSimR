# Checks of the AGV/BV contract in AGV_BV_refPop_plan.md on AlphaSimR devel
#
#   R_LIBS=/path/to/library/with/devel Rscript --vanilla devel_checks.R
#
# Run from this directory. It needs devel after PR 402 (first run at 940bc897,
# 3.0.3.9001). Every check() stops on failure. Run as a script, it writes the
# passed checks to results/devel_checks.txt.
#
# The planned functions are written with today's: agv() is today's bv(), and
# the planned bv() is 2*gca(). Once AlphaSimR has agv(), it is used instead.
#
# Paper: Lopez-Carbonell et al. (2026), doi:10.64898/2026.11.23.767970

suppressMessages(library(AlphaSimR))
hasAgv = "agv" %in% getNamespaceExports("AlphaSimR")
agv = function(pop, SP){
  (if(hasAgv) AlphaSimR::agv else AlphaSimR::bv)(pop, simParam=SP)[, 1]
}
bvNew = function(pop, SP, ...) 2*gca(pop, ..., simParam=SP)[, 1]
# The paper's AGV, which fits maternal and paternal dosages separately
agvOrigin = function(pop, SP) agv(pop, SP) + id(pop, simParam=SP)[, 1]

.checks = new.env()
.checks$log = character()
check = function(ok, what){
  if(!isTRUE(ok)) stop("Check failed: ", what)
  .checks$log = c(.checks$log, what)
  invisible(TRUE)
}
near = function(x, y, tol=1e-9) max(abs(as.numeric(x) - as.numeric(y))) < tol
fails = function(expr) inherits(try(expr, silent=TRUE), "try-error")
newSP = function(founders){
  SP = SimParam$new(founders)
  SP$nThreads = 1L
  SP
}
qtl = function(pop, SP) pullQtlGeno(pop, simParam=SP)
freq = function(pop, SP) colMeans(qtl(pop, SP))/2

# ============================================================================
# 1. The paper's Tables C1 and C2: a=1, d=0.75, and i=0 or 0.5. The common
# population has p=0.6, and the female and male pools p=0.3 and p=0.9.
# Genotypes are maternal/paternal, in the order 0/0, 0/1, 1/0, 1/1.
# ============================================================================
# pPat is the paternal allele frequency, when it differs from the maternal p
oneLocus = function(p, i, sex=NULL, pPat=p){
  counts = unlist(Map(function(p, q) 100*c((1-p)*(1-q), (1-p)*q, p*(1-q), p*q),
                      p, pPat))
  counts = as.integer(round(counts))
  mat = rep(rep(c(0, 0, 1, 1), length(p)), counts)
  pat = rep(rep(c(0, 1, 0, 1), length(p)), counts)
  founders = newMapPop(list(0), list(matrix(c(rbind(mat, pat)), ncol=1)))
  SP = newSP(founders)
  SP$manAddTrait(new("Trait", nLoci=1L, lociPerChr=1L, lociLoc=1L, addEff=1,
                     domEff=0.75, impEff=if(i==0) numeric() else i,
                     intercept=0, name="x"))
  pop = newPop(founders, simParam=SP)
  if(!is.null(sex)) pop@sex = rep(sex, each=100)
  list(pop=pop, SP=SP, genotype=paste(mat, pat, sep="/"))
}
perGenotype = function(x, genotype){
  unname(x)[match(c("0/0", "0/1", "1/0", "1/1"), genotype)]
}
tables = list(
  C1=list(i=0,
          common=c(-1.02, -.17, -.17, .68), female=c(-.78, .52, .52, 1.82),
          male=c(-.72, -.32, -.32, .08),
          commonF=c(-1.02, -.17, -.17, .68), commonM=c(-1.02, -.17, -.17, .68),
          poolF=c(-.24, .16, .16, .56), poolM=c(-2.34, -1.04, -1.04, .26)),
  C2=list(i=0.5,
          common=c(-1.02, .33, -.67, .68), female=c(-.78, 1.02, .02, 1.82),
          male=c(-.72, .18, -.82, .08),
          commonF=c(-.42, -.07, -.07, .28), commonM=c(-1.62, -.27, -.27, 1.08),
          poolF=c(.06, -.04, -.04, -.14), poolM=c(-3.24, -1.44, -1.44, .36)))
for(tab in names(tables)){
  x = tables[[tab]]
  one = oneLocus(0.6, x$i)
  two = oneLocus(c(0.3, 0.9), x$i, sex=c("F", "M"))
  isF = two$pop@sex=="F"
  females = two$pop[isF]
  males = two$pop[!isF]
  check(near(perGenotype(agvOrigin(one$pop, one$SP), one$genotype), x$common) &&
          near(perGenotype(agvOrigin(females, two$SP), two$genotype[isF]), x$female) &&
          near(perGenotype(agvOrigin(males, two$SP), two$genotype[!isF]), x$male),
        paste0("Table ", tab, ": agv() + id() gives every additive genetic value"))
  check(near(perGenotype(bvNew(one$pop, one$SP, role="female"), one$genotype), x$commonF) &&
          near(perGenotype(bvNew(one$pop, one$SP, role="male"), one$genotype), x$commonM) &&
          near(perGenotype(bvNew(females, two$SP, mates=males, role="female"),
                           two$genotype[isF]), x$poolF) &&
          near(perGenotype(bvNew(males, two$SP, mates=females, role="male"),
                           two$genotype[!isF]), x$poolM),
        paste0("Table ", tab, ": 2*gca() gives every breeding value"))
  joint = bvNew(two$pop, two$SP)
  check(near(perGenotype(joint[isF], two$genotype[isF]), x$poolF) &&
          near(perGenotype(joint[!isF], two$genotype[!isF]), x$poolM),
        paste0("Table ", tab, ": so does the default role on females and males together"))
  if(x$i!=0){
    # Total dosage cannot tell the reciprocal heterozygotes apart
    check(near(perGenotype(agv(one$pop, one$SP), one$genotype),
               tables$C1$common),
          "Table C2: agv() alone gives the values of Table C1, without the origin part")
  }
}

# ============================================================================
# 2. When agv() equals the planned bv(). With F the inbreeding coefficient at a
# locus, the slopes are a + d(q-p)(1-F)/(1+F) for AGV and a + d(q-p) for BV.
# ============================================================================
set.seed(11)
founders = quickHaplo(nInd=300, nChr=4, segSites=25)
SP = newSP(founders)
SP$addTrait(25, meanDD=0.6, varDD=0.3)
a = SP$traits[[1]]@addEff
d = SP$traits[[1]]@domEff
base = newPop(founders, simParam=SP)
pops = list("a random mating"=randCross(base, 400, simParam=SP),
            "a selfed"=self(base, nProgeny=2, simParam=SP),
            "a doubled haploid"=makeDH(base, simParam=SP))
for(nm in names(pops)){
  pop = pops[[nm]]
  p = freq(pop, SP)
  F = 1 - colMeans(qtl(pop, SP)==1)/(2*p*(1-p))
  fit = genParam(pop, simParam=SP)
  x = sweep(qtl(pop, SP), 2, 2*p)
  check(near(fit$alpha[[1]], a + d*(1-2*p)*(1-F)/(1+F)),
        paste("In", nm, "population the AGV slope is a + d(q-p)(1-F)/(1+F)"))
  check(near(bvNew(pop, SP, role="average"), x%*%fit$alpha_HW[[1]]) &&
          near(fit$alpha_HW[[1]], a + d*(1-2*p)),
        paste("In", nm, "population 2*gca() is centered dosage times alpha_HW"))
}
check(near(agv(pops[[3]], SP),
           sweep(qtl(pops[[3]], SP), 2, 2*freq(pops[[3]], SP))%*%a) &&
        !near(agv(pops[[3]], SP), bvNew(pops[[3]], SP)),
      "Dominance does not enter the AGV of fully inbred lines, but does enter their BV")

# ============================================================================
# 3. Each parental role has its own zero, also for a purely additive trait
# ============================================================================
SP = newSP(founders)
SP$setSexes("yes_sys")
SP$addTrait(25)
base = newPop(founders, simParam=SP)
parents = c(selectInd(base, 60, use="gv", sex="F", simParam=SP),
            selectInd(base, 20, use="gv", sex="M", simParam=SP))
isF = parents@sex=="F"
shift = 2*(freq(parents, SP) - cbind(freq(parents[isF], SP), freq(parents[!isF], SP)))
shift = colSums(shift*SP$traits[[1]]@addEff)
check(near(bvNew(parents, SP) - agv(parents, SP), shift[ifelse(isF, 1, 2)]) &&
        min(abs(shift)) > 0.01,
      "Additive trait: planned bv() is agv() plus one constant per sex, 2*sum(a*(p - p_sex))")
check(near(bvNew(parents, SP, role="average"), agv(parents, SP)),
      "Additive trait: with role=\"average\" planned bv() equals agv()")

# ============================================================================
# 4. The paper's Price equation (Appendix D): selection changes the expected
# progeny mean by half the mean BV of the selected females plus half that of
# the selected males, less 2*sum(d*dpf*dpm)
# ============================================================================
SP = newSP(founders)
SP$setSexes("yes_sys")
SP$addTrait(25, meanDD=0.6, varDD=0.3, meanID=0.4, varID=0.2)
base = newPop(founders, simParam=SP)
females = base[base@sex=="F"]
males = base[base@sex=="M"]
selF = selectInd(females, 40, use="gv", simParam=SP)
selM = selectInd(males, 8, use="gv", simParam=SP)
progenyMean = function(f, m) mean(gca(f, m, "female", center=FALSE, simParam=SP))
change = progenyMean(selF, selM) - progenyMean(females, males)
bvF = bvNew(females, SP, mates=males, role="female")[match(selF@id, females@id)]
bvM = bvNew(males, SP, mates=females, role="male")[match(selM@id, males@id)]
both = sum(SP$traits[[1]]@domEff*(freq(selF, SP) - freq(females, SP))*
             (freq(selM, SP) - freq(males, SP)))
check(near(change, mean(bvF)/2 + mean(bvM)/2 - 2*both),
      "Response to selection equals the paper's Price equation, with imprinting and dominance")

# ============================================================================
# 5. What a changed bv() meets in old scripts
# ============================================================================
check(!fails(agv(females, SP)) && fails(bvNew(females, SP)) &&
        !fails(bvNew(females, SP, mates=males)),
      "A population of one sex works with agv(), and needs mates for the planned bv()")
mixed = base
mixed@sex[1:4] = "H"
check(!fails(agv(mixed, SP)) && fails(bvNew(mixed, SP)) &&
        !fails(bvNew(mixed, SP, role="average")),
      "A mix of \"H\" with \"F\" and \"M\" works with agv(), and needs a role for the planned bv()")
haploid = reduceGenome(base, simParam=SP)
check(!fails(agv(haploid, SP)) && fails(bvNew(haploid, SP)),
      "An odd ploidy works with agv() and is an error for the planned bv()")
if(!hasAgv){
  check(identical(selectInd(base, 5, use="bv", simParam=SP)@id,
                  selectInd(base, 5, use="bv", mates=males[1:3], role="female",
                            simParam=SP)@id),
        "Today use=\"bv\" accepts mates and role and silently ignores them")
}
seed = .Random.seed
invisible(bvNew(base, SP))
check(identical(seed, .Random.seed), "gca() does not use random numbers")

# ============================================================================
# 6. For the refPop issue: setEBV(targetPop=) already takes effects and zero from
# another population, but it knows only additive and dominance effects
# ============================================================================
SP = newSP(founders)
SP$addTrait(8, meanDD=0.5, varDD=0.3)
SP$addTrait(8, meanDD=0.5, varDD=0.3, relAA=1)
SP$addTrait(8, meanDD=0.5, varDD=0.3, meanID=0.3, varID=0.5)
base = newPop(founders, simParam=SP)
# Mothers and fathers from different pools: 0/1 and 1/0 are not equally frequent
reference = randCross2(selectInd(base, 10, use="gv", simParam=SP),
                       selectInd(base, 10, use="gv", selectTop=FALSE, simParam=SP),
                       60, simParam=SP)
alpha = genParam(reference, simParam=SP)$alpha
agvRef = sapply(1:3, function(t){
  dosage = function(pop) pullQtlGeno(pop, trait=t, simParam=SP)
  sweep(dosage(base), 2, colMeans(dosage(reference)))%*%alpha[[t]]
})
own = new("RRsol", gv=SP$traits, bv=SP$traits, female=SP$traits, male=SP$traits,
          Vu=diag(3), Ve=diag(3))
est = setEBV(base, own, value="bv", targetPop=reference, onlyValues=TRUE,
             simParam=SP)
check(near(agvRef[, 1], est[, 1]),
      "Additive and dominance effects: setEBV(targetPop=) on a trait's own effects gives its AGV relative to another population")
check(!near(agvRef[, 2], est[, 2]) && !near(agvRef[, 3], est[, 3]),
      "With epistasis or imprinting it does not, because setEBV() has neither effect")

# ============================================================================
# 7. Why "est": what a model estimates depends on its records, and the call and
# the column name do not always show it
# ============================================================================
# The default setEBV() after an additive marker model trained on the records y,
# which have next to no error, so there is next to no shrinkage
markerEst = function(pop, y, SP){
  pop@pheno = matrix(y, ncol=1)
  fit = RRBLUP(pop, useQtl=TRUE, snpChip=1, solver="direct", Vu=1, Ve=1e-8,
               estVarComp=FALSE, simParam=SP)
  setEBV(pop, fit, onlyValues=TRUE, simParam=SP)
}
# Own records of the progeny of Table C1's pools, females p=0.3 and males p=0.9
progeny = oneLocus(0.3, 0, pPat=0.9)
estOwn = markerEst(progeny$pop, gv(progeny$pop), progeny$SP)
slope = function(x) (x[4] - x[1])/2
bvSlopes = c(slope(tables$C1$poolF), slope(tables$C1$poolM))
check(near(slope(perGenotype(estOwn[, 1], progeny$genotype)),
           slope(perGenotype(agv(progeny$pop, progeny$SP), progeny$genotype)), 1e-6) &&
        near(slope(perGenotype(estOwn[, 1], progeny$genotype)),
             weighted.mean(bvSlopes, c(0.3*0.7, 0.9*0.1)), 1e-6),
      "Own records of two pools' progeny: RRBLUP() estimates their AGV, whose slope averages the BV slopes of mothers and fathers, weighted by p(1-p)")

SP = newSP(founders)
SP$setTrackPed(TRUE)
SP$addTrait(25, meanDD=0.6, varDD=0.3)
base = newPop(founders, simParam=SP)
candidates = base[1:250]
testers = base[251:300]
estTestcross = markerEst(candidates, gca(candidates, testers, "female", center=FALSE,
                                         simParam=SP), SP)
check(near(estTestcross[, 1] - mean(estTestcross[, 1]),
           gca(candidates, testers, "female", simParam=SP), 1e-6) &&
        grepl("^est_GV_", colnames(estTestcross)) &&
        grepl("^est_GV_", colnames(estOwn)),
      "Testcross means: the same call estimates GCA, under the same column name, est_GV_")
check(near(popVar(estTestcross), popVar(gca(candidates, testers, "female", simParam=SP)),
           1e-6) && varA(candidates, simParam=SP) > 3*popVar(estTestcross),
      "So their variance, the planned varEst(), is that of the GCAs, and less than a third of varA()")

# `value` can name a calculation: the one that the function of the same name
# makes from a trait's effects. gca() centers on the candidates, setEBV() on
# targetPop.
own = new("RRsol", gv=SP$traits, bv=SP$traits, female=SP$traits, male=SP$traits,
          Vu=diag(1), Ve=diag(1))
ownEst = function(value, targetPop=NULL){
  setEBV(candidates, own, value=value, targetPop=targetPop, onlyValues=TRUE,
         simParam=SP)[, 1]
}
ownGca = ownEst("female", testers)
check(near(ownEst("gv"), gv(candidates)) &&
        near(ownEst("bv", candidates), agv(candidates, SP)) &&
        near(ownGca - mean(ownGca), gca(candidates, testers, "female", simParam=SP)),
      "With a trait's own effects as the solution, setEBV() gives gv(), agv() (as value=\"bv\") and, up to a constant, gca()")

# Twenty candidates with an own record and ten progeny, each from its own dam
candidates = setPheno(base[1:20], varE=1, simParam=SP)
progeny = makeCross2(base[21:220], candidates, cbind(1:200, rep(1:20, each=10)),
                     simParam=SP)
progeny = setPheno(progeny, varE=1, simParam=SP)
candidates@fixEff = rep(1L, 20)
progeny@fixEff = rep(2L, 200)
fit = pedBLUP(c(candidates, progeny), Vu=1, Ve=1, estVarComp=FALSE, simParam=SP)
est = setEBV(candidates, fit, value="bv", onlyValues=TRUE, simParam=SP)[, 1]
own = pheno(candidates)[, 1]
progenyMean = tapply(pheno(progeny)[, 1], rep(1:20, each=10), mean)
mix = lm(est ~ own + progenyMean)
# Selection index weights for an own record and the mean of ten half sibs
weights = solve(matrix(c(1 + 1, 1/2, 1/2, 1/4 + (3/4 + 1)/10), 2), c(1, 1/2))
check(near(resid(mix), 0) && near(coef(mix)[2:3], weights) &&
        near(weights, c(0.2917, 0.8333), 1e-4),
      "Own and progeny records: pedBLUP() estimates 0.29 times the own record (AGV) plus 0.83 times the progeny mean (half the BV)")

# ============================================================================
# 8. meanB(), varB(), meanGCA() and varGCA(), the planned means and variances of
# what bv() and gca() return for the same arguments. They are written with
# today's functions until AlphaSimR has them.
# ============================================================================
if(!"varGCA" %in% getNamespaceExports("AlphaSimR")){
  meanGCA = function(pop, ...) colMeans(gca(pop, ...))
  varGCA = function(pop, ...) popVar(gca(pop, ...))
}
if(!"varB" %in% getNamespaceExports("AlphaSimR")){
  meanB = function(pop, ...) colMeans(2*gca(pop, ...))
  varB = function(pop, ...) popVar(2*gca(pop, ...))
}

# 2p(1-p) times the squared slope. In the pools with p=0.3 and p=0.9, these are
# 1.3 and 0.4 for AGV, and 0.4 and 1.3 for BV.
two = oneLocus(c(0.3, 0.9), 0, sex=c("F", "M"))
females = two$pop[two$pop@sex=="F"]
males = two$pop[two$pop@sex=="M"]
check(near(c(varA(females, simParam=two$SP), varA(males, simParam=two$SP)),
           c(0.7098, 0.0288)) &&
        near(c(varB(females, mates=males, simParam=two$SP),
               varB(males, mates=females, simParam=two$SP)), c(0.0672, 0.3042)),
      "Table C1's pools: varA() is 0.71 among females and 0.03 among males, and varB() is 0.07 and 0.30")

SP = newSP(founders)
SP$setSexes("yes_sys")
SP$addTrait(25)
base = newPop(founders, simParam=SP)
parents = c(selectInd(base, 60, use="gv", sex="F", simParam=SP),
            selectInd(base, 20, use="gv", sex="M", simParam=SP))
between = popVar(ave(agv(parents, SP), parents@sex))
check(near(varA(parents, simParam=SP) - varB(parents, simParam=SP), between) &&
        between > 0.01,
      "Additive trait, both sexes: varB() is the variance within the sexes, to which varA() adds the variance between them")

SP = newSP(founders)
SP$setSexes("yes_sys")
SP$addTrait(25, meanDD=0.6, varDD=0.3, meanID=0.4, varID=0.2, relAA=1)
SP$addTrait(25, meanDD=0.6, varDD=0.3)
base = newPop(founders, simParam=SP)
females = base[base@sex=="F"][1:60]
males = base[base@sex=="M"][1:30]
crosses = sca(females, males, center=FALSE, simParam=SP)
SCA = sca(females, males, simParam=SP)
check(near(popVar(crosses), varGCA(females, mates=males, simParam=SP) +
             varGCA(males, mates=females, simParam=SP) + popVar(SCA)),
      "Complete factorial: varGCA() of the females, varGCA() of the males and the variance of sca() add up to the variance among crosses, also with epistasis")

progenyMean = function(pop, mates) meanGCA(pop, mates=mates, center=FALSE, simParam=SP)
check(near(sapply(c("sex", "female", "male", "average"), function(role){
        meanB(base, role=role, simParam=SP)
      }), 0) && near(meanGCA(females, mates=males, simParam=SP), 0) &&
        near(progenyMean(females, males), colMeans(crosses)),
      "meanB() and meanGCA() are zero in every role; with center=FALSE, meanGCA() is the mean of all crosses")

selF = selectInd(females, 15, use="gv", simParam=SP)
selM = selectInd(males, 5, use="gv", simParam=SP)
halfF = progenyMean(selF, males) - progenyMean(females, males)
halfM = progenyMean(selM, females) - progenyMean(males, females)
bvSelF = 2*gca(females, mates=males, simParam=SP)[match(selF@id, females@id), ]
chosen = paste(rep(selF@id, each=5), rep(selM@id, 15), sep="_")
check(near(halfF, colMeans(bvSelF)/2) &&
        near(progenyMean(selF, selM) - progenyMean(females, males),
             halfF + halfM + colMeans(SCA[chosen, ])),
      "Half the mean BV of selected parents is a difference between two meanGCA(center=FALSE); over both sexes, plus the mean SCA of their crosses, it is the response, also with epistasis")

check(near(varA(base, simParam=SP)[1], popVar(agv(base, SP))) &&
        !near(varA(base, simParam=SP)[1], popVar(agvOrigin(base, SP))),
      "With imprinting, varA() is the variance of agv(), and not of agv() + id()")

if(!interactive()){
  out = c(paste0("AlphaSimR ", packageVersion("AlphaSimR"), ", ",
                 length(.checks$log), " checks passed"),
          paste0("- ", .checks$log))
  writeLines(out)
  writeLines(out, "results/devel_checks.txt")
}
