# Worked examples for prototype_merit.R on top of AlphaSimR PR 402.
#
#   R_LIBS=/path/to/library/with/PR402 Rscript --vanilla prototype_examples.R
#
# Run from this directory. The examples follow the working document's
# definitions: full AGV with both parental origins, BV = 2*GCA from exact
# expected progeny, SCA over a reference factorial, and parental roles with
# imprinting. Each exN() returns tables and plot data and asserts with check()
# every claim that prototype_examples.qmd makes about them. Run as a script,
# it writes the passed checks to results/prototype_examples.txt and the
# figures to results/.

suppressMessages(library(AlphaSimR))
if(!exists("bvProto")) source("prototype_merit.R")
.needPR402()

# Series colours in a fixed order, and inks for text, grid and axes
COL = c(blue="#257de0", orange="#f47230", aqua="#00b894", yellow="#f2a600",
        ink="#191919", ink2="#666666", grid="#e7e7e7", axis="#c2c2c2")

.checks = new.env()
.checks$log = character()
check = function(ok, what){
  if(!isTRUE(ok)) stop("Check failed: ", what)
  .checks$log = c(.checks$log, what)
  invisible(TRUE)
}
near = function(x, y, tol=1e-9) max(abs(as.numeric(x) - as.numeric(y))) < tol
rmse = function(x, y) sqrt(mean((x - y)^2))
popVar1 = function(v) mean((v - mean(v))^2) # population variance, divisor n

# ============================================================================
# Example 1. The working document's one-locus examples on AlphaSimR
# populations
# ============================================================================
ex1 = function(){
  # Founders with exact ordered genotype counts at one locus. The first
  # haplotype of each individual is maternal (PR 402), so 0|1 carries a
  # maternal 0 and a paternal 1.
  ordered = function(counts){
    hm = rep(c(0L, 0L, 1L, 1L), counts)
    hp = rep(c(0L, 1L, 0L, 1L), counts)
    as.vector(rbind(hm, hp))
  }
  cDoc = c(4, 1, 3, 2)   # ordered frequencies 0.4, 0.1, 0.3, 0.2
  cF = c(49, 21, 21, 9)  # Hardy-Weinberg proportions at p = 0.3
  cM = c(1, 9, 9, 81)    # Hardy-Weinberg proportions at p = 0.9
  H = matrix(c(ordered(cDoc), ordered(cF), ordered(cM)), ncol=1)
  fh = newMapPop(genMap=list(c(Q1=0)), haplotypes=list(H))
  SP = SimParam$new(fh)
  SP$nThreads = 1L
  a = 1; d = 0.75; imp = 0.5
  SP$importTrait("Q1", addEff=a, domEff=d, impEff=imp, intercept=0,
                 name="ADI")
  founders = newPop(fh, simParam=SP)
  pop = founders[1:10]
  females = founders[11:110]
  males = founders[111:210]
  # One individual of each ordered genotype: 0|0, 0|1, 1|0, 1|1
  each = function(p, counts) p[cumsum(c(1, counts))[1:4]]
  geno = c("0|0", "0|1", "1|0", "1|1")
  cand = each(pop, cDoc)
  check(near(gv(cand), c(-a, d + imp, d - imp, a)),
        "Ex1: the imported trait gives 0|0, 0|1, 1|0 and 1|1 the genetic values -a, d + i, d - i and a")

  # The working document's enumeration, repeated here to compare
  w = cDoc/sum(cDoc)
  hm = c(0, 0, 1, 1); hp = c(0, 1, 0, 1); x = hm + hp
  own = a*(x - 1) + d*x*(2 - x) + imp*(hp - hm)
  Z = sweep(cbind(hm, hp), 2, colSums(cbind(hm, hp)*w))
  docAGV = as.vector(Z %*% solve(crossprod(Z, Z*w), crossprod(Z, w*own)))
  cross = outer(x/2, x/2, Vectorize(function(tf, tm){
    sum(c((1 - tf)*(1 - tm), (1 - tf)*tm, tf*(1 - tm), tf*tm)*own)
  }))
  rawF = as.vector(cross %*% w)
  rawM = as.vector(t(cross) %*% w)
  mu = as.numeric(t(w) %*% cross %*% w)
  docSCA = cross - outer(rawF, rawM, "+") + mu

  current = bv(pop, simParam=SP)[cumsum(c(1, cDoc))[1:4], 1]
  idComp = id(pop, simParam=SP)[cumsum(c(1, cDoc))[1:4], 1]
  tabDoc = data.frame(
    genotype=geno, frequency=w, G=as.numeric(gv(cand)),
    currentBv=current, id=idComp,
    agv=agvProto(cand, refPop=pop, simParam=SP)[, 1],
    bvFemale=bvProto(cand, matePop=pop, refPop=pop, role="female",
                     simParam=SP)[, 1],
    bvMale=bvProto(cand, matePop=pop, refPop=pop, role="male",
                   simParam=SP)[, 1])
  check(near(tabDoc$agv, docAGV) &&
          near(tabDoc$bvFemale, 2*(rawF - mu)) &&
          near(tabDoc$bvMale, 2*(rawM - mu)),
        "Ex1: on AlphaSimR populations, AGV and female and male BV reproduce the working document's enumeration")
  check(near(tabDoc$agv, tabDoc$currentBv + tabDoc$id),
        "Ex1: AGV equals PR 402's bv() + id()")
  S = scaProto(cand, cand, refPop=pop, simParam=SP)[, 1]
  check(near(S, as.vector(t(docSCA))) &&
          near(docSCA, -d/2*outer(x - sum(w*x), x - sum(w*x))),
        "Ex1: SCA reproduces the enumeration and the closed form -d/2 (x_i - 2p)(x_j - 2p): imprinting cancels")

  # The paper's Table C2: each pool is the reference population for its
  # own members and the mate population for the other pool
  fc = each(females, cF)
  mc = each(males, cM)
  tabC2 = data.frame(
    pool=rep(c("Female", "Male"), each=4), genotype=rep(geno, 2),
    currentBv=c(bv(females, simParam=SP)[cumsum(c(1, cF))[1:4], 1],
                bv(males, simParam=SP)[cumsum(c(1, cM))[1:4], 1]),
    agv=c(agvProto(fc, refPop=females, simParam=SP)[, 1],
          agvProto(mc, refPop=males, simParam=SP)[, 1]),
    bv=c(bvProto(fc, matePop=males, refPop=females, role="female",
                 simParam=SP)[, 1],
         bvProto(mc, matePop=females, refPop=males, role="male",
                 simParam=SP)[, 1]))
  check(near(tabC2$agv, c(-0.78, 1.02, 0.02, 1.82, -0.72, 0.18, -0.82, 0.08)) &&
          near(tabC2$bv, c(0.06, -0.04, -0.04, -0.14, -3.24, -1.44, -1.44, 0.36)) &&
          near(tabC2$currentBv,
               c(-0.78, 0.52, 0.52, 1.82, -0.72, -0.32, -0.32, 0.08)),
        "Ex1: agvProto(), bvProto() and PR 402's bv() reproduce the paper's Table C2 on AlphaSimR populations")
  Sp = scaProto(fc, mc, refPop=list(female=females, male=males),
                simParam=SP)[, 1]
  check(near(Sp, as.vector(t(-d/2*outer(x - 0.6, x - 1.8)))),
        "Ex1: SCA between the paper's pools is -d/2 (x_i - 2p_f)(x_j - 2p_m)")
  list(tabDoc=tabDoc, tabC2=tabC2)
}

# ============================================================================
# Example 2. What BV and AGV depend on
# ============================================================================

# A population with the given haplotypes (rows), on simParam's map
popFromHaplo = function(H, simParam, ploidy){
  chr = rep(seq_along(simParam$segSites), simParam$segSites)
  mp = newMapPop(genMap=simParam$genMap,
                 haplotypes=lapply(seq_along(simParam$segSites),
                                   function(c) H[, chr == c, drop=FALSE]),
                 ploidy=ploidy)
  newPop(mp, simParam=simParam)
}

# Pools derived from M: with M's allele frequencies but different genotype
# structure, and with different allele frequencies
makePools = function(M, simParam){
  H = pullSegSiteHaplo(M, simParam=simParam)
  P = M@ploidy
  list("Mates" = M,
       "Shuffled" = popFromHaplo(apply(H, 2, sample), simParam, P),
       "Homozygous" = popFromHaplo(H[rep(seq_len(nrow(H)), each=P), ],
                                   simParam, P),
       "Top 10" = selectInd(M, 10, use="gv", simParam=simParam))
}

alleleFreq = function(pop, simParam){
  colMeans(pullSegSiteGeno(pop, simParam=simParam))/pop@ploidy
}

# Observed over random-union proportion of heterozygous genotypes
hetRatio = function(pop, simParam){
  P = pop@ploidy
  X = pullSegSiteGeno(pop, simParam=simParam)
  p = colMeans(X)/P
  mean(X > 0 & X < P)/mean(1 - p^P - (1 - p)^P)
}

# Mean r^2 between segregating sites on the same chromosome, over haplotypes
ldR2 = function(pop, simParam){
  H = pullSegSiteHaplo(pop, simParam=simParam)
  chr = rep(seq_along(simParam$segSites), simParam$segSites)
  mean(unlist(lapply(unique(chr), function(c){
    h = H[, chr == c, drop=FALSE]
    h = h[, apply(h, 2, stats::var) > 0, drop=FALSE]
    if(ncol(h) < 2L) return(numeric(0))
    r = stats::cor(h)
    r[upper.tri(r)]^2
  })))
}

# Largest change across candidates, per trait, from the first pool's values
maxChange = function(values){
  lapply(values, function(v) apply(abs(v - values[[1]]), 2, max))
}

# Candidates are evaluated with each pool as the mate population for BV
# (both roles), as the reference population of BV with the mates fixed, and
# as the reference population for AGV and SCA.
dependence = function(cand, pools, simParam){
  bvRole = function(r){
    maxChange(lapply(pools, function(M){
      bvProto(cand, matePop=M, refPop=cand, role=r, simParam=simParam)
    }))
  }
  bvF = bvRole("female")
  bvM = bvRole("male")
  # The pool as BV's reference population, with the mates fixed: each
  # change is one constant per trait, the shift of the zero
  bvRefValues = lapply(pools, function(R){
    bvProto(cand, matePop=pools[[1]], refPop=R, role="female",
            simParam=simParam)
  })
  bvRefShift = lapply(bvRefValues, function(v) v[1, ] - bvRefValues[[1]][1, ])
  bvRefConstant = all(vapply(bvRefValues, function(v){
    isConstant = function(x) diff(range(x)) < 1e-9
    all(apply(v - bvRefValues[[1]], 2, isConstant))
  }, logical(1)))
  agv = maxChange(lapply(pools, function(R){
    agvProto(cand, refPop=R, simParam=simParam)
  }))
  Fe = cand[1:10]
  Ma = cand[11:20]
  sca = maxChange(lapply(pools, function(R){
    scaProto(Fe, Ma, refPop=R, simParam=simParam)
  }))
  p0 = alleleFreq(pools[[1]], simParam)
  list(desc=data.frame(
         pool=names(pools),
         nInd=vapply(pools, function(x) x@nInd, numeric(1)),
         maxDp=vapply(pools, function(x){
           max(abs(alleleFreq(x, simParam) - p0))
         }, numeric(1)),
         het=vapply(pools, hetRatio, numeric(1), simParam=simParam),
         ld=vapply(pools, ldR2, numeric(1), simParam=simParam),
         row.names=NULL),
       bv=Map(pmax, bvF, bvM), agv=agv, sca=sca,
       bvRefShift=bvRefShift, bvRefConstant=bvRefConstant)
}

ex2 = function(seed=11){
  set.seed(seed)
  fh = quickHaplo(nInd=60, nChr=5, segSites=40)
  SP = SimParam$new(fh)
  SP$nThreads = 1L
  SP$addTraitAD(10, meanDD=0.6, varDD=0.3, name="AD")
  SP$addTraitADI(10, meanDD=0.6, varDD=0.3, meanID=0, varID=1, name="ADI")
  SP$addTraitADEI(10, meanDD=0.6, varDD=0.3, relAA=1, meanID=0, varID=1,
                  name="ADEI")
  founders = newPop(fh, simParam=SP)
  cand = founders[1:30]
  # Mates descend from six founders, so their loci are in LD
  mates = randCross(founders[31:36], 60, simParam=SP)
  dip = dependence(cand, makePools(mates, SP), SP)

  fh4 = quickHaplo(nInd=60, nChr=3, segSites=30, ploidy=4L)
  SP4 = SimParam$new(fh4)
  SP4$nThreads = 1L
  SP4$addTraitAD(6, meanDD=1, varDD=0.4, name="AD")
  SP4$addTraitADEI(6, meanDD=0.5, varDD=0.3, relAA=1, meanID=0, varID=1,
                   name="ADEI")
  f4 = newPop(fh4, simParam=SP4)
  tet = dependence(f4[1:30], makePools(randCross(f4[31:36], 60,
                                                 simParam=SP4), SP4), SP4)

  same = 2:3 # pools with the mates' allele frequencies
  biggest = function(x, k) max(unlist(x[k]))
  check(all(dip$desc$maxDp[same] == 0) && all(tet$desc$maxDp[same] == 0) &&
          dip$desc$het[3] == 0 && dip$desc$ld[2] < dip$desc$ld[1]/5,
        "Ex2: the shuffled and homozygous pools keep the mates' allele frequencies but not their LD or heterozygosity")
  check(biggest(dip$bv, same) < 1e-10 && biggest(tet$bv, same) < 1e-10,
        "Ex2: BV is unchanged when the mates' genotypes are reshuffled or made homozygous at the same allele frequencies: diploid A+D, A+D+I and A+D+E+I, tetraploid A+D and A+D+E+I, both parental roles")
  check(min(unlist(dip$bv[4])) > 1e-3 && min(unlist(tet$bv[4])) > 1e-3,
        "Ex2: BV changes when the mates' allele frequencies change")
  check(biggest(dip$sca, same) < 1e-10 && biggest(tet$sca, same) < 1e-10,
        "Ex2: SCA is unchanged when its reference populations are replaced by populations with the same allele frequencies")
  shiftOf = function(x, trait) abs(vapply(x$bvRefShift[same], function(v){
    v[[trait]]
  }, numeric(1)))
  check(dip$bvRefConstant && tet$bvRefConstant &&
          all(c(shiftOf(dip, "AD"), shiftOf(dip, "ADI")) < 1e-10) &&
          all(c(shiftOf(dip, "ADEI"), shiftOf(tet, "AD"),
                shiftOf(tet, "ADEI")) > 1e-3),
        "Ex2: as BV's reference population, a pool with the mates' allele frequencies leaves diploid A+D and A+D+I values unchanged but shifts diploid A+D+E+I and tetraploid values by one constant per trait")
  check(min(unlist(dip$agv[same])) > 1e-3 && min(unlist(tet$agv[same])) > 1e-3,
        "Ex2: AGV changes when its reference population's genotype structure changes at the same allele frequencies")
  list(dip=dip, tet=tet)
}

# ============================================================================
# Example 3. A simulated progeny test
# ============================================================================

# Every candidate is crossed with every candidate, itself included, with
# nProgeny progeny per cross, by AlphaSimR's meiosis. The candidates are the
# mate and the reference population, as in the defaults. Grouping progeny by
# mother gives the female role and by father the male role.
progenyTest = function(cand, nProgeny, simParam){
  n = cand@nInd
  plan = cbind(rep(seq_len(n), each=n), rep(seq_len(n), times=n))
  prog = makeCross2(cand, cand, crossPlan=plan, nProgeny=nProgeny,
                    simParam=simParam)
  G = gv(prog)
  byParent = function(parent){
    who = match(parent, cand@id)
    k = tabulate(who, n)
    m = rowsum(G, who)/k
    v = (rowsum(G^2, who) - k*m^2)/(k - 1)
    list(gca=sweep(m, 2, colMeans(m)), se=sqrt(v/k))
  }
  list(female=byParent(prog@mother), male=byParent(prog@father))
}

ex3 = function(seed=21, nProgeny=100L){
  set.seed(seed)
  fh = quickHaplo(nInd=30, nChr=10, segSites=20)
  SP = SimParam$new(fh)
  SP$nThreads = 1L
  SP$addTraitAD(4, meanDD=0.8, varDD=0.3, name="AD")
  # Strong imprinting (imprinting degrees with variance 1) separates roles
  SP$addTraitADI(4, meanDD=0.8, varDD=0.3, meanID=0, varID=1, name="ADI")
  SP$addTraitAE(4, relAA=1.5, name="AE") # pairs may be linked
  cand = newPop(fh, simParam=SP)
  o = progenyTest(cand, nProgeny, SP)
  g = list(female=gcaProto(cand, role="female", simParam=SP),
           male=gcaProto(cand, role="male", simParam=SP))
  cur = bv(cand, simParam=SP)/2
  agvHalf = agvProto(cand, simParam=SP)/2

  fh4 = quickHaplo(nInd=30, nChr=4, segSites=20, ploidy=4L)
  SP4 = SimParam$new(fh4)
  SP4$nThreads = 1L
  SP4$addTraitAD(5, meanDD=1, varDD=0.4, name="AD")
  c4 = newPop(fh4, simParam=SP4)
  o4 = progenyTest(c4, nProgeny, SP4)

  panel = function(o, gca, cur, agvHalf, t){
    data.frame(oracle=o$gca[, t], se=o$se[, t], gca=gca[, t],
               current=cur[, t], agv=agvHalf[, t])
  }
  d = list(
    "Diploid A+D" = panel(o$female, g$female, cur, agvHalf, "AD"),
    "Diploid A+D+I, as mothers" = panel(o$female, g$female, cur, agvHalf,
                                        "ADI"),
    "Diploid A+D+I, as fathers" = panel(o$male, g$male, cur, agvHalf, "ADI"),
    "Diploid A+A epistasis" = panel(o$female, g$female, cur, agvHalf, "AE"),
    "Tetraploid A+D" = panel(o4$female,
                             gcaProto(c4, role="female", simParam=SP4),
                             bv(c4, simParam=SP4)/2,
                             agvProto(c4, simParam=SP4)/2, "AD"))
  summ = do.call(rbind, lapply(names(d), function(nm){
    x = d[[nm]]
    data.frame(case=nm, rmseGca=rmse(x$oracle, x$gca),
               rmseCurrent=rmse(x$oracle, x$current),
               rmseAgv=rmse(x$oracle, x$agv),
               maxZ=max(abs(x$oracle - x$gca)/x$se),
               corGca=stats::cor(x$oracle, x$gca))
  }))
  check(all(summ$maxZ < 4) && all(summ$corGca > 0.99),
        "Ex3: BV/2 = GCA agrees with the simulated progeny test within Monte Carlo error in every case and role")
  check(summ$rmseCurrent[1] < 0.1*stats::sd(d[[1]]$oracle),
        "Ex3: for the diploid A+D trait, in founders near Hardy-Weinberg proportions that are their own mates, PR 402's bv()/2 is close to the simulated progeny test")
  check(all(summ$rmseGca[-1] < summ$rmseCurrent[-1]/5) &&
          all(summ$rmseGca[-1] < summ$rmseAgv[-1]/5),
        "Ex3: with imprinting, epistasis or tetraploid dominance, PR 402's bv()/2 and full AGV/2 both miss the simulated progeny test")
  check(near(d[[2]]$gca + d[[3]]$gca, 2*gcaProto(cand, role="average",
                                                 simParam=SP)[, "ADI"]) &&
          !near(d[[2]]$gca, d[[3]]$gca, 1e-3),
        "Ex3: with imprinting the same candidates have different GCAs as mothers and as fathers")
  list(d=d, summ=summ, nProgeny=nProgeny, nCand=cand@nInd)
}

# ============================================================================
# Example 4. Two lines: mates, parental roles, and the cross decomposition
# ============================================================================
ex4 = function(seed=31){
  set.seed(seed)
  fh = quickHaplo(nInd=400, nChr=10, segSites=100)
  SP = SimParam$new(fh)
  SP$nThreads = 1L
  SP$setSexes("yes_sys")
  # Moderate imprinting: imprinting degrees with variance 0.1
  SP$addTraitADI(20, meanDD=0.8, varDD=0.4, meanID=0, varID=0.1, name="ADI")
  SP$setVarE(h2=0.3)
  founders = newPop(fh, simParam=SP)
  line = function(p, nGen=8){
    for(g in seq_len(nGen)){
      p = randCross2(selectInd(p, 10, use="pheno", sex="F", simParam=SP),
                     selectInd(p, 10, use="pheno", sex="M", simParam=SP),
                     nCrosses=200, simParam=SP)
    }
    p
  }
  A = line(founders[1:200])
  B = line(founders[201:400])
  qtlFreq = function(p) colMeans(pullQtlGeno(p, simParam=SP))/2

  # Every line A individual, sexes ignored, with line A as the reference
  # population: as a mother with line A or line B mates, and as a father
  # with line B mates
  motherA = bvProto(A, matePop=A, refPop=A, role="female", simParam=SP)[, 1]
  motherB = bvProto(A, matePop=B, refPop=A, role="female", simParam=SP)[, 1]
  fatherB = bvProto(A, matePop=B, refPop=A, role="male", simParam=SP)[, 1]
  top = function(v, n=20) order(v, decreasing=TRUE)[seq_len(n)]
  overlap = function(u, v) length(intersect(top(u), top(v)))
  comp = data.frame(
    comparison=c("Mates: line A or line B (as mothers)",
                 "Role: as mothers or as fathers (line B mates)"),
    cor=c(stats::cor(motherA, motherB), stats::cor(motherB, fatherB)),
    top20=c(overlap(motherA, motherB), overlap(motherB, fatherB)))
  check(all(comp$cor < 0.95) && all(comp$top20 < 20),
        "Ex4: changing the mate population or the parental role re-ranks the same individuals and changes the top 20")

  # Crosses of line A females with line B males. The factorial of all of
  # them is the reference factorial, so the decomposition is orthogonal.
  Af = A[A@sex == "F"]
  Bm = B[B@sex == "M"]
  G = scaProto(Af, Bm, center=FALSE, simParam=SP)[, 1]
  gF = gcaProto(Af, matePop=Bm, refPop=Af, role="female", simParam=SP)[, 1]
  gM = gcaProto(Bm, matePop=Af, refPop=Bm, role="male", simParam=SP)[, 1]
  S = scaProto(Af, Bm, refPop=list(female=Af, male=Bm), simParam=SP)[, 1]
  i = rep(seq_len(Af@nInd), each=Bm@nInd)
  j = rep(seq_len(Bm@nInd), times=Af@nInd)
  check(near(mean(G) + gF[i] + gM[j] + S, G),
        "Ex4: every A x B cross value is the mean plus female GCA plus male GCA plus SCA")
  vc = c(cross=popVar1(G), gcaFemale=popVar1(gF), gcaMale=popVar1(gM),
         sca=popVar1(S))
  check(near(vc[["cross"]], vc[["gcaFemale"]] + vc[["gcaMale"]] + vc[["sca"]]),
        "Ex4: over the reference factorial, the cross-value variance is the sum of the two GCA variances and the SCA variance")
  tr = SP$traits[[1]]
  XF = sweep(pullQtlGeno(Af, simParam=SP), 2, 2*qtlFreq(Af))
  XM = sweep(pullQtlGeno(Bm, simParam=SP), 2, 2*qtlFreq(Bm))
  check(near(S, as.vector(t(-XF %*% (tr@domEff/2*t(XM))))),
        "Ex4: imprinting cancels from SCA: it is -sum d/2 (x_i - 2p_A)(x_j - 2p_B) in the exact engine too")
  list(motherA=motherA, motherB=motherB, fatherB=fatherB, comp=comp, vc=vc,
       freqDiff=mean(abs(qtlFreq(A) - qtlFreq(B))),
       nA=A@nInd, nAf=Af@nInd, nBm=Bm@nInd)
}

# ============================================================================
# Examples 5 and 6. Across generations, and assessing a genomic prediction
# ============================================================================
generations = function(seed=41, nGen=7){
  set.seed(seed)
  fh = quickHaplo(nInd=500, nChr=10, segSites=200)
  SP = SimParam$new(fh)
  SP$nThreads = 1L
  SP$addTraitAD(50, meanDD=0.5, varDD=0.3, name="AD")
  SP$setVarE(h2=0.3)
  SP$addSnpChip(100)
  gens = list(newPop(fh, simParam=SP))
  for(g in seq_len(nGen)){
    parents = selectInd(gens[[g]], 50, use="pheno", simParam=SP)
    gens[[g + 1]] = randCross(parents, 500, simParam=SP)
  }
  names(gens) = paste0("gen", 0:nGen)
  list(gens=gens, SP=SP)
}

ex5 = function(sim, nGen=6){
  SP = sim$SP
  gens = sim$gens[seq_len(nGen + 1)]
  gen0 = gens[[1]]
  everyone = mergePops(gens)
  byId = function(m, ids) stats::setNames(as.numeric(m[, 1]), ids)
  perGen = function(f) unlist(unname(lapply(gens, function(p){
    byId(f(p), p@id)
  })))
  # Fixed mates and reference population: generation 0
  fixed = byId(bvProto(everyone, matePop=gen0, refPop=gen0, simParam=SP),
               everyone@id)
  # The same mates with generation 3 as the reference population
  fixed3 = byId(bvProto(everyone, matePop=gen0, refPop=gens[[4]],
                        simParam=SP), everyone@id)
  agvFixed = byId(agvProto(everyone, refPop=gen0, simParam=SP), everyone@id)
  # Each generation's own members as mates, generation 0 as reference
  curMates = perGen(function(p){
    bvProto(p, matePop=p, refPop=gen0, simParam=SP)
  })
  current = perGen(function(p) bv(p, simParam=SP))  # PR 402's bv()
  defaults = perGen(function(p) bvProto(p, simParam=SP))

  rows = lapply(seq_along(gens), function(g){
    p = gens[[g]]
    id = p@id
    out = data.frame(gen=g - 1, dG=mean(gv(p)) - mean(gv(gen0)),
                     fixed=mean(fixed[id]), curMates=mean(curMates[id]),
                     agvFixed=mean(agvFixed[id]), current=mean(current[id]),
                     defaults=mean(defaults[id]),
                     corFixedCur=stats::cor(fixed[id], curMates[id]),
                     msFixed=NA_real_, msCurMates=NA_real_,
                     msCurrent=NA_real_)
    if(g > 1L){
      # Mendelian sampling: progeny value less the parent average, with the
      # parents' values from their own generation's evaluation
      ms = function(v) mean(v[id] - (v[p@mother] + v[p@father])/2)
      out$msFixed = ms(fixed)
      out$msCurMates = ms(curMates)
      out$msCurrent = ms(current)
    }
    out
  })
  trend = do.call(rbind, rows)
  later = trend$gen > 0
  check(all(abs(trend$current) < 1e-8) && all(abs(trend$defaults) < 1e-8),
        "Ex5: PR 402's bv() and the proposed defaults average zero in every generation, hiding the trend")
  check(abs(trend$fixed[1]) < 1e-8 && all(diff(trend$fixed) > 0),
        "Ex5: with generation 0 as mate and reference population, BV averages zero in generation 0 and shows the trend")
  check(all(trend$curMates[later] < trend$fixed[later]),
        "Ex5: with each generation's own members as mates, the trend in BV is smaller")
  check(max(abs(trend$agvFixed - trend$fixed)) < 0.05*stats::sd(fixed) &&
          stats::cor(agvFixed, fixed) > 0.99,
        "Ex5: generation 0 is near Hardy-Weinberg proportions, so AGV fitted in it nearly coincides with BV with generation 0 as mate and reference population")
  check(diff(range(fixed - fixed3)) < 1e-9,
        "Ex5: changing the reference population from generation 0 to 3 subtracts one constant from every value in every generation")
  check(all(abs(trend$msFixed[later]) < 0.15*stats::sd(fixed)),
        "Ex5: with fixed mate and reference populations, Mendelian sampling averages close to zero")
  check(all(abs(trend$msCurMates[later]) > 2*abs(trend$msFixed[later])),
        "Ex5: with each generation's own members as mates, parents and progeny are valued with different mates, and Mendelian sampling is biased")
  check(all(abs(trend$msCurrent[later]) > 3*abs(trend$msFixed[later])),
        "Ex5: with PR 402's bv(), recentered in every generation, parents and progeny do not share a zero")
  list(trend=trend, nGen=nGen, sdFixed=stats::sd(fixed),
       shift=unname(fixed[1] - fixed3[1]))
}

ex6 = function(sim, nGen=6){
  SP = sim$SP
  gens = sim$gens
  gen0 = gens[[1]]
  train = mergePops(gens[nGen:(nGen + 1)])  # estimation/training population
  cand = gens[[nGen + 2]]
  sol = RRBLUP(train, use="pheno", simParam=SP)
  ebvCand = setEBV(cand, sol, simParam=SP)@ebv[, 1]
  ebvGen0 = setEBV(gen0, sol, simParam=SP)@ebv[, 1]
  targets = list(
    list(name="PR 402 bv(): dosage AGV, refPop = candidates",
         t=bv(cand, simParam=SP)[, 1], zero="candidates"),
    list(name="BV, matePop = candidates, refPop = candidates",
         t=bvProto(cand, simParam=SP)[, 1], zero="candidates"),
    list(name="BV, matePop = candidates, refPop = gen0",
         t=bvProto(cand, matePop=cand, refPop=gen0, simParam=SP)[, 1],
         zero="gen0"),
    list(name="BV, matePop = gen0, refPop = gen0",
         t=bvProto(cand, matePop=gen0, refPop=gen0, simParam=SP)[, 1],
         zero="gen0"),
    list(name="AGV, refPop = gen0",
         t=agvProto(cand, refPop=gen0, simParam=SP)[, 1], zero="gen0"))
  assess = do.call(rbind, lapply(targets, function(x){
    e = ebvCand - if(x$zero == "gen0") mean(ebvGen0) else mean(ebvCand)
    data.frame(target=x$name, ebvZero=x$zero, cor=stats::cor(x$t, e),
               slope=unname(stats::coef(stats::lm(x$t ~ e))[2]),
               meanTarget=mean(x$t), meanEbv=mean(e),
               bias=mean(x$t) - mean(e))
  }))
  check(near(assess$cor[2], assess$cor[3]) &&
          near(assess$slope[2], assess$slope[3]) &&
          abs(assess$bias[3] - assess$bias[2]) > 0.1,
        "Ex6: changing the reference population changes the bias, not the correlation or slope")
  check(abs(assess$cor[4] - assess$cor[3]) > 1e-3,
        "Ex6: changing the mate population changes the correlation too")
  list(assess=assess, nTrain=train@nInd, nCand=cand@nInd,
       nSnp=SP$snpChips[[1]]@nLoci)
}

# ============================================================================
# Figures
# ============================================================================

# An empty panel with hairline grid and axes, title on the left
.panel = function(xlim, ylim, main, xlab, ylab){
  plot(NA, xlim=xlim, ylim=ylim, axes=FALSE, xlab="", ylab="", main="")
  xt = pretty(xlim)
  yt = pretty(ylim)
  abline(v=xt, h=yt, col=COL[["grid"]], lwd=1)
  axis(1, at=xt, col=COL[["axis"]], col.ticks=COL[["axis"]],
       col.axis=COL[["ink2"]], lwd=1, cex.axis=0.85)
  axis(2, at=yt, col=COL[["axis"]], col.ticks=COL[["axis"]],
       col.axis=COL[["ink2"]], lwd=1, cex.axis=0.85, las=1)
  title(main=main, adj=0, font.main=1, col.main=COL[["ink"]],
        cex.main=1.05, line=0.9)
  # mtext() sizes are absolute, so scale them with the layout's cex
  mtext(xlab, side=1, line=2.4, col=COL[["ink2"]], cex=0.85*par("cex"))
  mtext(ylab, side=2, line=2.9, col=COL[["ink2"]], cex=0.85*par("cex"))
}

.dots = function(x, y, col){
  points(x, y, pch=21, bg=col, col="white", lwd=1.2, cex=1.25)
}

.identity = function() abline(0, 1, lty="64", lwd=1.5, col=COL[["ink2"]])

# Setting mfrow resets cex, so cex is set afterwards
.par = function(mfrow, cex=1){
  op = par(mfrow=mfrow, mar=c(4, 4.4, 2.4, 1), family="sans",
           fg=COL[["axis"]])
  par(cex=cex)
  op
}

plotEx3 = function(e){
  op = .par(c(2, 3), cex=0.8)
  on.exit(par(op))
  for(nm in names(e$d)){
    x = e$d[[nm]]
    r = range(unlist(x[c("oracle", "gca", "current")]))
    .panel(r, r, nm, "Simulated progeny test", "Predicted from parents")
    .identity()
    .dots(x$oracle, x$current, COL[["orange"]])
    .dots(x$oracle, x$gca, COL[["blue"]])
  }
  plot.new()
  legend("left", bty="n", pch=c(21, 21, NA), lty=c(NA, NA, "64"),
         lwd=c(1.2, 1.2, 1.5), pt.bg=COL[c("blue", "orange", "ink2")],
         col=c("white", "white", COL[["ink2"]]), pt.cex=1.6,
         text.col=COL[["ink"]], y.intersp=1.6,
         legend=c("BV/2 = GCA, the proposed bv()/2",
                  "PR 402's bv()/2, an own-value AGV",
                  "Equality"))
}

plotEx4 = function(e){
  op = .par(c(1, 2))
  on.exit(par(op))
  r = range(c(e$motherA, e$motherB, e$fatherB))
  .panel(r, r, sprintf("The mate population changes rankings (r = %.2f)",
                       e$comp$cor[1]),
         "BV as mother, line A mates", "BV as mother, line B mates")
  .identity()
  .dots(e$motherA, e$motherB, COL[["blue"]])
  .panel(r, r, sprintf("The parental role changes rankings (r = %.2f)",
                       e$comp$cor[2]),
         "BV as mother, line B mates", "BV as father, line B mates")
  .identity()
  .dots(e$motherB, e$fatherB, COL[["blue"]])
}

plotEx5 = function(e){
  d = e$trend
  op = .par(c(1, 2))
  on.exit(par(op))
  y = cbind(d$dG, d$fixed, d$curMates, d$current)
  cols = c(COL[["ink2"]], COL[["blue"]], COL[["orange"]], COL[["aqua"]])
  .panel(range(d$gen), range(y), "Cohort means", "Generation",
         "Mean value")
  for(k in seq_len(ncol(y))){
    lines(d$gen, y[, k], col=cols[k], lwd=2)
    points(d$gen, y[, k], pch=21, bg=cols[k], col="white", lwd=1.2, cex=1.2)
  }
  legend("topleft", bty="n", lwd=2, pch=21, pt.bg=cols, col=cols,
         pt.cex=1.2, text.col=COL[["ink"]], cex=0.85, y.intersp=1.3,
         legend=c("Genetic value, change from gen. 0",
                  "BV: gen. 0 mates, gen. 0 reference",
                  "BV: own mates, gen. 0 reference",
                  "PR 402's bv(): recentered"))
  ylim = c(min(0.9, min(d$corFixedCur)), 1)
  .panel(range(d$gen), ylim, "BV with gen. 0 mates versus own mates",
         "Generation", "Correlation within the generation")
  lines(d$gen, d$corFixedCur, col=COL[["blue"]], lwd=2)
  points(d$gen, d$corFixedCur, pch=21, bg=COL[["blue"]], col="white",
         lwd=1.2, cex=1.2)
}

# ============================================================================
buildExamples = function(){
  sim = generations()
  list(ex1=ex1(), ex2=ex2(), ex3=ex3(), ex4=ex4(), ex5=ex5(sim),
       ex6=ex6(sim), checks=.checks$log,
       version=as.character(packageVersion("AlphaSimR")))
}

if(sys.nframe() == 0L){
  res = buildExamples()
  dir.create("results", showWarnings=FALSE)
  png("results/fig_progeny_test.png", 2000, 1250, res=170)
  plotEx3(res$ex3)
  dev.off()
  png("results/fig_two_lines.png", 1800, 860, res=170)
  plotEx4(res$ex4)
  dev.off()
  png("results/fig_generations.png", 1900, 860, res=170)
  plotEx5(res$ex5)
  dev.off()
  cat(sprintf("%d checks passed (AlphaSimR %s)\n", length(res$checks),
              res$version))
  writeLines(c(sprintf("%d checks passed with AlphaSimR %s",
                       length(res$checks), res$version),
               paste("-", res$checks)),
             "results/prototype_examples.txt")
}
