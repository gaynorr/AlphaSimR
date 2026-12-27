context("imprinting")

# The genetic values and the decomposition are checked against calculations
# written out in R from haplotypes, and against a trait with separate effects
# for each parent, which can express the same trait and is worked out by
# different code.

# 1. Helpers ----

impTypes = c("AI", "ADI", "AEI", "ADEI")

# Adds a trait with imprinting of the type named
addImpTrait = function(SP, type, nQtl = 10, ...) {
  args = list(nQtl, meanID = 0.4, varID = 0.3, ...)
  if (grepl("D", type)) args = c(args, meanDD = 0.5, varDD = 0.2)
  if (grepl("E", type)) args = c(args, relAA = 0.5)
  do.call(SP$addTrait, args)
}

# The same trait without imprinting
dropImp = function(trait) {
  trait@impEff = numeric()
  trait
}

# The same trait with imprinting effects of zero
zeroImp = function(trait) {
  trait@impEff[] = 0
  trait
}

newSP = function(founderPop) {
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP
}

# Genetic values written out from haplotypes, at any even ploidy
gvFromPopHaps = function(pop, trait, SP) {
  P = pop@ploidy
  n = nInd(pop)
  H = pullQtlHaplo(pop, trait = 1, simParam = SP)
  hap = rep(seq_len(P), times = n)
  ind = rep(seq_len(n), each = P)
  mat = rowsum(H * (hap <= P / 2), ind)
  pat = rowsum(H * (hap > P / 2), ind)
  x = mat + pat
  xa = (x - P / 2) * (2 / P)
  out = trait@intercept + xa %*% trait@addEff +
    (pat - mat) %*% trait@impEff * (2 / P)
  if (AlphaSimR:::.hasEffect(trait, "domEff")) {
    out = out + (x * (P - x) * (2 / P)^2) %*% trait@domEff
  }
  if (AlphaSimR:::.hasEffect(trait, "epiEff")) {
    E = trait@epiEff
    out = out + (xa[, E[, 1], drop = FALSE] * xa[, E[, 2], drop = FALSE]) %*% E[, 3]
  }
  unname(drop(out))
}

# Populations whose reciprocal heterozygotes differ in frequency in different
# ways: random mating, a cross between two pools, a testcross to one inbred
# male, and inbred lines
impPops = function(SP, founders) {
  pop = newPop(founders, simParam = SP)
  geno = rowSums(pullSegSiteGeno(pop, simParam = SP))
  pool1 = pop[order(geno)[1:15]]
  pool2 = pop[order(-geno)[1:15]]
  list(random = randCross(pop, 60, simParam = SP),
       pools = randCross2(pool1, pool2, 60, simParam = SP),
       testcross = makeCross2(pop, makeDH(pop[1], simParam = SP),
                              cbind(1:40, 1L), simParam = SP),
       inbred = makeDH(pop, simParam = SP))
}

# 2. Adding traits ----

test_that("SETUP traits have the requested effects, mean and variance", {
  set.seed(5101)
  founders = quickHaplo(30, 2, 20)
  for (type in impTypes) {
    SP = newSP(founders)
    addImpTrait(SP, type, mean = 5, var = 2)
    expect_equal(traitType(SP$traits[[1]]), type)
    pop = newPop(founders, simParam = SP)
    expect_equal(unname(meanG(pop)), 5)
    expect_equal(unname(varA(pop, simParam = SP)[1]), 2)
    expect_equal(SP$varG, unname(varG(pop)[1]))

    SP = newSP(founders)
    addImpTrait(SP, type, mean = 5, var = 2, useVarA = FALSE)
    expect_equal(unname(varG(newPop(founders, simParam = SP))[1]), 2)
  }
})

test_that("SETUP a degree of 1 or -1 silences the maternal or paternal allele at every locus", {
  set.seed(5102)
  SP = newSP(quickHaplo(30, 2, 20))
  SP$addTrait(10, meanID = 1)
  SP$addTrait(10, meanID = -1)
  # Both signs of additive effect have to be there for this to mean much
  expect_true(min(SP$traits[[1]]@addEff) < 0 && max(SP$traits[[1]]@addEff) > 0)
  expect_equal(SP$traits[[1]]@addEff - SP$traits[[1]]@impEff, rep(0, 20))
  expect_equal(SP$traits[[2]]@addEff + SP$traits[[2]]@impEff, rep(0, 20))
})

test_that("SETUP other effects are those of the trait without imprinting", {
  founders = quickHaplo(30, 2, 20, inbred = TRUE)
  # Inbred founders show no imprinting, so even the scaling is the same
  set.seed(5103)
  SP1 = newSP(founders)
  SP1$addTrait(10, meanDD = 0.3, varDD = 0.2, relAA = 0.5)
  set.seed(5103)
  SP2 = newSP(founders)
  SP2$addTrait(10, meanDD = 0.3, varDD = 0.2, relAA = 0.5, meanID = 0.5)
  expect_equal(dropImp(SP2$traits[[1]]), SP1$traits[[1]])
})

test_that("SETUP correlated traits, rescaling and importing", {
  set.seed(5104)
  founders = quickHaplo(50, 2, 400)
  SP = newSP(founders)
  SP$addTrait(400, mean = c(0, 0), var = c(1, 1), meanID = c(0, 0),
              varID = c(1, 1), corID = matrix(c(1, 0.8, 0.8, 1), 2))
  degree = sapply(SP$traits, function(x) x@impEff / x@addEff)
  expect_equal(cor(degree)[1, 2], 0.8, tolerance = 0.1)

  old = SP$traits[[1]]
  SP$rescaleTraits(mean = 1, var = 4)
  expect_equal(SP$traits[[1]]@impEff / SP$traits[[1]]@addEff,
               old@impEff / old@addEff)
  pop = newPop(founders, simParam = SP)
  expect_equal(unname(meanG(pop)), c(1, 1))
  expect_equal(unname(diag(varA(pop, simParam = SP))), c(4, 4))

  # Effects are matched to markers by name, not by order
  markers = c("2_7", "1_3", "2_1", "1_9")
  imp = c(27, 13, 21, 19)
  SP = newSP(founders)
  SP$importTrait(markers, addEff = rep(1, 4), impEff = imp)
  SP$importTrait(markers, addEff = rep(1, 4), domEff = rep(1, 4),
                 epiPairs = rbind(c("2_7", "1_3"), c("2_1", "1_9")),
                 epiEff = c(1, 2), impEff = imp)
  expect_equal(traitType(SP$traits[[1]]), "AI")
  expect_equal(traitType(SP$traits[[2]]), "ADEI")
  expect_equal(SP$traits[[1]]@impEff, c(13, 19, 21, 27))
  expect_equal(SP$traits[[2]]@impEff, c(13, 19, 21, 27))
})

# 3. Genetic values ----

test_that("GV values follow the parental origin of alleles", {
  set.seed(5201)
  for (ploidy in c(2L, 4L)) {
    # Dense and sparse QTL use different methods for epistatic pairs
    for (segSites in c(10, 200)) {
      founders = quickHaplo(20, 2, segSites, ploidy = ploidy)
      for (type in impTypes) {
        SP = newSP(founders)
        addImpTrait(SP, type)
        pop = newPop(founders, simParam = SP)
        pop = randCross(pop, 30, simParam = SP)
        trait = SP$traits[[1]]
        expect_equal(unname(gv(pop)[, 1]), gvFromPopHaps(pop, trait, SP))
        expect_equal(unname(genParam(pop, simParam = SP)$gv[, 1]),
                     unname(gv(pop)[, 1]))
      }
    }
  }
})

test_that("GV traits sharing loci match traits on their own", {
  set.seed(5202)
  founders = quickHaplo(20, 2, 30)
  SP = newSP(founders)
  SP$addTrait(10, mean = c(0, 0, 0), var = c(1, 1, 1), meanID = 0.5,
              varID = 0.2, meanDD = 0.3)
  SP$manAddTrait(dropImp(SP$traits[[2]]))
  pop = newPop(founders, simParam = SP)
  for (i in 1:4) {
    SP1 = newSP(founders)
    SP1$manAddTrait(SP$traits[[i]])
    expect_equal(unname(gv(newPop(founders, simParam = SP1))[, 1]),
                 unname(gv(pop)[, i]))
  }
})

test_that("GV an equivalent trait with effects for each parent gives the same values", {
  set.seed(5203)
  founders = quickHaplo(20, 2, 20)
  SP = newSP(founders)
  SP$addTrait(10, meanDD = 0.5, meanID = 0.4, varID = 0.2)
  tr = SP$traits[[1]]
  SP$manAddTrait(new("Trait", nLoci = tr@nLoci, lociPerChr = tr@lociPerChr,
                     lociLoc = tr@lociLoc, addEff = (tr@addEff - tr@impEff) / 2,
                     addEffMale = (tr@addEff + tr@impEff) / 2,
                     domEff = tr@domEff, intercept = tr@intercept, name = "x"))
  pop = randCross(newPop(founders, simParam = SP), 30, simParam = SP)
  expect_equal(unname(gv(pop)[, 1]), unname(gv(pop)[, 2]))
})

test_that("GV founder storage gives the same values and decomposition", {
  founders = quickHaplo(20, 2, 40)
  out = lapply(c("dense", "founder"), function(storage) {
    set.seed(5204)
    SP = SimParam$new(founders, genoStorage = storage)
    SP$nThreads = 1L
    SP$addTrait(10, meanDD = 0.5, meanID = 0.5, varID = 0.2, relAA = 0.3)
    pop = randCross(newPop(founders, simParam = SP), 30, simParam = SP)
    list(gv(pop), genParam(pop, simParam = SP, splitImp = TRUE))
  })
  expect_equal(out[[1]], out[[2]])
})

test_that("GV HybridPop tells the mother from the father", {
  set.seed(5205)
  founders = quickHaplo(12, 2, 20, inbred = TRUE)
  for (type in impTypes) {
    SP = newSP(founders)
    addImpTrait(SP, type)
    pop = newPop(founders, simParam = SP)
    plan = cbind(rep(1:6, 6), rep(7:12, each = 6))
    hybrid = hybridCross(pop, pop, plan, returnHybridPop = TRUE, simParam = SP)
    real = makeCross(pop, plan, simParam = SP)
    expect_equal(unname(gv(hybrid)), unname(gv(real)))
    reciprocal = makeCross(pop, plan[, 2:1], simParam = SP)
    expect_gt(max(abs(gv(real) - gv(reciprocal))), 0.01)
  }
})

test_that("PLOIDY cases where parental origin is unknown", {
  set.seed(5206)
  founders = quickHaplo(8, 1, 20)
  SP = newSP(founders)
  SP$addTrait(10, meanDD = 0.5, meanID = 0.5)
  pop = newPop(founders, simParam = SP)
  # A haploid has the value of the doubled haploid made from it
  haploid = reduceGenome(pop, simParam = SP)
  expect_equal(unname(gv(haploid)), unname(gv(doubleGenome(haploid, simParam = SP))))
  gp = genParam(haploid, simParam = SP, splitImp = TRUE)
  expect_equal(unname(gp$gv), unname(gv(haploid)))
  expect_equal(unname(gp$varI[1]), 0)
  # Parents that give different numbers of haplotypes are refused
  tetraploid = doubleGenome(pop, simParam = SP)
  expect_error(makeCross2(tetraploid, pop, cbind(1, 1), simParam = SP),
               "same ploidy")
  inbred = makeDH(pop, simParam = SP)
  expect_error(hybridCross(doubleGenome(inbred, simParam = SP), inbred,
                           returnHybridPop = TRUE, simParam = SP),
               "same ploidy")
  founders = quickHaplo(4, 1, 10, ploidy = 3L)
  SP = newSP(founders)
  expect_error(SP$addTrait(5, meanID = 0.5), "even ploidy")
  SP$addTrait(5, meanDD = 0.5)
  expect_error(genParam(newPop(founders, simParam = SP), simParam = SP,
                        splitImp = TRUE), "even ploidy")
  expect_error(new("Trait", nLoci = 2L, lociPerChr = 2L, lociLoc = 1:2,
                   addEff = c(1, 1), impEff = 1, intercept = 0, name = "x"),
               "impEff")
})

# 4. Decomposition ----

test_that("PARTITION one locus matches theory", {
  # Every ordered genotype at allele frequency 0.6, with the values of Table
  # C2 in Lopez-Carbonell et al. (2026, doi:10.64898/2026.11.23.767970),
  # whose parental-origin additive fit is the total-dosage AGV plus the
  # imprinting deviation. The default agv() keeps the total-dosage fit.
  mat = rep(c(0, 1, 0, 1), times = c(16, 24, 24, 36))
  pat = rep(c(0, 0, 1, 1), times = c(16, 24, 24, 36))
  founders = newMapPop(list(0), list(matrix(c(rbind(mat, pat)), ncol = 1)))
  SP = newSP(founders)
  SP$manAddTrait(new("Trait", nLoci = 1L, lociPerChr = 1L, lociLoc = 1L,
                     addEff = 1, domEff = 0.75, impEff = 0.5, intercept = 0,
                     name = "x"))
  pop = newPop(founders, simParam = SP)
  take = match(c("0 0", "0 1", "1 0", "1 1"), paste(mat, pat))
  gp = genParam(pop, simParam = SP, splitImp = TRUE)
  expect_equal(unname(gv(pop)[take, 1]), c(-1, 1.25, 0.25, 1))
  expect_equal(unname(gp$agv[take, 1]), c(-1.02, -0.17, -0.17, 0.68))
  expect_identical(agv(pop, simParam = SP), gp$agv)
  expect_identical(gp$agv, gp$bv)
  expect_equal(unname((gp$agv + gp$id)[take, 1]), c(-1.02, 0.33, -0.67, 0.68))
  expect_equal(c(gp$alpha[[1]]), 0.85)
  expect_equal(unname(c(gp$varA, gp$varI, gp$varD)),
               c(2 * 0.24 * 0.85^2, 2 * 0.24 * 0.25, (2 * 0.24 * 0.75)^2))
  expect_equal(unname(gp$genicVarI), 2 * 0.24 * 0.25)
})

test_that("PARTITION imprinting effects of zero change nothing", {
  set.seed(5302)
  founders = quickHaplo(40, 2, 20)
  for (type in impTypes) {
    SP = newSP(founders)
    addImpTrait(SP, type)
    for (pop in impPops(SP, founders)) {
      out = lapply(list(zeroImp(SP$traits[[1]]), dropImp(SP$traits[[1]])),
                   function(trait) {
                     SP1 = newSP(founders)
                     SP1$manAddTrait(trait)
                     pop = resetPop(pop, simParam = SP1)
                     list(genParam(pop, simParam = SP1),
                          genParam(pop, simParam = SP1, splitImp = TRUE))
                   })
      expect_equal(out[[1]], out[[2]])
    }
  }
})

test_that("PARTITION splitting imprinting only divides the dominance part", {
  set.seed(5303)
  for (ploidy in c(2L, 4L)) {
    founders = quickHaplo(40, 2, 20, ploidy = ploidy)
    for (type in impTypes) {
      SP = newSP(founders)
      addImpTrait(SP, type)
      pops = if (ploidy == 2L) {
        impPops(SP, founders)
      } else {
        tmp = newPop(founders, simParam = SP)
        list(randCross(tmp, 60, simParam = SP),
             makeCross2(tmp, tmp, cbind(1:40, 1L), simParam = SP))
      }
      for (pop in pops) {
        a = genParam(pop, simParam = SP)
        b = genParam(pop, simParam = SP, splitImp = TRUE)
        same = setdiff(names(a), c("dd", "varD", "genicVarD", "genicCovD",
                                   "covD_HW", "covD_L", "covD_HWMat",
                                   "covD_LMat", "covAD_L", "covDAA_L"))
        expect_equal(a[same], b[same])
        expect_false(any(c("varI", "id") %in% names(a)))
        expect_equal(a$dd, b$dd + b$id)
        # Components are uncorrelated in the reference population, so their
        # genic variances add up
        expect_equal(a$genicVarD, b$genicVarD + b$genicVarI)
        expect_equal(a$covD_HW, b$covD_HW + b$covI_HW)
        expect_equal(unname(b$gv[, 1]),
                     unname(b$mu + b$agv[, 1] + b$id[, 1] + b$dd[, 1] + b$aa[, 1]))
        expect_equal(unname(b$gv[, 1]),
                     unname(b$gv_mu + b$gv_a[, 1] + b$gv_d[, 1] + b$gv_i[, 1] +
                              b$gv_aa[, 1]))
        expect_equal(unname(colMeans(cbind(b$agv, b$id, b$dd, b$aa))), rep(0, 4))
        expect_equal(unname(b$varG[1]),
                     unname(b$varA[1] + b$varI[1] + b$varD[1] + b$varAA[1] +
                              2 * (b$covAI_L + b$covAD_L + b$covAAA_L +
                                     b$covDI_L + b$covIAA_L + b$covDAA_L)))
        if (!grepl("E", type)) {
          # One locus's genetic values do not depend on the others
          expect_equal(a$mu, a$mu_LE)
        }
      }
    }
  }
})

test_that("PARTITION each locus is a sequence of least squares fits", {
  set.seed(5304)
  founders = quickHaplo(40, 1, 12)
  SP = newSP(founders)
  SP$addTrait(12, meanDD = 0.5, varDD = 0.2, meanID = 0.4, varID = 0.3)
  tr = SP$traits[[1]]
  for (pop in impPops(SP, founders)) {
    M = pullQtlHaplo(pop, haplo = 1, simParam = SP)
    P = pullQtlHaplo(pop, haplo = 2, simParam = SP)
    agv = id = dd = numeric(nInd(pop))
    vI = vD = 0
    for (j in 1:12) {
      g = tr@addEff[j] * (M[, j] + P[, j] - 1) + tr@domEff[j] * (M[, j] != P[, j]) +
        tr@impEff[j] * (P[, j] - M[, j])
      x = M[, j] + P[, j]
      s = P[, j] - M[, j]
      f1 = fitted(lm(g ~ x))
      f2 = fitted(lm(g ~ x + s))
      agv = agv + f1 - mean(g)
      id = id + f2 - f1
      dd = dd + g - f2
      vI = vI + mean((f2 - f1)^2)
      vD = vD + mean((g - f2)^2)
    }
    gp = genParam(pop, simParam = SP, splitImp = TRUE)
    expect_equal(unname(gp$agv[, 1]), unname(agv))
    expect_equal(unname(gp$id[, 1]), unname(id))
    expect_equal(unname(gp$dd[, 1]), unname(dd))
    expect_equal(unname(gp$genicVarI + gp$covI_HW), vI)
    expect_equal(unname(gp$genicVarD + gp$covD_HW), vD)
  }
})

test_that("PARTITION epistasis with imprinting is linear in the effects", {
  # With independent loci the reference population of a pair is the observed
  # one, so every genotype of the pair is made once for each combination of
  # ordered genotypes and the fit is compared with regression
  g1 = rep(c(1, 2, 2, 3, 4), times = 5)
  g2 = rep(c(1, 2, 3, 3, 4), each = 5)
  hapM = c(0, 1, 0, 1)
  hapP = c(0, 0, 1, 1)
  M = cbind(hapM[g1], hapM[g2])
  P = cbind(hapP[g1], hapP[g2])
  H = matrix(0, 50, 2)
  H[seq(1, 49, 2), ] = M
  H[seq(2, 50, 2), ] = P
  founders = newMapPop(list(c(0, 1)), list(H))
  SP = newSP(founders)
  SP$manAddTrait(new("Trait", nLoci = 2L, lociPerChr = 2L, lociLoc = 1:2,
                     addEff = c(1, -0.6), domEff = c(0.5, 0.2),
                     epiEff = matrix(c(1, 2, 0.8), 1), impEff = c(0.4, 0.7),
                     intercept = 0, name = "x"))
  pop = newPop(founders, simParam = SP)
  gp = genParam(pop, simParam = SP, splitImp = TRUE)
  X = M + P
  S = P - M
  Het = (X == 1) * 1
  g = gv(pop)[, 1]
  f1 = fitted(lm(g ~ X))
  f2 = fitted(lm(g ~ X + S))
  f3 = fitted(lm(g ~ X + S + Het))
  expect_equal(unname(gp$agv[, 1]), unname(f1 - mean(g)))
  expect_equal(unname(gp$id[, 1]), unname(f2 - f1))
  expect_equal(unname(gp$dd[, 1]), unname(f3 - f2))
  expect_equal(unname(gp$aa[, 1]), unname(g - f3))
  expect_equal(unname(gp$covAI_L), 0)
  expect_equal(unname(gp$genicVarAA + gp$covAA_HW), unname(gp$varAA[1]))
})

test_that("PARTITION genic covariances between traits", {
  set.seed(5305)
  founders = quickHaplo(40, 2, 20)
  SP = newSP(founders)
  SP$addTrait(10, mean = c(0, 0), var = c(1, 2), meanID = 0.5, varID = 0.2,
              meanDD = 0.4, corID = matrix(c(1, 0.5, 0.5, 1), 2))
  # A sum of two traits covaries with each as the sum of their parts
  t1 = SP$traits[[1]]
  t2 = SP$traits[[2]]
  for (s in c("addEff", "domEff", "impEff")) {
    slot(t1, s) = slot(t1, s) + slot(t2, s)
  }
  SP$manAddTrait(t1)
  # A trait without imprinting at the same loci, and one with epistasis
  SP$manAddTrait(dropImp(SP$traits[[1]]))
  SP$addTrait(10, meanDD = 0.4, relAA = 0.5, meanID = 0.5)
  pop = impPops(SP, founders)$pools
  for (split in c(FALSE, TRUE)) {
    gp = genParam(pop, simParam = SP, splitImp = split)
    for (i in c("A", "D", if (split) "I", "N", "G")) {
      for (n in c(paste0("genicCov", i), paste0("cov", i, "_HWMat"))) {
        m = unname(gp[[n]])
        expect_equal(m[3, ], m[1, ] + m[2, ])
      }
    }
    # A trait's own results do not depend on the others
    SP1 = newSP(founders)
    SP1$manAddTrait(SP$traits[[4]])
    gp1 = genParam(resetPop(pop, simParam = SP1), simParam = SP1, splitImp = split)
    for (n in c("agv", "dd", if (split) "id")) {
      expect_equal(unname(gp[[n]][, 4]), unname(gp1[[n]][, 1]))
    }
    expect_equal(unname(gp$genicVarD[4]), unname(gp1$genicVarD))
  }
})

test_that("PARTITION average effects are zero where dosage is constant", {
  # Whether rounding leaves the variance of dosage above zero depends on the
  # number of individuals, so many are tried
  effects = list(addEff = c(1, 0.7), domEff = c(0.6, 0.3),
                 epiEff = matrix(c(1, 2, 0.8), 1), impEff = c(0, 0))
  set.seed(5307)
  for (n in 5:80) {
    for (ploidy in c(2L, 4L)) {
      # Fixed in diploids, and two copies in every tetraploid
      h1 = if (ploidy == 2L) rep(1, 2 * n) else c(replicate(n, sample(c(1, 1, 0, 0))))
      founders = newMapPop(list(c(0, 1)),
                           list(cbind(h1, rbinom(ploidy * n, 1, 0.5))),
                           ploidy = ploidy)
      SP = newSP(founders)
      for (type in c("AD", "ADI", "ADE", "ADEI")) {
        use = c("addEff", "domEff", if (grepl("E", type)) "epiEff",
                if (grepl("I", type)) "impEff")
        SP$manAddTrait(do.call(new, c("Trait", effects[use],
                                      list(nLoci = 2L, lociPerChr = 2L,
                                           lociLoc = 1:2, intercept = 0,
                                           name = type))))
      }
      gp = genParam(newPop(founders, simParam = SP), simParam = SP)
      expect_equal(max(abs(sapply(gp$alpha, `[`, 1))), 0)
      if (ploidy == 2L) expect_equal(max(abs(sapply(gp$alpha_HW, `[`, 1))), 0)
      # Imprinting effects of zero change nothing
      expect_equal(gp$alpha$AD, gp$alpha$ADI)
      expect_equal(gp$alpha$ADE, gp$alpha$ADEI)
    }
  }
})

test_that("PARTITION accessors and single individuals", {
  set.seed(5306)
  founders = quickHaplo(20, 1, 10)
  SP = newSP(founders)
  SP$addTrait(10, meanDD = 0.5, meanID = 0.5)
  pop = newPop(founders, simParam = SP)
  a = genParam(pop, simParam = SP)
  b = genParam(pop, simParam = SP, splitImp = TRUE)
  expect_equal(varI(pop, simParam = SP), b$varI)
  expect_equal(genicVarI(pop, simParam = SP), b$genicVarI)
  expect_equal(id(pop, simParam = SP), b$id)
  expect_equal(dd(pop, simParam = SP), a$dd)
  expect_equal(dd(pop, simParam = SP, splitImp = TRUE), b$dd)
  expect_equal(varD(pop, simParam = SP, splitImp = TRUE), b$varD)
  expect_equal(genicVarD(pop, simParam = SP, splitImp = TRUE), b$genicVarD)
  one = genParam(pop[1], simParam = SP, splitImp = TRUE)
  expect_equal(unname(c(one$agv, one$id, one$dd)), c(0, 0, 0))
})

test_that("THREADS results do not depend on nThreads", {
  skip_if(getNumThreads() < 2)
  set.seed(5401)
  founders = quickHaplo(150, 2, 100)
  SP = newSP(founders)
  SP$addTrait(50, meanDD = 0.5, meanID = 0.5, varID = 0.2)
  SP$addTrait(50, relAA = 0.5, meanID = 0.5, varID = 0.2)
  pop = newPop(founders, simParam = SP)
  expect_identical(genParam(pop, simParam = SP, nThreads = 1, splitImp = TRUE),
                   genParam(pop, simParam = SP, nThreads = 2, splitImp = TRUE))
  expect_identical(gv(resetPop(pop, simParam = SP, nThreads = 1)),
                   gv(resetPop(pop, simParam = SP, nThreads = 2)))
})

# 5. GxE ----

# GxE effects do not depend on parental origin, so a trait with both has the
# genetic values of the trait without GxE and the GxE values of an additive
# trait.
test_that("GXE imprinting leaves the GxE effects alone", {
  for (ploidy in c(2L, 4L)) {
    for (type in impTypes) {
      founderPop = quickHaplo(nInd = 30, nChr = 2, segSites = 30,
                              ploidy = ploidy)
      SP = newSP(founderPop)
      addImpTrait(SP, type, varGxE = 2, varEnv = 0.5)
      trait = SP$traits[[1]]
      pop = newPop(founderPop, simParam = SP)
      expect_equal(c(gv(pop)), gvFromPopHaps(pop, trait, SP))

      # The GxE effects as the additive effects of a trait of their own
      gxeOnly = new("Trait", nLoci = trait@nLoci,
                    lociPerChr = trait@lociPerChr, lociLoc = trait@lociLoc,
                    addEff = trait@gxeEff, intercept = trait@gxeInt)
      slope = c(AlphaSimR:::.calcGenParam(gxeOnly, founderPop, SP, 1L)$gv)
      expect_equal(c(pop@gxe[[1]]), slope)
      expect_equal(popVar(as.matrix(slope))[1] * trait@envVar, 2)

      # The environment shifts phenotypes by the slope and nothing else
      w = qnorm(0.9, sd = sqrt(trait@envVar))
      pheno = setPheno(pop, varE = 0, p = 0.9, onlyPheno = TRUE, simParam = SP)
      expect_equal(c(pheno), c(gv(pop)) + slope * w)
    }
  }
})

test_that("GXE adding imprinting keeps the other effects", {
  founderPop = quickHaplo(nInd = 30, nChr = 2, segSites = 30)
  add = function(...) {
    set.seed(55)
    SP = newSP(founderPop)
    SP$addTrait(10, meanDD = 0.3, relAA = 0.2, varGxE = 1, ...)
    SP$traits[[1]]
  }
  without = add()
  with = add(meanID = 0.5, varID = 0.2)
  expect_identical(with@lociLoc, without@lociLoc)
  expect_equal(with@gxeEff, without@gxeEff)
  # The others are the same before scaling
  expect_equal(with@addEff / with@addEff[1], without@addEff / without@addEff[1])
  expect_equal(with@domEff / with@addEff[1], without@domEff / without@addEff[1])
})

test_that("GXE progeny, hybrids and rescaling", {
  founderPop = quickHaplo(nInd = 20, nChr = 2, segSites = 30, inbred = TRUE)
  SP = newSP(founderPop)
  addImpTrait(SP, "ADEI", varGxE = 1)
  pop = newPop(founderPop, simParam = SP)
  noGxE = SP$clone()
  trait = SP$traits[[1]]
  trait@gxeEff = trait@gxeInt = trait@envVar = numeric()
  noGxE$switchTrait(1, trait, force = TRUE)
  expect_equal(gca(pop[1:5], pop[6:20], simParam = SP),
               gca(pop[1:5], pop[6:20], simParam = noGxE))
  expect_equal(genParam(pop, simParam = SP)$varA,
               genParam(pop, simParam = noGxE)$varA)

  made = hybridCross(pop[1:10], pop[11:20], simParam = SP)
  hybrid = hybridCross(pop[1:10], pop[11:20], returnHybridPop = TRUE,
                       simParam = SP)
  expect_equal(unname(hybrid@gv), unname(made@gv))
  expect_equal(c(hybrid@gxe[[1]]), c(made@gxe[[1]]))

  SP$rescaleTraits(mean = 4, var = 2, varGxE = 3, varEnv = 0.5)
  pop = newPop(founderPop, simParam = SP)
  expect_equal(unname(meanG(pop)), 4)
  expect_equal(unname(c(varA(pop, simParam = SP))), 2)
  expect_equal(popVar(as.matrix(pop@gxe[[1]]))[1] * 0.5, 3)
})
