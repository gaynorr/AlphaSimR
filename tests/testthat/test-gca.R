context("gca")

# Values are checked against complete factorials, against expectations written
# out over every gamete, and against simulated progeny

newSP = function(founderPop) {
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP
}

# Every way to pair up an even number of haplotypes
rPairings = function(x) {
  if (length(x) == 0) return(list(list()))
  out = list()
  for (i in 2:length(x)) {
    out = c(out, lapply(rPairings(x[-c(1, i)]),
                        function(rest) c(list(x[c(1, i)]), rest)))
  }
  out
}

# Expected genetic values of progeny written out over every gamete each parent
# can make, for a trait with one epistatic pair. r is the probability that the
# two loci recombine in a bivalent.
rGametes = function(H, r) {
  # H has a row for each haplotype and a column for each locus. Returns the
  # gametes' dosages at the two loci and their probabilities.
  P = nrow(H)
  pairings = rPairings(seq_len(P))
  out = NULL
  for (pairing in pairings) {
    g = data.frame(x1 = 0, x2 = 0, p = 1 / length(pairings))
    for (biv in pairing) {
      one = data.frame(y1 = H[biv[c(1, 2, 1, 2)], 1],
                       y2 = H[biv[c(1, 2, 2, 1)], 2],
                       q = c(1 - r, 1 - r, r, r) / 2)
      g = merge(g, one, by = NULL)
      g = data.frame(x1 = g$x1 + g$y1, x2 = g$x2 + g$y2, p = g$p * g$q)
    }
    out = rbind(out, g)
  }
  out
}

rProgenyMean = function(pop, mates, trait, r, SP, role = "female") {
  gametes = function(x) {
    H = pullQtlHaplo(x, simParam = SP)
    lapply(seq_len(nInd(x)), function(i) {
      rGametes(H[(i - 1) * x@ploidy + seq_len(x@ploidy), , drop = FALSE], r)
    })
  }
  P = (pop@ploidy + mates@ploidy) / 2
  mateG = do.call(rbind, gametes(mates))
  mateG$p = mateG$p / nInd(mates)
  eff = function(s, l) if (.hasSlot(trait, s)) slot(trait, s)[l] else 0
  sgn = if (role == "female") 1 else -1
  sapply(gametes(pop), function(g) {
    a = merge(g, setNames(mateG, c("m1", "m2", "pm")), by = NULL)
    xa = 0
    val = trait@intercept
    for (l in 1:2) {
      x = a[[paste0("x", l)]]
      m = a[[paste0("m", l)]]
      xa = (x + m) * 2 / P - 1
      val = val + xa * eff("addEff", l) +
        (x + m) * (P - x - m) * (2 / P)^2 * eff("domEff", l) +
        sgn * (m - x) * 2 / P * eff("impEff", l)
      if (l == 1) xa1 = xa
    }
    if (.hasSlot(trait, "epiEff")) val = val + xa1 * xa * trait@epiEff[1, 3]
    sum(val * a$p * a$pm)
  })
}

test_that("GCA a factorial of inbreds gives the same values", {
  set.seed(5501)
  # Linked loci, and two pools that differ in allele frequency
  founders = runMacs(60, 2, 100, inbred = TRUE)
  for (storage in c("dense", "founder")) {
    SP = SimParam$new(founders, genoStorage = storage)
    SP$nThreads = 1L
    SP$addTraitADEI(20, meanDD = 0.5, varDD = 0.2, meanID = 0.4, varID = 0.3,
                    relAA = 0.5)
    SP$addTraitADI(20, meanDD = 0.5, varDD = 0.2, meanID = 0.4)
    SP$addTraitAE(20, mean = 5, relAA = 0.5)
    SP$addTraitA(20)
    pop = newPop(founders, simParam = SP)
    geno = rowSums(pullSegSiteGeno(pop, simParam = SP))
    f = pop[order(geno)[1:20]]
    m = pop[order(-geno)[1:25]]
    F1 = makeCross2(f, m, as.matrix(expand.grid(1:20, 1:25)), simParam = SP)
    gcaF = gca(f, mates = m, role = "female", simParam = SP)
    gcaM = gca(m, mates = f, role = "male", simParam = SP)
    meanF = gca(f, mates = m, role = "female", center = FALSE, simParam = SP)
    meanM = gca(m, mates = f, role = "male", center = FALSE, simParam = SP)
    for (t in 1:4) {
      Y = matrix(gv(F1)[, t], 20, 25)
      expect_equal(unname(meanF[, t]), rowMeans(Y))
      expect_equal(unname(meanM[, t]), colMeans(Y))
      expect_equal(unname(gcaF[, t]), rowMeans(Y) - mean(Y))
      expect_equal(unname(gcaM[, t]), colMeans(Y) - mean(Y))
    }
    # The expected mean of the next generation
    expect_equal(colMeans(meanF), meanG(F1))
    expect_equal(colnames(gcaF), SP$traitNames)
  }
})

test_that("GCA recombination fractions match the crossover model", {
  d = c(0, 0.01, 0.1, 0.5, 2)
  haldane = (1 - exp(-2 * d)) / 2
  expect_equal(AlphaSimR:::recombFrac(d, v = 1, p = 0), haldane)
  expect_equal(AlphaSimR:::recombFrac(d, v = 1, p = 0.4), haldane)
  expect_equal(AlphaSimR:::recombFrac(d, v = 2.6, p = 1), haldane)
  expect_equal(AlphaSimR:::recombFrac(d, v = 2.6, p = 0), tanh(2 * d) / 2,
               tolerance = 0.005)
  expect_equal(AlphaSimR:::recombFrac(50, v = 2.6, p = 0), 0.5)

  # Recombinants counted among gametes
  skip_on_cran()
  set.seed(5502)
  pos = c(0.1, 0.15, 0.35, 0.9)
  founders = newMapPop(list(pos), list(rbind(rep(0, 4), rep(1, 4))))
  SP = newSP(founders)
  pop = newPop(founders, simParam = SP)
  for (vp in list(c(2.6, 0), c(8, 0.2), c(0.5, 0))) {
    SP$v = vp[1]
    SP$p = vp[2]
    H = pullSegSiteGeno(makeDH(pop, nDH = 40000, simParam = SP), simParam = SP) / 2
    seen = colMeans(H[, -1] != H[, 1])
    expect_lt(max(abs(seen - AlphaSimR:::recombFrac(pos[-1] - pos[1], vp[1], vp[2]))),
              5 * 0.5 / sqrt(40000))
  }
})

test_that("GCA values are exact expectations over gametes", {
  set.seed(5503)
  trait = new("TraitADEI", nLoci = 2L, lociPerChr = 2L, lociLoc = 1:2,
              addEff = c(1, -0.6), domEff = c(0.5, 0.2),
              epiEff = matrix(c(2, 1, 0.8), 1), impEff = c(0.4, 0.7),
              intercept = 3, name = "x")
  for (ploidy in c(2L, 4L)) {
    # Linked loci, whose phase differs between individuals
    founders = quickHaplo(30, 1, 2, genLen = 0.15, ploidy = ploidy)
    SP = newSP(founders)
    SP$manAddTrait(trait)
    pop = newPop(founders, simParam = SP)
    cand = pop[1:20]
    mates = pop[21:30]
    d = diff(SP$genMap[[1]])
    r = AlphaSimR:::recombFrac(unname(d), SP$v, SP$p)
    for (role in c("female", "male")) {
      expect_equal(unname(gca(cand, mates, role, center = FALSE, simParam = SP)[, 1]),
                   rProgenyMean(cand, mates, trait, r, SP, role))
    }
  }
  # Crossovers from the non-interfering pathway, and stronger interference
  SP$v = 8
  SP$p = 0.3
  r2 = AlphaSimR:::recombFrac(unname(d), 8, 0.3)
  expect_gt(abs(r2 - AlphaSimR:::recombFrac(unname(d), 8, 0)), 0.001)
  expect_equal(unname(gca(cand, mates, "female", center = FALSE, simParam = SP)[, 1]),
               rProgenyMean(cand, mates, trait, r2, SP))

  # Hexaploids, with the loci on different chromosomes
  hexa = quickHaplo(12, 2, 1, ploidy = 6L)
  SP = newSP(hexa)
  apart = trait
  apart@lociPerChr = c(1L, 1L)
  apart@lociLoc = c(1L, 1L)
  SP$manAddTrait(apart)
  pop = newPop(hexa, simParam = SP)
  expect_equal(unname(gca(pop[1:8], pop[9:12], "female", center = FALSE, simParam = SP)[, 1]),
               rProgenyMean(pop[1:8], pop[9:12], apart, 0.5, SP))

  # Parents of different ploidy levels, for a trait without imprinting
  SP2 = newSP(founders)
  trait = as(trait, "TraitADE")
  SP2$manAddTrait(trait)
  tetra = newPop(founders, simParam = SP2)
  dip = reduceGenome(tetra, simParam = SP2)
  expect_equal(unname(gca(tetra, dip, "female", center = FALSE, simParam = SP2)[, 1]),
               rProgenyMean(tetra, dip, trait, r, SP2))
  expect_equal(unname(gca(dip, tetra, "male", center = FALSE, simParam = SP2)[, 1]),
               rProgenyMean(dip, tetra, trait, r, SP2, "male"))
})

test_that("GCA matches simulated progeny of heterozygous parents", {
  skip_on_cran()
  set.seed(5504)
  for (ploidy in c(2L, 4L)) {
    founders = quickHaplo(6, 2, 20, ploidy = ploidy)
    SP = newSP(founders)
    SP$setRecombRatio(4) # Different maps for the two parents
    SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, relAA = 2)
    # Pairs of neighboring loci, so that linkage matters
    tr = SP$traits[[1]]
    tr@epiEff[, 1:2] = matrix(1:40, ncol = 2, byrow = TRUE)
    SP$switchTrait(1, tr)
    pop = newPop(founders, simParam = SP)
    prog = makeCross2(pop, pop, as.matrix(expand.grid(1:6, 1:6)),
                      nProgeny = 2000, simParam = SP)
    Y = matrix(rowMeans(matrix(gv(prog)[, 1], 36, byrow = TRUE)), 6)
    tol = 5 * sd(gv(prog)) / sqrt(12000)
    expect_lt(max(abs(gca(pop, role = "female", center = FALSE, simParam = SP)[, 1] -
                        rowMeans(Y))), tol)
    expect_lt(max(abs(gca(pop, role = "male", center = FALSE, simParam = SP)[, 1] -
                        colMeans(Y))), tol)
  }
})

test_that("GCA is half the breeding value", {
  # One locus at exact Hardy-Weinberg frequencies
  mat = rep(c(0, 1, 0, 1), times = c(16, 24, 24, 36))
  pat = rep(c(0, 0, 1, 1), times = c(16, 24, 24, 36))
  founders = newMapPop(list(0), list(matrix(c(rbind(mat, pat)), ncol = 1)))
  SP = newSP(founders)
  SP$addTraitAD(1, meanDD = 0.5)
  pop = newPop(founders, simParam = SP)
  expect_equal(2 * gca(pop, role = "female", simParam = SP), bv(pop, simParam = SP))
  # The between generation slopes of Figure 3 and Table C2 in
  # Lopez-Carbonell et al. for candidates with an allele frequency of 0.6 and
  # mates with 0.6, and equation 9 for mates with 0.9
  SP = newSP(founders)
  SP$manAddTrait(new("TraitADI", nLoci = 1L, lociPerChr = 1L, lociLoc = 1L,
                     addEff = 1, domEff = 0.75, impEff = 0.5, intercept = 0,
                     name = "x"))
  pop = newPop(founders, simParam = SP)
  x = mat + pat
  mates = pop[c(which(x == 2)[1:8], which(x == 1)[1:2])]
  expect_equal(unname(2 * gca(pop, role = "female", simParam = SP)[, 1]),
               (x - 1.2) * 0.35)
  expect_equal(unname(2 * gca(pop, role = "male", simParam = SP)[, 1]),
               (x - 1.2) * 1.35)
  expect_equal(unname(2 * gca(pop, mates, "female", simParam = SP)[, 1]),
               (x - 1.2) * -0.1)

  # Averaged over the two roles, imprinting cancels, and with equally frequent
  # heterozygotes the breeding values are twice the average
  female = gca(pop, role = "female", simParam = SP)
  male = gca(pop, role = "male", simParam = SP)
  average = gca(pop, role = "average", simParam = SP)
  expect_false(isTRUE(all.equal(female, male)))
  expect_equal(2 * average, female + male)
  expect_equal(2 * average, bv(pop, simParam = SP))
  expect_equal(gca(pop, mates, "average", center = FALSE, simParam = SP),
               (gca(pop, mates, "female", center = FALSE, simParam = SP) +
                  gca(pop, mates, "male", center = FALSE, simParam = SP)) / 2)
})

test_that("GCA AVERAGE over roles is that of the trait without imprinting", {
  # Imprinting adds the same amount to a mother's progeny as it takes from a
  # father's, at any ploidy, and does not interact with epistasis
  set.seed(5506)
  for (ploidy in c(2L, 4L)) {
    founders = quickHaplo(30, 2, 20, ploidy = ploidy)
    SP = newSP(founders)
    SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, varID = 0.5, relAA = 0.5)
    noImp = SP$traits[[1]]
    noImp@impEff = rep(0, noImp@nLoci)
    SP$manAddTrait(noImp)
    pop = newPop(founders, simParam = SP)
    pop = randCross(pop, 60, simParam = SP)
    mates = pop[1:20]
    average = gca(pop, mates, "average", center = FALSE, simParam = SP)
    female = gca(pop, mates, "female", center = FALSE, simParam = SP)
    expect_false(isTRUE(all.equal(female[, 1], female[, 2])))
    expect_equal(average[, 1], average[, 2])
    expect_equal(average[, 2], female[, 2])
  }
})

test_that("GCA roles by sex, threads and refused input", {
  set.seed(5505)
  founders = quickHaplo(80, 1, 20)
  SP = newSP(founders)
  SP$setSexes("yes_sys")
  SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, relAA = 0.5)
  pop = newPop(founders, simParam = SP)
  isF = pop@sex == "F"
  out = gca(pop, role = "sex", simParam = SP)
  expect_equal(out[isF, ], gca(pop[isF], pop[!isF], "female", simParam = SP)[, 1])
  expect_equal(out[!isF, ], gca(pop[!isF], pop[isF], "male", simParam = SP)[, 1])
  expect_equal(gca(pop[isF], pop, "sex", simParam = SP)[, 1], out[isF, ])
  # Both parents expect the same mean of the next generation
  means = gca(pop, role = "sex", center = FALSE, simParam = SP)[, 1]
  expect_equal(mean(means[isF]), mean(means[!isF]))
  if (getNumThreads() > 1) {
    expect_identical(gca(pop, simParam = SP, nThreads = 1),
                     gca(pop, simParam = SP, nThreads = 2))
  }

  expect_error(gca(pop[isF], role = "sex", simParam = SP), "opposite sex")
  expect_error(gca(pop, pop[0], simParam = SP))
  expect_error(gca(pop, doubleGenome(pop, simParam = SP), "female", simParam = SP),
               "ploidy")
  expect_error(gca(reduceGenome(pop, simParam = SP), role = "female", simParam = SP),
               "odd ploidy")
  pop@sex[1] = "H"
  expect_error(gca(pop, role = "sex", simParam = SP), "mix")

  # A trait with effects estimated separately for each parent
  SP = newSP(quickHaplo(5, 1, 2))
  SP$manAddTrait(new("TraitA2", nLoci = 2L, lociPerChr = 2L, lociLoc = 1:2,
                     addEff = c(1, 1), addEffMale = c(1, 2), intercept = 0,
                     name = "x"))
  expect_error(gca(newPop(SP$founderPop, simParam = SP), simParam = SP),
               "separate effects")

  # Quadrivalents change the values of traits with dominance or epistasis,
  # but not of additive traits, and diploids form none
  founders = quickHaplo(10, 1, 10, ploidy = 4L)
  SP = newSP(founders)
  SP$addTraitADEI(10, meanDD = 0.5, meanID = 0.5, relAA = 0.5)
  SP$addTraitAI(10, meanID = 0.5)
  pop = newPop(founders, simParam = SP)
  bivalent = gca(pop, simParam = SP)
  SP$quadProb = 0.5
  quad = gca(pop, simParam = SP)
  expect_gt(max(abs(quad[, 1] - bivalent[, 1])), 1e-3)
  expect_identical(quad[, 2], bivalent[, 2])
  founders = quickHaplo(10, 1, 10)
  SP = newSP(founders)
  SP$addTraitADEI(10, meanDD = 0.5, meanID = 0.5, relAA = 0.5)
  pop = newPop(founders, simParam = SP)
  bivalent = gca(pop, simParam = SP)
  SP$quadProb = 1
  expect_identical(gca(pop, simParam = SP), bivalent)
})

test_that("GCA DEFAULT role is each candidate's sex, or both for hermaphrodites", {
  set.seed(5509)
  founders = quickHaplo(20, 1, 20)
  SP = newSP(founders)
  SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, relAA = 0.5)
  pop = newPop(founders, simParam = SP)
  expect_true(all(pop@sex == "H"))
  expect_equal(gca(pop, simParam = SP), gca(pop, role = "average", simParam = SP))
  expect_equal(gca(pop, pop[1:5], center = FALSE, simParam = SP),
               gca(pop, pop[1:5], "average", center = FALSE, simParam = SP))
  SP = newSP(founders)
  SP$setSexes("yes_sys")
  SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, relAA = 0.5)
  pop = newPop(founders, simParam = SP)
  expect_equal(gca(pop, simParam = SP), gca(pop, role = "sex", simParam = SP))
})

test_that("GCA SELFING can be left out", {
  set.seed(5508)
  for (ploidy in c(2L, 4L)) {
    founders = quickHaplo(12, 2, 20, ploidy = ploidy)
    SP = newSP(founders)
    SP$setRecombRatio(2) # Different maps for the two parents
    SP$addTraitADEI(20, meanDD = 0.5, meanID = 0.5, relAA = 1)
    pop = newPop(founders, simParam = SP)
    n = nInd(pop)
    # Every cross, with mothers in rows and selfs on the diagonal
    Y = matrix(sca(pop, pop, center = FALSE, simParam = SP)[, 1], n, byrow = TRUE)
    off = Y
    diag(off) = NA
    offF = rowMeans(off, na.rm = TRUE)
    offM = colMeans(off, na.rm = TRUE)
    allF = rowMeans(Y)
    allM = colMeans(Y)
    for (role in c("female", "male", "average")) {
      withSelf = switch(role, female = allF, male = allM, average = (allF + allM) / 2)
      noSelf = switch(role, female = offF, male = offM, average = (offF + offM) / 2)
      expect_equal(unname(gca(pop, role = role, center = FALSE,
                              simParam = SP)[, 1]), withSelf)
      expect_equal(unname(gca(pop, role = role, center = FALSE, selfing = FALSE,
                              simParam = SP)[, 1]), noSelf)
      # Centered on the mean of the crosses that are made
      expect_equal(unname(gca(pop, role = role, selfing = FALSE,
                              simParam = SP)[, 1]), noSelf - mean(off, na.rm = TRUE))
    }
    # Only candidates that are also mates lose a cross
    sub = Y[1:6, 4:12]
    sub[cbind(4:6, 1:3)] = NA
    expect_equal(unname(gca(pop[1:6], pop[4:12], "female", center = FALSE,
                            selfing = FALSE, simParam = SP)[, 1]),
                 rowMeans(sub, na.rm = TRUE))
    expect_equal(gca(pop[1:3], pop[4:12], "female", selfing = FALSE, simParam = SP),
                 gca(pop[1:3], pop[4:12], "female", simParam = SP))
  }
  expect_error(gca(pop[1], pop[1], "female", selfing = FALSE, simParam = SP),
               "no mates")
  expect_error(gca(pop, selfing = NA, simParam = SP), "selfing")
})

test_that("GCA matches simulated progeny with quadrivalents", {
  skip_on_cran()
  set.seed(5506)
  for (ploidy in c(4L, 6L)) {
    founders = quickHaplo(12, 2, 40, ploidy = ploidy)
    SP = newSP(founders)
    SP$setRecombRatio(2) # Different maps for the two parents
    SP$quadProb = if (ploidy == 4L) 1 else 0.5
    SP$addTraitADE(40, meanDD = 1, varDD = 0.2, relAA = 1)
    # Pairs of neighboring loci, whose joint inheritance quadrivalents change
    tr = SP$traits[[1]]
    tr@epiEff[, 1:2] = matrix(1:80, ncol = 2, byrow = TRUE)
    SP$switchTrait(1, tr)
    pop = newPop(founders, simParam = SP)
    cand = pop[1:6]
    mates = pop[7:12]
    prog = makeCross2(cand, mates, as.matrix(expand.grid(1:6, 1:6)),
                      nProgeny = 1000, simParam = SP)
    Y = matrix(rowMeans(matrix(gv(prog)[, 1], 36, byrow = TRUE)), 6)
    s = sd(gv(prog))
    expect_lt(max(abs(gca(cand, mates, "female", center = FALSE, simParam = SP)[, 1] -
                        rowMeans(Y))), 5 * s / sqrt(6000))
    expect_lt(max(abs(gca(mates, cand, "male", center = FALSE,
                          simParam = SP)[, 1] - colMeans(Y))),
              5 * s / sqrt(6000))
    # Taking every meiosis to be bivalents leaves out double reduction, which
    # lowers the mean with positive dominance
    SP$quadProb = 0
    expect_gt(mean(gca(cand, mates, "female", center = FALSE, simParam = SP)[, 1]),
              mean(Y) + 5 * s / sqrt(36000))
  }
})

test_that("QUADRIVALENT gametes match the calculated linkage", {
  skip_on_cran()
  set.seed(5507)
  founders = quickHaplo(1, 1, 12, genLen = 1.5, ploidy = 4L)
  founders@centromere = 0.45
  SP = newSP(founders)
  SP$quadProb = 1
  SP$setTrackRec(TRUE)
  pop = newPop(founders, simParam = SP)
  pos = as.vector(SP$genMap[[1]])
  # Loci at the ends, near the centromere and between, alone and in pairs
  s1 = c(1, 4, 7, 12, 2, 3, 9)
  s2 = c(1, 4, 7, 12, 10, 8, 11)
  n = 20000
  for (vp in list(c(2.6, 0), c(1, 0.4))) {
    SP$v = vp[1]
    SP$p = vp[2]
    # The founder haplotype of each of a gamete's two copies
    H = pullIbdHaplo(reduceGenome(pop, nProgeny = n, simParam = SP),
                     simParam = SP)
    A = H[c(TRUE, FALSE), ]
    B = H[c(FALSE, TRUE), ]
    # Ordered pairs of copies, one read at each locus, from the same homolog
    same = sapply(seq_along(s1), function(k) {
      (A[, s1[k]] == A[, s2[k]]) + (B[, s1[k]] == B[, s2[k]]) +
        (A[, s1[k]] == B[, s2[k]]) + (B[, s1[k]] == A[, s2[k]])
    })
    expected = AlphaSimR:::quadSameHomolog(pos[s1], pos[s2], 1.5, 0.45,
                                           vp[1], vp[2])
    z = (colMeans(same) - expected) / (apply(same, 2, sd) / sqrt(n))
    expect_lt(max(abs(z)), 4)
    # Bivalents alone would give 2 at a single locus
    expect_gt(min(expected[1:4]), 2.01)
  }
})

test_that("QUADRIVALENT expectations meet exact values and refuse bad input", {
  QS = AlphaSimR:::quadSameHomolog
  QG = AlphaSimR:::quadGameteTerms
  L = 1.4
  cc = 0.5
  t = c(0, 0.1, 0.3, 0.5, 0.77, 1.2, 1.4)
  # Without interference double reduction has a closed form
  D = abs(t - cc)
  E = exp(-3 * D)
  alpha = ((L - D) * (1 - E) / 9 +
             ((4 / 3) * D - (2 / 9) * (1 - E) - (2 / 3) * D * E) / 9) / L
  expect_lt(max(abs((QS(t, t, L, cc, 1, 0) - 2) / 2 - alpha)), 2e-4)
  # Without interference, crossovers of the second pathway are no different
  expect_lt(max(abs(QS(t, rev(t), L, cc, 1, 0.5) -
                      QS(t, rev(t), L, cc, 1, 0))), 1e-4)
  # Meiosis switches to one pathway with p this close to one
  expect_identical(QS(t, rev(t), L, cc, 3, 1 - 1e-7),
                   QS(t, rev(t), L, cc, 1, 0))
  expect_identical(QS(t, rev(t), L, cc, 2.6, 0.1),
                   QS(rev(t), t, L, cc, 2.6, 0.1))
  # No double reduction at the centromere
  expect_equal(c(QS(cc, cc, L, cc, 2.6, 0.1)), 2)

  # Interpolated double reduction equals the direct value at a node, the
  # centromere and 0.3 here, and does not depend on the other loci
  out = QG(c(1L, 1L, 2L), c(0.3, cc, 0.2), c(1L, 2L), c(0.1, 0.3), c(1.2, 0.5),
           c(L, 0.9), c(cc, 0.45), 2.6, 0.1)
  expect_equal(c(out$alpha[1:2]),
               (c(QS(c(0.3, cc), c(0.3, cc), L, cc, 2.6, 0.1)) - 2) / 2)
  expect_equal(c(out$Q), c(QS(0.1, 1.2, L, cc, 2.6, 0.1),
                           QS(0.3, 0.5, 0.9, 0.45, 2.6, 0.1)))
  alone = QG(1L, 0.3, integer(), numeric(), numeric(), c(L, 0.9), c(cc, 0.45),
             2.6, 0.1)
  expect_identical(c(alone$alpha), c(out$alpha[1]))

  expect_error(QG(0L, 0.3, integer(), numeric(), numeric(), L, cc, 2.6, 0),
               "chromosome")
  expect_error(QG(1L, 1.5, integer(), numeric(), numeric(), L, cc, 2.6, 0),
               "positions")
  expect_error(QS(0.1, 0.2, L, 1.5, 2.6, 0), "centromere")
  expect_error(QS(0.1, 0.2, L, cc, 0, 0), "v must")
})

test_that("SCA a factorial of inbreds gives the same values", {
  set.seed(5601)
  founders = runMacs(30, 2, 100, inbred = TRUE)
  SP = newSP(founders)
  SP$addTraitADEI(20, meanDD = 0.5, varDD = 0.2, meanID = 0.4, relAA = 0.5)
  SP$addTraitA(20)
  pop = newPop(founders, simParam = SP)
  f = pop[1:8]
  m = pop[9:30]
  hybrids = hybridCross(f, m, simParam = SP)
  means = sca(f, m, center = FALSE, simParam = SP)
  expect_equal(unname(means), unname(gv(hybrids)))
  expect_equal(rownames(means), paste(hybrids@mother, hybrids@father, sep = "_"))
  out = sca(f, m, simParam = SP)
  Y = matrix(gv(hybrids)[, 1], 22)
  expect_equal(unname(out[, 1]), c(Y - outer(rowMeans(Y), colMeans(Y), "+") + mean(Y)))
  # An additive trait has no SCA
  expect_equal(unname(out[, 2]), rep(0, 176))
  # calcGCA's SCA is the mean of each cross
  est = calcGCA(hybrids, use = "gv")
  expect_equal(unname(means[, 1]), est$SCA$Trait1[match(rownames(means), est$SCA$id)])
  # Chosen crosses, by position or ID, in any order
  plan = cbind(c(3, 1, 3), c(5, 22, 1))
  expect_equal(sca(f, m, plan, simParam = SP),
               out[match(paste(f@id[plan[, 1]], m@id[plan[, 2]], sep = "_"),
                         rownames(out)), , drop = FALSE])
  expect_equal(sca(f, m, cbind(f@id[plan[, 1]], m@id[plan[, 2]]), simParam = SP),
               sca(f, m, plan, simParam = SP))
  # Expected values of chosen crosses alone are those of the factorial
  expect_equal(sca(f, m, plan, center = FALSE, simParam = SP),
               means[match(paste(f@id[plan[, 1]], m@id[plan[, 2]], sep = "_"),
                           rownames(means)), , drop = FALSE])
  if (getNumThreads() > 1) {
    expect_identical(sca(f, m, center = FALSE, simParam = SP, nThreads = 1),
                     sca(f, m, center = FALSE, simParam = SP, nThreads = 2))
  }
  expect_error(sca(f, m, cbind(9, 1), simParam = SP), "crossPlan")
  expect_error(sca(f, m, "diallel", simParam = SP), "crossPlan")
})

test_that("SCA adds up with GCA to the expected cross means", {
  set.seed(5602)
  founders = quickHaplo(20, 2, 30, ploidy = 4L)
  SP = newSP(founders)
  SP$setRecombRatio(3)
  SP$addTraitADEI(30, meanDD = 0.8, varDD = 0.3, meanID = 0.5, relAA = 1)
  pop = newPop(founders, simParam = SP)
  f = pop[1:7]
  m = pop[8:20]
  means = matrix(sca(f, m, center = FALSE, simParam = SP)[, 1], 13)
  out = matrix(sca(f, m, simParam = SP)[, 1], 13)
  gcaF = gca(f, m, "female", simParam = SP)[, 1]
  gcaM = gca(m, f, "male", simParam = SP)[, 1]
  expect_equal(means, mean(means) + outer(gcaM, gcaF, "+") + out)
  expect_equal(rowMeans(out), rep(0, 13))
  expect_equal(colMeans(out), rep(0, 7))
  # And with quadrivalents, which change the cross means
  bivalent = means
  SP$quadProb = 0.5
  means = matrix(sca(f, m, center = FALSE, simParam = SP)[, 1], 13)
  out = matrix(sca(f, m, simParam = SP)[, 1], 13)
  gcaF = gca(f, m, "female", simParam = SP)[, 1]
  gcaM = gca(m, f, "male", simParam = SP)[, 1]
  expect_equal(means, mean(means) + outer(gcaM, gcaF, "+") + out)
  expect_gt(max(abs(means - bivalent)), 1e-3)
  SP$quadProb = 0
  # A population crossed with itself includes selfs
  self = sca(pop[1:4], pop[1:4], cbind(1:4, 1:4), center = FALSE, simParam = SP)
  expect_equal(unname(self[, 1]),
               unname(sapply(1:4, function(i) {
                 gca(pop[i], pop[i], "female", center = FALSE, simParam = SP)[, 1]
               })))
})

test_that("SCA matches simulated progeny of heterozygous parents", {
  skip_on_cran()
  set.seed(5603)
  founders = runMacs(10, 2, 200)
  SP = newSP(founders)
  SP$setRecombRatio(4)
  SP$addTraitADEI(40, meanDD = 1, varDD = 0.3, meanID = 0.5, relAA = 2)
  tr = SP$traits[[1]]
  tr@epiEff[, 1:2] = matrix(1:80, ncol = 2, byrow = TRUE)
  SP$switchTrait(1, tr)
  pop = randCross(newPop(founders, simParam = SP), 10, simParam = SP)
  f = pop[1:5]
  m = pop[6:10]
  n = 3000
  prog = makeCross2(f, m, cbind(rep(1:5, each = 5), rep(1:5, 5)),
                    nProgeny = n, simParam = SP)
  g = matrix(gv(prog)[, 1], n)
  expected = sca(f, m, center = FALSE, simParam = SP)[, 1]
  z = (colMeans(g) - expected) / (apply(g, 2, sd) / sqrt(n))
  expect_lt(max(abs(z)), 4)
  # The SCAs themselves are not small here
  expect_gt(sd(sca(f, m, simParam = SP)[, 1]), 5 * max(apply(g, 2, sd) / sqrt(n)))
})
