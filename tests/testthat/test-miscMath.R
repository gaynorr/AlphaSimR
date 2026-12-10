context("miscMath")

# selInt, smithHazel, selIndex and usefulness are small pieces of arithmetic
# with answers that can be worked out independently. None of them had a test.
# They are the cheapest things in the package to check and among the easiest
# to get subtly wrong, because a transposed matrix or a misplaced inverse
# still returns a plausible looking number.

test_that("selInt matches the standard normal selection intensity", {
  # i = phi(z) / p where z is the truncation point leaving proportion p
  for(p in c(0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.9)){
    z = qnorm(1 - p)
    expect_equal(selInt(p), dnorm(z) / p, tolerance=1e-10,
                 info=paste("p =", p))
  }

  # Values from Falconer and Mackay's table of selection intensities
  expect_equal(selInt(0.01), 2.665, tolerance=1e-3)
  expect_equal(selInt(0.05), 2.063, tolerance=1e-3)
  expect_equal(selInt(0.10), 1.755, tolerance=1e-3)
  expect_equal(selInt(0.20), 1.400, tolerance=1e-3)
  expect_equal(selInt(0.50), 0.798, tolerance=1e-3)

  # Selecting everyone gives the mean of the distribution, which is zero
  expect_equal(selInt(1), 0, tolerance=1e-10)

  # Intensity rises as the selected proportion falls
  p = c(0.5, 0.2, 0.1, 0.05, 0.01)
  expect_true(all(diff(selInt(p)) > 0))

  # Vectorized, because it is built from vectorized pieces
  expect_equal(selInt(p), sapply(p, selInt), tolerance=1e-12)
})

test_that("smithHazel solves the index equations", {
  G = 1.5*diag(2) - 0.5
  E = diag(2)
  P = G + E
  wt = c(1, 1)

  b = smithHazel(wt, G, P)

  # The defining property: P b = G w
  expect_equal(c(P %*% b), c(G %*% wt), tolerance=1e-10)

  # Shape of the answer
  expect_true(is.matrix(b))
  expect_equal(nrow(b), 2L)
  expect_equal(ncol(b), 1L)

  # Two uncorrelated traits of equal heritability get equal weight when the
  # economic weights are equal, and weight in proportion when they are not
  G0 = diag(2)
  P0 = 2*diag(2)
  expect_equal(c(smithHazel(c(1,1), G0, P0)), c(0.5, 0.5), tolerance=1e-10)
  expect_equal(c(smithHazel(c(2,1), G0, P0)), c(1.0, 0.5), tolerance=1e-10)

  # A trait with no genetic variance gets no weight
  Gz = diag(c(1, 0))
  Pz = diag(c(2, 2))
  expect_equal(c(smithHazel(c(1,1), Gz, Pz))[2], 0, tolerance=1e-10)

  # Scaling the economic weights scales the index weights
  expect_equal(c(smithHazel(2*wt, G, P)), 2*c(smithHazel(wt, G, P)),
               tolerance=1e-10)

  # With one trait it reduces to the ratio of genetic to phenotypic variance,
  # which is the heritability
  expect_equal(c(smithHazel(1, matrix(0.5), matrix(2))), 0.25,
               tolerance=1e-10)
})

test_that("selIndex forms the weighted sum of trait values", {
  Y = matrix(c(1, 2, 3,
               4, 5, 6), nrow=3)
  b = c(2, 10)

  expect_equal(c(selIndex(Y, b)), c(1*2 + 4*10, 2*2 + 5*10, 3*2 + 6*10))
  expect_equal(nrow(selIndex(Y, b)), 3L)
  expect_equal(ncol(selIndex(Y, b)), 1L)

  # Scaling centers and standardizes each column first, so the result has
  # mean zero
  scaled = selIndex(Y, b, scale=TRUE)
  expect_equal(mean(scaled), 0, tolerance=1e-10)
  expect_equal(c(scaled), c(scale(Y) %*% b), tolerance=1e-10)

  # Weighting only the first trait ignores the second entirely
  expect_equal(c(selIndex(Y, c(1, 0))), Y[,1])
})

test_that("selIndex and smithHazel work together as a selection criterion", {
  set.seed(9301)
  founderPop = quickHaplo(nInd=40, nChr=2, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  G = 1.5*diag(2) - 0.5
  SP$addTraitA(10, mean=c(0,0), var=c(1,1), corA=G)
  SP$setVarE(h2=c(0.5,0.5))
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  b = smithHazel(c(1,1), varG(pop), varP(pop))
  expect_true(all(is.finite(c(b))))

  selected = selectInd(pop, nInd=10, trait=selIndex, simParam=SP, b=b)
  expect_equal(nInd(selected), 10L)
  expect_true(all(selected@id %in% pop@id))

  # The selected individuals are the ten with the highest index values
  index = c(selIndex(pheno(pop), b))
  best = pop@id[order(index, decreasing=TRUE)[1:10]]
  expect_true(setequal(selected@id, best))
})

test_that("usefulness is the mean of the selected tail", {
  set.seed(9401)
  founderPop = quickHaplo(nInd=50, nChr=1, segSites=20)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10)
  SP$setVarE(h2=0.5)
  pop = setPheno(newPop(founderPop, simParam=SP), simParam=SP)

  g = c(gv(pop))

  # Worked out by hand: sort, keep the top ceiling(p*n), average
  for(p in c(0.1, 0.25, 0.5)){
    n = ceiling(p * length(g))
    byHand = mean(sort(g, decreasing=TRUE)[1:n])
    expect_equal(usefulness(pop, use="gv", p=p, simParam=SP), byHand,
                 tolerance=1e-10, info=paste("p =", p))
  }

  # Selecting downward takes the other tail
  n = ceiling(0.1 * length(g))
  expect_equal(usefulness(pop, use="gv", p=0.1, selectTop=FALSE, simParam=SP),
               mean(sort(g, decreasing=FALSE)[1:n]), tolerance=1e-10)

  # Taking everyone gives the population mean
  expect_equal(usefulness(pop, use="gv", p=1, simParam=SP), mean(g),
               tolerance=1e-10)

  # A smaller selected proportion cannot do worse than a larger one
  expect_gte(usefulness(pop, use="gv", p=0.1, simParam=SP),
             usefulness(pop, use="gv", p=0.5, simParam=SP))

  # It reads genetic values by default
  expect_equal(usefulness(pop, p=0.5, simParam=SP),
               usefulness(pop, use="gv", p=0.5, simParam=SP))
  expect_false(isTRUE(all.equal(
    usefulness(pop, use="gv", p=0.5, simParam=SP),
    usefulness(pop, use="pheno", p=0.5, simParam=SP))))
})

test_that("attrition removes individuals at about the rate asked for", {
  set.seed(9501)
  founderPop = quickHaplo(nInd=500, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(5)
  pop = newPop(founderPop, simParam=SP)

  # Nothing lost and everything lost are exact
  expect_equal(nInd(attrition(pop, p=0)), nInd(pop))
  expect_equal(nInd(attrition(pop, p=1)), 0L)

  # Survivors are a subset of the original, in the original order
  kept = attrition(pop, p=0.5)
  expect_true(all(kept@id %in% pop@id))
  expect_false(any(duplicated(kept@id)))
  expect_equal(kept@id, pop@id[pop@id %in% kept@id])

  # The loss rate is binomial, so 500 individuals put the count well inside
  # this range and the test does not depend on the seed holding exactly
  set.seed(9502)
  n = nInd(attrition(pop, p=0.5))
  expect_gt(n, 200L)
  expect_lt(n, 300L)
})

test_that("getPed returns the pedigree of a population", {
  set.seed(9601)
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  SP$addTraitA(5)
  parents = newPop(founderPop, simParam=SP)
  progeny = randCross(parents, nCrosses=5, simParam=SP)

  ped = getPed(progeny, simParam=SP)
  expect_equal(nrow(ped), nInd(progeny))
  expect_identical(colnames(ped), c("id","mother","father",
                                    "iid","motherIid","fatherIid"))

  # Every parent named is one of the individuals that were crossed
  expect_true(all(as.character(ped$mother) %in% parents@id))
  expect_true(all(as.character(ped$father) %in% parents@id))
  expect_equal(as.character(ped$id), progeny@id)

  # The internal IDs name the same individuals as the names do
  expect_identical(ped$iid, progeny@iid)
  expect_identical(ped$motherIid, parents@iid[match(ped$mother, parents@id)])
  expect_identical(ped$fatherIid, parents@iid[match(ped$father, parents@id)])
  expect_true(all(getPed(parents, simParam=SP)$motherIid==0L))

  # An empty population has an empty pedigree with the same columns
  empty = getPed(progeny[0], simParam=SP)
  expect_equal(nrow(empty), 0L)
  expect_identical(colnames(empty), colnames(ped))
})

test_that("getPed with nGen follows the pedigree recorded in SimParam", {
  set.seed(1191)
  founderPop = quickHaplo(nInd=8, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  gen0 = newPop(founderPop, simParam=SP)
  gen1 = randCross(gen0, nCrosses=4, simParam=SP)
  gen2 = randCross(gen1, nCrosses=4, simParam=SP)

  # nGen=1 is the default
  expect_identical(getPed(gen2, nGen=1, simParam=SP),
                   getPed(gen2, simParam=SP))

  # nGen=2 adds the parents, whose own parents are outside the pedigree.
  # The parents are not in gen2, so they have no known names.
  ped2 = getPed(gen2, nGen=2, simParam=SP)
  expect_true(all(gen2@iid %in% ped2$iid))
  expect_true(all(c(ped2$motherIid, ped2$fatherIid)[
    c(ped2$motherIid, ped2$fatherIid)>0L] %in% ped2$iid))
  expect_false(any(gen0@iid %in% ped2$iid))
  parents = ped2[!(ped2$iid %in% gen2@iid),]
  expect_true(all(parents$motherIid==0L & parents$fatherIid==0L))
  expect_true(all(is.na(parents$id) & is.na(parents$mother) &
                    is.na(parents$father)))
  inPop = match(gen2@iid, ped2$iid)
  expect_identical(ped2$id[inPop], gen2@id)
  expect_identical(ped2$mother[inPop], gen2@mother)

  # nGen=Inf reaches the founders, and parents come before progeny
  pedAll = getPed(gen2, nGen=Inf, simParam=SP)
  founders = pedAll[pedAll$motherIid==0L & pedAll$fatherIid==0L,]
  expect_true(all(founders$iid %in% gen0@iid))
  known = pedAll$motherIid>0L
  expect_true(all(pedAll$motherIid[known] %in% pedAll$iid))
  expect_true(all(match(pedAll$motherIid[known], pedAll$iid) <
                    which(known)))
  expect_false(any(duplicated(pedAll$iid)))
})

test_that("getPed with nGen keeps ancestors reached alongside founders", {
  founderPop = quickHaplo(nInd=6, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  pop = newPop(founderPop, simParam=SP)
  B = makeCross(pop, cbind(3, 4), simParam=SP)
  # 1 x B and 3 x B: the second generation back holds founder 1 and B
  X = makeCross(c(pop, B), cbind(c(1, 3), c(7, 7)), simParam=SP)

  expect_warning(ped <- getPed(X, nGen=Inf, simParam=SP), NA)
  expect_equal(ped$iid, c(pop@iid[c(1, 3, 4)], B@iid, X@iid))
  expect_equal(ped$motherIid[ped$iid==B@iid], pop@iid[3])
  expect_equal(ped$fatherIid[ped$iid==B@iid], pop@iid[4])
  expect_equal(nrow(getPed(X, nGen=3, simParam=SP)), 6L)
})

test_that("getPed with nGen counts each generation of selfing", {
  founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  f0 = newPop(founderPop, simParam=SP)
  f1 = makeCross(f0, matrix(c(1,2), ncol=2), simParam=SP)
  s1 = self(f1, simParam=SP)
  s2 = self(s1, simParam=SP)

  # The slots name the parents of the selfed individual, but the recorded
  # pedigree names the immediate parent. Each column keeps its own source.
  ped2 = getPed(s2, nGen=2, simParam=SP)
  expect_equal(ped2$iid, c(s1@iid, s2@iid))
  expect_equal(ped2$motherIid[ped2$iid==s2@iid], s1@iid)
  expect_equal(ped2$mother[ped2$iid==s2@iid], s2@mother)
  expect_false(s2@mother==s1@id)
  expect_equal(nrow(getPed(s2, nGen=4, simParam=SP)), 5L)

  # The same holds with nGen=1
  ped1 = getPed(s2, simParam=SP)
  expect_equal(ped1$mother, s2@mother)
  expect_equal(ped1$motherIid, s1@iid)
})

test_that("getPed with nGen needs pedigree tracking", {
  founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  expect_error(getPed(pop, nGen=2, simParam=SP), "pedigree tracking")
  expect_error(getPed(pop, nGen=0, simParam=SP), "nGen")
  expect_error(getPed(pop, nGen=1.5, simParam=SP), "nGen")

  # With nGen=1 the names are still returned, and the parents' internal
  # IDs, which are not recorded, are missing
  ped = getPed(pop, simParam=SP)
  expect_identical(ped$id, pop@id)
  expect_identical(ped$iid, pop@iid)
  expect_true(all(is.na(ped$motherIid) & is.na(ped$fatherIid)))
})

test_that("getPed IGNORES a pedigree tracked only after individuals were made", {
  founderPop = quickHaplo(nInd=4, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  SP$setTrackPed(TRUE, force=TRUE)
  progeny = randCross(pop, nCrosses=2, simParam=SP)

  # The recorded pedigree starts at the progeny, so its rows are not read
  # by internal ID
  expect_true(all(is.na(getPed(progeny, simParam=SP)$motherIid)))
  expect_error(getPed(progeny, nGen=2, simParam=SP), "not recorded")
})

test_that("getPed NAMES individuals as pop does after pedigreeCross", {
  set.seed(1201)
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  pop = newPop(founderPop, simParam=SP)
  k = pedigreeCross(pop, c("A","B","E"), c(NA,NA,"A"), c(NA,NA,"B"),
                    simParam=SP)

  # The founders A and B are individuals of pop under new names, and E was
  # recorded under its internal ID before it was named
  for(nGen in c(1, Inf)){
    ped = getPed(k, nGen=nGen, simParam=SP)
    expect_identical(ped$id, c("A","B","E"))
    expect_identical(ped$mother, c("0","0","A"))
    expect_identical(ped$iid, k@iid)
    expect_identical(ped$motherIid, c(0L, 0L, k@iid[1]))
    expect_identical(ped$fatherIid, c(0L, 0L, k@iid[2]))
  }
})

test_that("getPed NAMES only the individuals in pop", {
  set.seed(1211)
  founderPop = quickHaplo(nInd=4, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  pop = newPop(founderPop, simParam=SP)
  progeny = randCross(pop, nCrosses=2, simParam=SP)
  progeny@id = c("x","y")

  ped = getPed(progeny, nGen=2, simParam=SP)
  expect_identical(ped$id[ped$iid %in% progeny@iid], c("x","y"))
  expect_true(all(is.na(ped$id[!(ped$iid %in% progeny@iid)])))

  # A parent in pop keeps its name
  both = c(pop, progeny)
  ped = getPed(both, nGen=2, simParam=SP)
  expect_identical(ped$id, c(pop@id, "x", "y"))
})

test_that("getPed WARNS when pop names one individual twice", {
  set.seed(1221)
  founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  pop = newPop(founderPop, simParam=SP)
  k = pedigreeCross(pop, c("A","B","E"), c(NA,NA,"A"), c(NA,NA,"B"),
                    simParam=SP)

  # The founders of k are individuals of pop under other names
  both = c(pop, k)
  expect_warning(ped <- getPed(both, nGen=2, simParam=SP),
                 "different names")
  expect_identical(ped$id[match(k@iid[1], ped$iid)],
                   pop@id[match(k@iid[1], pop@iid)])

  # The same individual twice under the same name is not a conflict
  expect_warning(getPed(c(pop, pop), nGen=2, simParam=SP), NA)
})

test_that("getPed of a HybridPop has no internal IDs", {
  founderPop = quickHaplo(nInd=4, nChr=1, segSites=10, inbred=TRUE)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$setTrackPed(TRUE)
  SP$addTraitA(5)
  pop = newPop(founderPop, simParam=SP)
  hyb = hybridCross(pop[1:2], pop[3:4], returnHybridPop=TRUE, simParam=SP)

  ped = getPed(hyb, simParam=SP)
  expect_identical(ped$id, hyb@id)
  expect_identical(ped$mother, hyb@mother)
  expect_true(all(is.na(ped$iid) & is.na(ped$motherIid) &
                    is.na(ped$fatherIid)))
  expect_error(getPed(hyb, nGen=2, simParam=SP), "internal IDs")
})
