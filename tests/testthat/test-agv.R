context("additive genetic values")

test_that("AGV preserves the additive scale, dimensions, and calibration", {
  set.seed(40501)
  for (ploidy in c(1L, 2L, 3L, 4L)) {
    founders <- quickHaplo(30, 1, 12, ploidy = ploidy)
    SP <- SimParam$new(founders)
    SP$nThreads <- 1L
    SP$addTrait(
      6,
      mean = c(2, 5),
      var = c(1, 3),
      meanDD = 0.4,
      corA = matrix(c(1, 0.6, 0.6, 1), 2),
      name = c("first", "second")
    )
    SP$addTrait(
      6,
      meanDD = 0.2,
      relAA = 0.3,
      varGxE = 0.5,
      varEnv = 1,
      name = "epistatic"
    )
    pop <- newPop(founders, simParam = SP)
    seed <- .Random.seed
    gp <- genParam(pop, simParam = SP)
    values <- agv(pop, SP, 1L)
    expect_identical(values, bv(pop, SP, 1L))
    expect_identical(values, gp$agv)
    expect_identical(gp$agv, gp$bv)
    expect_identical(dim(values), c(30L, 3L))
    expect_identical(dimnames(values), list(NULL, SP$traitNames))
    expect_equal(unname(colMeans(values)), rep(0, 3))
    expect_identical(unname(popVar(values)), unname(gp$varA))
    expect_identical(dimnames(gp$varA), list(SP$traitNames, SP$traitNames))
    expect_equal(unname(diag(gp$varA)), c(1, 3, 1))
    expect_equal(gp$varA, gp$genicCovA + gp$covA_HWMat + gp$covA_LMat)
    expect_equal(gp$gv, sweep(values + gp$nd, 2, gp$mu, "+"))
    expect_identical(.Random.seed, seed)

    # AGV is the primary component; the public BV alias is appended.
    expect_identical(names(gp)[c(44L, 55L)], c("agv", "alpha_HW"))
    expect_identical(tail(names(gp), 1L), "bv")
    SP$setVarE(h2 = rep(0.1, 3))
    expect_equal(unname(diag(gp$varA)) / (SP$varG + SP$varE), rep(0.1, 3))
    SP$rescaleTraits(mean = c(3, 4, 5), var = c(2, 4, 6))
    rescaled <- resetPop(pop, simParam = SP)
    expect_equal(unname(diag(popVar(agv(rescaled, simParam = SP)))), c(2, 4, 6))
  }
})

test_that("AGV projects imprinting onto total dosage without adding ID", {
  # Reciprocal heterozygotes are unequally frequent, so imprinting has both
  # a dosage-explained contribution and a residual parental-origin part.
  maternal <- rep(c(0, 1, 0, 1), times = c(2, 1, 3, 4))
  paternal <- rep(c(0, 0, 1, 1), times = c(2, 1, 3, 4))
  founders <- newMapPop(
    list(0),
    list(matrix(c(rbind(maternal, paternal)), ncol = 1))
  )
  SP <- SimParam$new(founders)
  SP$nThreads <- 1L
  SP$manAddTrait(new(
    "Trait",
    nLoci = 1L,
    lociPerChr = 1L,
    lociLoc = 1L,
    addEff = 1,
    domEff = 0.75,
    impEff = 0.5,
    intercept = 0,
    name = "x"
  ))
  pop <- newPop(founders, simParam = SP)
  dosage <- maternal + paternal
  imprinting <- 0.5 * (paternal - maternal)
  genetic <- dosage - 1 + 0.75 * (dosage == 1) + imprinting
  totalFit <- fitted(lm(genetic ~ dosage)) - mean(genetic)
  originFit <- fitted(lm(genetic ~ maternal + paternal)) - mean(genetic)
  withoutImp <- genetic - imprinting
  noImpFit <- fitted(lm(withoutImp ~ dosage)) - mean(withoutImp)
  ordinary <- genParam(pop, simParam = SP)
  split <- genParam(pop, simParam = SP, splitImp = TRUE)
  values <- agv(pop, simParam = SP)
  expect_equal(unname(values[, 1]), unname(totalFit))
  expect_equal(unname((split$agv + split$id)[, 1]), unname(originFit))
  expect_gt(max(abs(totalFit - noImpFit)), 0.01)
  expect_gt(max(abs(totalFit - originFit)), 0.1)
  expect_identical(values, ordinary$agv)
  expect_identical(values, split$agv)
  expect_identical(split$agv, split$bv)
  expect_identical(ordinary$varA, split$varA)
  expect_equal(ordinary$dd, split$dd + split$id)
  expect_equal(
    split$gv,
    sweep(split$agv + split$id + split$dd + split$aa, 2, split$mu, "+")
  )
  expect_identical(names(split)[c(44L, 66L)], c("agv", "id"))
  expect_identical(tail(names(split), 1L), "bv")
})

test_that("AGV names agree in grouped and single-trait locus tables", {
  set.seed(40502)
  founders <- quickHaplo(20, 1, 12)
  SP <- SimParam$new(founders)
  SP$nThreads <- 1L
  SP$addTrait(6, mean = c(0, 0), var = c(1, 2), meanDD = 0.3)
  SP$addTrait(6, meanDD = 0.3, relAA = 0.2, meanID = 0.5)
  pop <- newPop(founders, simParam = SP)
  grouped <- AlphaSimR:::calcGenParamMulti(
    SP$traits,
    pop,
    1L,
    locusTables = TRUE
  )
  values <- agv(pop, simParam = SP)
  for (i in seq_len(SP$nTraits)) {
    alone <- AlphaSimR:::calcGenParamMulti(
      list(SP$traits[[i]]),
      pop,
      1L,
      locusTables = TRUE
    )[[1]]
    direct <- AlphaSimR:::calcGenParam(SP$traits[[i]], pop, 1L)
    for (result in list(direct, alone, grouped[[i]])) {
      expect_true("agv" %in% names(result))
      expect_false(any(c("bv", "bvE") %in% names(result)))
      expect_equal(as.vector(result$agv), unname(values[, i]))
    }
    for (result in list(alone, grouped[[i]])) {
      expect_true(all(c("agv", "agvE") %in% names(result$tables)))
      expect_false(any(c("bv", "bvE") %in% names(result$tables)))
    }
    expect_equal(grouped[[i]]$agv, alone$agv)
    expect_equal(direct$agv, alone$agv)
    # The third trait needs ordered diploid genotypes for imprinting, so
    # grouped tables use total dosages 0, 1, 1, 2 for every trait. Alone, the
    # first two traits use dosage classes 0, 1, 2; expand their heterozygote row.
    rows <- if (i <= 2L) c(1L, 2L, 2L, 3L) else 1:4
    expect_identical(nrow(grouped[[i]]$tables$agv), 4L)
    expect_identical(nrow(alone$tables$agv), if (i <= 2L) 3L else 4L)
    expect_equal(
      grouped[[i]]$tables$agv,
      alone$tables$agv[rows, , drop = FALSE]
    )
    expect_equal(
      grouped[[i]]$tables$agvE,
      alone$tables$agvE[rows, , drop = FALSE]
    )
  }
})

test_that("AGV leaves existing BV selection responses and rankings unchanged", {
  set.seed(40503)
  founders <- quickHaplo(30, 1, 12)
  SP <- SimParam$new(founders)
  SP$nThreads <- 1L
  SP$addTrait(6, mean = c(0, 0), var = c(1, 2), meanDD = 0.4)
  pop <- newPop(founders, simParam = SP)
  values <- agv(pop, simParam = SP)
  warning('TODO: We should handle all use="bv" cases in getResponse(), selectX(), etc.')
  expect_identical(
    AlphaSimR:::getResponse(pop, 2:1, "bv", simParam = SP),
    values[, 2:1]
  )
  expect_equal(
    c(AlphaSimR:::getResponse(pop, rowSums, "bv", simParam = SP)),
    rowSums(values)
  )
  selected <- selectInd(pop, 5, trait = 1, use = "bv", simParam = SP)
  expect_identical(
    selected@id,
    pop@id[order(values[, 1], decreasing = TRUE)[1:5]]
  )
})

test_that("AGV results do not depend on the thread count", {
  skip_if(getNumThreads() < 2)
  set.seed(40504)
  founders <- quickHaplo(80, 2, 20)
  SP <- SimParam$new(founders)
  SP$nThreads <- 1L
  SP$addTrait(10, meanDD = 0.3, relAA = 0.2, meanID = 0.5)
  pop <- newPop(founders, simParam = SP)
  expect_identical(
    agv(pop, simParam = SP, nThreads = 1L),
    agv(pop, simParam = SP, nThreads = 2L)
  )
})
