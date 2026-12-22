context("Trait class")

# 1. Helpers ----

# The arguments of a valid trait with additive effects at four loci
traitArgs = function(...) {
  args = list(Class = "Trait", nLoci = 4L, lociPerChr = 4L, lociLoc = 1:4,
              addEff = c(1, 2, 3, 4), intercept = 0)
  args[...names()] = list(...)
  args
}
makeTrait = function(...) do.call(new, traitArgs(...))
pairs = rbind(c(1, 2, 0.5), c(3, 4, -0.2))
gxe = list(gxeEff = rep(1, 4), gxeInt = 0, envVar = 1)

# 2. Validity ----

test_that("EMPTY slots mean that a trait does not have the effects", {
  trait = makeTrait()
  expect_true(validObject(trait))
  expect_identical(traitType(trait), "A")
  expect_identical(dim(trait@epiEff), c(0L, 3L))
  # Effects of zero are still effects
  expect_identical(traitType(makeTrait(domEff = rep(0, 4))), "AD")
})

test_that("VALIDITY effects need one value per locus", {
  for (name in c("addEff", "addEffMale", "domEff", "impEff")) {
    args = traitArgs()
    args[[name]] = c(1, 2, 3)
    expect_error(do.call(new, args), paste0("nLoci!=length(", name, ")"),
                 fixed = TRUE)
  }
  expect_error(makeTrait(gxeEff = 1, gxeInt = 0, envVar = 1),
               "nLoci!=length(gxeEff)", fixed = TRUE)
  expect_error(makeTrait(epiEff = pairs[1, , drop = FALSE]), "nrow(epiEff)",
               fixed = TRUE)
  expect_error(makeTrait(intercept = numeric()), "length(intercept)",
               fixed = TRUE)
})

test_that("VALIDITY the parts of GxE come together", {
  expect_identical(traitType(do.call(makeTrait, gxe)), "AG")
  for (name in names(gxe)) {
    expect_error(do.call(makeTrait, gxe[name]), "gxeInt and envVar")
    expect_error(do.call(makeTrait, gxe[names(gxe) != name]),
                 "gxeInt and envVar")
  }
})

test_that("VALIDITY combinations that are not modeled are refused", {
  male = list(addEffMale = rep(1, 4))
  imp = list(impEff = rep(1, 4))
  expect_true(validObject(do.call(makeTrait, c(male, list(domEff = rep(1, 4))))))
  expect_error(do.call(makeTrait, c(male, imp)), "addEffMale can not")
  expect_error(do.call(makeTrait, c(male, gxe)), "addEffMale can not")
  expect_error(do.call(makeTrait, c(male, list(epiEff = pairs))),
               "addEffMale can not")
  expect_error(do.call(makeTrait, c(imp, gxe)), "impEff can not")
})

# 3. Use ----

test_that("PLOIDY traits without imprinting allow parents of any ploidy", {
  set.seed(8101)
  founders = quickHaplo(6, 1, 20)
  SP = SimParam$new(founders)
  SP$nThreads = 1L
  SP$addTraitADEG(10, meanDD = 0.5, varDD = 0.1, relAA = 0.2, varGxE = 1)
  pop = newPop(founders, simParam = SP)
  tetraploid = doubleGenome(pop, simParam = SP)
  triploid = makeCross2(tetraploid, pop, cbind(1:3, 4:6), simParam = SP)
  expect_identical(triploid@ploidy, 3L)
  expect_true(all(is.finite(gv(triploid))))
  expect_true(all(is.finite(genParam(triploid, simParam = SP)$gv)))
})
