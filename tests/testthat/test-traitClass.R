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

test_that("SAVED solutions from before the Trait class still predict", {
  # Gives a trait the class and slots it had in earlier versions
  makeOld = function(trait, class, slots) {
    kept = c("nLoci", "lociPerChr", "lociLoc", "name", "addEff", "intercept",
             slots)
    for (name in setdiff(slotNames("Trait"), kept)) attr(trait, name) = NULL
    attr(trait, "class") = structure(class, package = "AlphaSimR")
    trait
  }
  for (storage in c("dense", "founder")) {
    set.seed(8102)
    founders = quickHaplo(20, 2, 30)
    SP = SimParam$new(founders, genoStorage = storage)
    SP$nThreads = 1L
    SP$addTraitAD(5, meanDD = 0.5)
    SP$setVarE(H2 = 0.5)
    pop = newPop(founders, simParam = SP)
    loci = list("Trait", nLoci = 4L, lociPerChr = c(2L, 2L),
                lociLoc = c(9L, 28L, 3L, 17L), intercept = 1, name = "est_GV_T")
    effects = list(addEff = c(1, -0.5, 0.3, 2), addEffMale = c(0.2, 1, -1, 0.4),
                   domEff = c(0.5, 0, 1, -0.2))
    both = do.call(new, c(loci, effects))
    female = do.call(new, c(loci, effects["addEff"]))
    sol = new("RRsol", gv = list(both), female = list(female),
              Vu = diag(1), Ve = diag(1))
    old = sol
    old@gv[[1]] = makeOld(both, "TraitA2D", c("addEffMale", "domEff"))
    old@female[[1]] = makeOld(female, "TraitA", character())
    expect_false(.hasSlot(old@female[[1]], "domEff"))
    for (value in c("gv", "female")) {
      for (targetPop in list(NULL, pop)) {
        ebvs = lapply(list(sol, old), function(x) {
          setEBV(pop, x, value = value, targetPop = targetPop,
                 simParam = SP)@ebv
        })
        expect_identical(ebvs[[2]], ebvs[[1]])
        expect_gt(var(ebvs[[1]][, 1]), 0)
      }
    }
  }
})
