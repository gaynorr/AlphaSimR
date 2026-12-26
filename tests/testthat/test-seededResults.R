context("seededResults")

# ---- 1. Stored results from seeded simulations ----

# A simulation run from a fixed seed must give the same results in every
# version of AlphaSimR unless a change is made on purpose. The scenarios in
# helper-seededResults.R are run here and compared with the values they
# gave when they were last updated. test-reproducibility.R compares runs
# within one build; these tests compare against earlier builds, so they
# fail when a change moves the random number stream, for example by
# drawing numbers in a different order or making individuals in batches of
# a different size.
#
# If a change does this on purpose, describe it under "Changes to results
# from a seed" in NEWS.md and regenerate the values below as described in
# helper-seededResults.R.
#
# Checksums, identifiers and sexes are compared exactly. Effects, genetic
# values and phenotypes are real numbers whose last digits can depend on
# the platform's math library, so they are compared with a tolerance.
#
# The stored values hold on x86-64, where Windows and Linux agree exactly.
# On Apple Silicon the crossing, pedigree drop, polyploid meiosis and
# recombination tracking results differ, most likely because clang fuses
# multiplications and additions on arm64, which changes the last bit of a
# crossover position and so, at times, the locus it falls next to. The
# compiler flag that stops this is not one R CMD check accepts from a
# package, so the comparison is skipped on other architectures. It is also
# skipped on CRAN, whose machines include Apple Silicon. CI on x86-64 Linux
# and Windows still catches a moved stream.

seededExpected = list(
  founders = list(
    haplo = 3780115, qtl = c(81448, 75280, 73381, 75099), snp = 75705,
    sex = "FFFFFMFFFMMMMFFFFMFF",
    addEff = c(2.4459315482661208, -0.1135551194038511, 0.17381439701319368,
               1.8069845421934694),
    gv = c(1.5986251909961029, 0.35996379414406582, -0.42466240095015068,
           -0.69661341200403781, -1.0117370355955082, 1.150701446913561,
           1.527486603803349, 0.82599378434384341, 0.69462439535625486,
           -0.96801163968615156, 0.29972968154089713, 2.3158980453344635),
    pheno = c(4.6668312245155601, -2.5443428971952553, 5.806950964623014,
              7.6663035344448636)),
  crossing = list(
    cross = 34623854,
    crossParents = paste0(
      "2 13,2 13,10 15,10 15,20 1,20 1,16 9,16 9,14 5,14 5,18 17,18 17,",
      "6 19,6 19,8 7,8 7,4 11,4 11,12 3,12 3,2 15,2 15,10 1,10 1,20 9,",
      "20 9,16 5,16 5,14 17,14 17,18 19,18 19,6 7,6 7,8 11,8 11,4 3,4 3,",
      "12 13,12 13,2 1,2 1,10 9,10 9,20 5,20 5,16 17,16 17,14 19,14 19,",
      "18 7,18 7,6 11,6 11,8 3,8 3,4 13,4 13,12 15,12 15"),
    selected = 3732497,
    selectedParents = paste0(
      "74 55,60 59,30 25,68 35,54 53,48 59,24 25,28 35,22 53,50 55,74 25,",
      "60 35,30 53,68 55,54 59,48 35,24 53,28 55,22 59,50 25"),
    dh = 1006184, selfed = 980853, selfedGen = 1009696, kept = "22,26",
    pheno = 1.9048085526325831),
  pedigree = list(mapDrop = 857980, popDrop = 911703),
  tracking = list(ibd = 12562991, mutated = 627923,
                  addEff = c(-0.10971711086596168, 0.83403447825024479,
                             0.63332412752408429),
                  domEff = c(-0.087906851141414361, 1.749867766072744,
                             0.43580792373378474)),
  polyploid = list(cross = 10064652, reduced = 173502, doubled = 693598),
  prediction = list(
    varComp = c(0.0088846184597841122, 0.0054381486753190015,
                0.80975187125941084),
    addEff = 1.0166052012355054, domEff = 0.91601831982950888),
  imprinting = list(
    qtl = c(77796, 82597),
    impEff = c(-1.3725731633093474, -1.0653097287915936),
    gv = c(-0.23484073323311452, 0.70780737508670322, -1.8570845821399289,
           0.75528591425723379, -2.6297473094174082, -0.13999228722916909)),
  coalescent = list(
    capped = 769844, nLoci = c(2445L, 4571L), every = 4183498855,
    pos = c(2.7281962962880799, 3.8985145381073045))
)

# Observations that are real numbers rather than exact
seededReal = c("addEff", "domEff", "impEff", "gv", "pheno", "varComp",
               "pos")

for (scenario in names(seededExpected)) {
  test_that(paste("SEEDED", scenario, "results match the stored values"), {
    skip_on_cran()
    skip_if(R.version$arch != "x86_64",
            "stored seeded results hold only on x86-64")
    observed = seededScenarios[[scenario]]()
    expected = seededExpected[[scenario]]
    expect_identical(sort(names(observed)), sort(names(expected)))
    for (item in names(expected)) {
      message = paste0("Seeded result '", scenario, "$", item, "' changed. ",
                       "If this is intended, list it under \"Changes to ",
                       "results from a seed\" in NEWS.md and update the ",
                       "stored values (see helper-seededResults.R).")
      if (item %in% seededReal) {
        expect_equal(observed[[item]], expected[[item]], tolerance = 1e-8,
                     info = message)
      } else {
        expect_identical(observed[[item]], expected[[item]], info = message)
      }
    }
  })
}
