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
# recombination tracking results differed. One reason was that meiosis used
# std::shuffle, whose order depends on the C++ standard library, which
# AlphaSimR's own shuffle has replaced. Another may be that clang fuses
# multiplications and additions on arm64, which can change the last bit of a
# crossover position and so, at times, the locus it falls next to. The
# compiler flag that stops this is not one R CMD check accepts from a
# package, so the comparison is skipped on other architectures. It is also
# skipped on CRAN, whose machines include Apple Silicon. CI on x86-64 Linux
# and Windows still catches a moved stream.

seededExpected = list(
  founders = list(
    haplo = 4089270,
    qtl = c(86018, 86197, 85198, 80011),
    snp = 78986,
    sex = "MFFFFMMMFMFFMFFMMMFF",
    addEff = c(1.870743426166708, 0.18839648608311918, 0.14115795160474776,
               3.5164462312495184),
    gv = c(0.55252782965658975, -0.70888960864700468, -0.85523136257029608,
           -0.98721260094768604, 0.26394589402577129, -1.8046985041801347,
           -0.62415133444791404, -0.092270786245430197, -0.36498249448168385,
           0.60773498738900944, -0.22374198649873939, 2.1008260863498669),
    pheno = c(-5.443762048070381, -1.6466084234519702, 0.17611986030009216,
              8.0407974953915602)),
  crossing = list(
    cross = 36203722,
    crossParents = paste0(
      "2 15,2 15,8 9,8 9,20 7,20 7,18 1,18 1,6 5,6 5,16 13,16 13,12 17,12",
      " 17,10 19,10 19,4 11,4 11,14 3,14 3,2 9,2 9,8 7,8 7,20 1,20 1,18 5",
      ",18 5,6 13,6 13,16 17,16 17,12 19,12 19,10 11,10 11,4 3,4 3,14 15,",
      "14 15,2 7,2 7,8 1,8 1,20 5,20 5,18 13,18 13,6 17,6 17,16 19,16 19,",
      "12 11,12 11,10 3,10 3,4 15,4 15,14 9,14 9"),
    selected = 4100988,
    selectedParents = paste0(
      "38 27,64 25,34 51,54 67,44 37,68 25,80 51,28 67,70 37,46 27,38 51,",
      "64 67,34 37,54 27,44 25,68 67,80 37,28 27,70 25,46 51"),
    dh = 991304,
    selfed = 974690,
    selfedGen = 993087,
    kept = "21,22,23,24,25,26,27,28,29",
    pheno = -4.9277107187046445),
  pedigree = list(
    mapDrop = 948305,
    popDrop = 985586),
  tracking = list(
    ibd = 13681716,
    mutated = 685866,
    addEff = c(0.32006325340441322, 0.34199358467104563, -0.71455092475995907),
    domEff = c(-0.19099327596722723, 0.29730063282073499, 2.1440400370073109)),
  polyploid = list(
    cross = 10068274,
    reduced = 180215,
    doubled = 720426),
  prediction = list(
    varComp = c(0.0085874932051484814, 0.0048926829403983284,
                0.91464330588137288),
    addEff = -1.7668740711051638,
    domEff = 3.706018997925502),
  imprinting = list(
    qtl = c(86585, 86166),
    impEff = c(-0.22695827889475007, 0.12299516346290559),
    gv = c(-1.806127583199292, 0.89419484678525751, 2.4635587547794611,
           -1.037369230516773, -1.9964222387939643, -0.87914051426870532))
)

# Observations that are real numbers rather than exact
seededReal = c("addEff", "domEff", "impEff", "gv", "pheno", "varComp")

for (scenario in names(seededExpected)) {
  test_that(paste("SEEDED", scenario, "results match the stored values"), {
    skip_on_cran()
    skip_if(!(R.version$arch %in% c("x86_64", "aarch64")),
            "stored seeded results are checked only on x86-64 and arm64")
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
