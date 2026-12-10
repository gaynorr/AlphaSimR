context("mergePops")

test_that("RawPop and MapPop concatenation rejects subclasses to preserve slots", {
  map = quickHaplo(nInd=3, nChr=1, segSites=10)
  raw = as(map, "RawPop")
  named = new("NamedMapPop", map, id=as.character(1:3),
              mother=rep("0", 3), father=rep("0", 3))

  expect_identical(c(raw[1:2], raw[3], NULL), raw)
  expect_error(c(raw[1:2], map[3]), "All arguments must be a RawPop", fixed=TRUE)
  expect_identical(c(map[1:2], map[3], NULL), map)
  expect_error(c(map[1:2], named[3]), "All arguments must be a MapPop", fixed=TRUE)
  expect_error(c(raw, 1), "All arguments must be a RawPop", fixed=TRUE)
  expect_error(c(map, raw), "All arguments must be a MapPop", fixed=TRUE)
})

test_that("cPop_and_mergePops", {
  founderPop = quickHaplo(nInd=3, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  expect_identical(c(pop[1:2], pop[3]), pop[1:3])
  expect_identical(mergePops(list(pop[1:2], pop[3])), pop[1:3])

  founderPop = quickHaplo(nInd=3, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10)
  SP$setVarE(h2=0.5)
  expect_identical(c(pop[1:2], pop[3]), pop[1:3])
  expect_identical(mergePops(list(pop[1:2], pop[3], NULL)), pop[1:3])
  expect_identical(mergePops(newMultiPop(pop[1:2], newMultiPop(pop[3]))), pop[1:3])

  pop@ebv = pop@pheno
  expect_identical(c(pop[1:2], pop[3]), pop[1:3])
  expect_identical(mergePops(list(pop[1:2], pop[3])), pop[1:3])
  
  pop3 = pop[3]
  pop3@ebv = matrix(1:2, ncol=2, dimnames=list(NULL, c("Trait1", "Trait2")))
  expect_warning(c(pop[1:2], pop3),
                 "Populations have different numbers of EBV columns; EBVs removed!", fixed = TRUE)
  expect_warning(mergePops(list(pop[1:2], pop3)),
                 "Populations have different numbers of EBV columns; EBVs removed!", fixed = TRUE)
})

test_that("cMultiPop_mergeMultiPops_and_flattenMultiPop", {

  founderPop = quickHaplo(nInd=12, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10)
  SP$setVarE(h2=0.5)
  
  # Non-Pop and non-MultiPop objects throw an error
  expect_error(mergeMultiPops(1:5), 
               "One or more objects are not of Pop or Multi-Pop class!", fixed = TRUE)

  pop = newPop(founderPop, simParam=SP)

  # A single Pop object is returned unchanged
  expect_identical(pop, mergeMultiPops(pop, NULL))
  expect_identical(pop, mergeMultiPops(pop, level = 1))
  
  # A flat MultiPop
  mp1 = newMultiPop(pop[1:2], pop[3:5])
  expect_identical(c(mp1), mp1)
  # mergePops and mergeMultiPops do the same on MultiPop objects
  expect_identical(mergePops(mp1), mergeMultiPops(mp1))
  # From level 1 of this object, the same input is returned
  expect_identical(mp1, mergeMultiPops(mp1, level = 1))
  expect_identical(mp1[[1]], mergeMultiPops(mp1, level = 1)[[1]])
  expect_identical(mp1[[2]], mergeMultiPops(mp1, level = 1)[[2]])
  expect_identical(mp1, mergeMultiPops(mp1, level = 2))

  # MultiPop with one nested object
  mp2 = newMultiPop(pop[1:2], pop[3:5],
                    newMultiPop(pop[6:7],
                                newMultiPop(pop[8], pop[9:10])))

  # mergePops and mergeMultiPops do the same on MultiPop objects
  expect_identical(mergePops(mp2), mergeMultiPops(mp2))
  expect_identical(pop[1:10], mergeMultiPops(mp2))
  expect_identical(pop[1:2],
                   mergeMultiPops(mp2, level = 1)[[1]])
  expect_identical(pop[3:5],
                   mergeMultiPops(mp2, level = 1)[[2]])
  expect_identical(mergePops(list(pop[6:10])),
                   mergeMultiPops(mp2, level = 1)[[3]])
  expect_identical(mp2[[3]][[1]],
                   mergeMultiPops(mp2, level = 2)[[3]][[1]])
  expect_identical(mergePops(list(pop[8:10])),
                   mergeMultiPops(mp2, level = 2)[[3]][[2]])
  expect_identical(mergeMultiPops(mp2, level = 3), mp2)

  # MultiPop with multiple nested objects
  mp3 = newMultiPop(pop[1:2],
                    newMultiPop(pop[3:4],
                                newMultiPop(pop[5], pop[6:7])),
                    newMultiPop(pop[8:9],
                                newMultiPop(pop[10:11], pop[12])))

  # mergePops and mergeMultiPops do the same on MultiPop objects
  expect_identical(mergePops(mp3), mergeMultiPops(mp3))
  expect_identical(pop, mergeMultiPops(mp3))
  expect_identical(pop[1:2],
                   mergeMultiPops(mp3, level = 1)[[1]])
  expect_identical(mergePops(list(pop[3:7])),
                   mergeMultiPops(mp3, level = 1)[[2]])
  expect_identical(mergePops(list(pop[8:12])),
                   mergeMultiPops(mp3, level = 1)[[3]])
  expect_identical(pop[3:4],
                   mergeMultiPops(mp3, level = 2)[[2]][[1]])
  expect_identical(mergePops(list(pop[5:7])),
                   mergeMultiPops(mp3, level = 2)[[2]][[2]])
  expect_identical(pop[8:9],
                   mergeMultiPops(mp3, level = 2)[[3]][[1]])
  expect_identical(mergePops(list(pop[10:12])),
                   mergeMultiPops(mp3, level = 2)[[3]][[2]])
  expect_identical(mergeMultiPops(mp3, level = 3), mp3)

  # Merging multiple objects

  # Merging two pops throws an error
  expect_error(mergeMultiPops(pop[1:2], pop[3:4]),
               "Use mergePops() to merge multiple Pop objects", fixed = TRUE)
  # Merging invalid objects throws an error
  expect_error(mergeMultiPops(pop, SP),
               "All populations must be a Pop", fixed = TRUE)
  expect_error(mergeMultiPops(mp1, SP),
               "All arguments must be a Pop or a MultiPop", fixed = TRUE)
  expect_error(mergeMultiPops(pop, SP, mp1),
               "All arguments must be a Pop or a MultiPop", fixed = TRUE)
  expect_error(mergeMultiPops(mp1, SP, pop),
               "All arguments must be a Pop or a MultiPop", fixed = TRUE)

  # Combining a Pop and a MultiPop gives a MultiPop
  expect_identical(c(mp1, pop[6:10]),
                   newMultiPop(pop[1:2], pop[3:5], pop[6:10]))
  # ... testing the other order to check c() works correctly
  expect_identical(c(pop[6:10], mp1),
                   newMultiPop(pop[6:10], pop[1:2], pop[3:5]))
  expect_identical(c(mp1, pop[6:10], mp2),
                   mergeMultiPops(mp1, pop[6:10], mp2, level = 3))

  # Merging a pop and a multipop
  expect_identical(pop[1:10],
                   mergeMultiPops(mp1, pop[6:10]))
  expect_identical(mergeMultiPops(mp1, pop[6:10], level = 1),
                   c(mp1, pop[6:10]))
  # Note that c(mp1, pop) gives a MultiPop, but doesn't have level control
  expect_identical(c(pop[6:10], mp1),
                   mergeMultiPops(pop[6:10], mp1, level = 1))


  # Merging two MultiPops
  expect_identical(mergeMultiPops(mp1, mp2), c(pop[1:5], pop[1:10]))
  expect_identical(mergeMultiPops(mp1, mp2, level = 1),
                   newMultiPop(pop[1:2], pop[3:5], pop[1:2], pop[3:5], pop[6:10]))

  expect_identical(
    mergeMultiPops(mp1, mp2, level = 2),
    newMultiPop(pop[1:2], pop[3:5], pop[1:2], pop[3:5],
                newMultiPop(pop[6:7], pop[8:10]))
  )
  expect_identical(mergeMultiPops(mp1, mp2, level = 3), c(mp1, mp2))
  expect_error(mergeMultiPops(mp1, mp2, level = 0.5),
               "`level` must be a single non-NA integer value.", fixed = TRUE)
  expect_error(mergeMultiPops(mp1, mp2, level = 1:2),
               "`level` must be a single non-NA integer value.", fixed = TRUE)

  # Flattening multiPops

  # A single Pop object is returned unchanged
  expect_identical(pop, flattenMultiPop(pop))

  # Nothing to flatten, so the same input should be returned
  expect_identical(flattenMultiPop(mp1, level = 0), mp1)
  expect_identical(flattenMultiPop(mp1, level = 1), mp1)
  expect_identical(flattenMultiPop(mp1, level = 2), mp1)
  tmp = flattenMultiPop(mp1)
  expect_identical(tmp[[1]], pop[1:2])
  expect_identical(tmp[[2]], pop[3:5])
  tmp = flattenMultiPop(mp1, level = 2)
  expect_identical(tmp[[1]], pop[1:2])
  expect_identical(tmp[[2]], pop[3:5])

  # Flatten mp2
  expect_identical(flattenMultiPop(mp2),
                   newMultiPop(pop[1:2], pop[3:5], pop[6:7],
                               pop[8], pop[9:10]))
  tmp = flattenMultiPop(mp2, level = 2)
  expect_equal(tmp[[1]], pop[1:2])
  expect_equal(tmp[[2]], pop[3:5])
  expect_equal(tmp[[3]],
               newMultiPop(pop[6:7], pop[8], pop[9:10]))
  expect_equal(flattenMultiPop(mp2, level = 3), mp2)

  # Flatten mp3
  expect_equal(flattenMultiPop(mp3),
               newMultiPop(pop[1:2], pop[3:4], pop[5], pop[6:7],
                           pop[8:9], pop[10:11], pop[12]))
  tmp = flattenMultiPop(mp3, level = 2)
  expect_identical(tmp[[1]], pop[1:2])
  expect_identical(tmp[[2]],
                   newMultiPop(pop[3:4], pop[5], pop[6:7]))
  expect_identical(tmp[[3]],
                   newMultiPop(pop[8:9], pop[10:11], pop[12]))
  expect_equal(flattenMultiPop(mp3, level = 3), mp3)
  expect_error(flattenMultiPop(mp3, level = 0.5),
               "`level` must be a single non-NA integer value.", fixed = TRUE)
  expect_error(flattenMultiPop(mp3, level = 1:2),
               "`level` must be a single non-NA integer value.", fixed = TRUE)
})

mergeBoundaryPop = function(nChr=1,ploidy=2,segSites=10,trait=FALSE){
  f = quickHaplo(3,nChr,segSites,ploidy=ploidy)
  sp = SimParam$new(f)
  sp$nThreads = 1L
  if(trait) sp$addTraitAG(5,varGxE=1,varEnv=1)
  newPop(f,simParam=sp)
}

test_that("REFUSE structurally incompatible populations before merging", {
  set.seed(6026)
  base = mergeBoundaryPop()
  expect_error(mergePops(list(base,mergeBoundaryPop(nChr=2))),"nChr does not match")
  expect_error(mergePops(list(base,mergeBoundaryPop(ploidy=4))),"ploidy does not match")
  expect_error(mergePops(list(base,mergeBoundaryPop(segSites=12))),"nLoci does not match")
  expect_error(mergePops(list(base,mergeBoundaryPop(trait=TRUE))),"nTraits does not match")
  expect_error(flattenMultiPop(list(base)),"x must be a Pop or a MultiPop")
})

test_that("Merging empty populations preserves their structure", {
  set.seed(6027)
  pop = mergeBoundaryPop()
  empty = pop[integer()]
  out = mergePops(list(empty,empty))
  expect_equal(out@nInd,0L)
  expect_equal(out@nChr,pop@nChr)
  expect_equal(out@ploidy,pop@ploidy)
  expect_equal(out@nLoci,pop@nLoci)
  expect_equal(dim(out@geno[[1]]),c(2L,2L,0L))
  expect_true(validObject(out))
})

test_that("Merging preserves GxE values in population order", {
  set.seed(6028)
  pop = mergeBoundaryPop(trait=TRUE)
  expect_true(length(pop@gxe[[1]])==pop@nInd)
  out = mergePops(list(pop[3],pop[1:2]))
  expect_equal(out@gxe[[1]],pop@gxe[[1]][c(3,1,2)])
  expect_equal(out@gv,pop@gv[c(3,1,2),,drop=FALSE])
  expect_equal(out@id,pop@id[c(3,1,2)])
  # Empty groups contribute no GxE values, including when they come first.
  withEmpty = mergePops(list(pop[integer()],pop))
  expect_equal(as.vector(withEmpty@gxe[[1]]),as.vector(pop@gxe[[1]]))
  expect_equal(withEmpty@nInd,pop@nInd)
})

test_that("Merging a GxE and a non-GxE population is refused", {
  founderPop = quickHaplo(nInd=6, nChr=1, segSites=10)
  SPg = SimParam$new(founderPop)
  SPg$nThreads = 1L
  SPg$addTraitAG(5, varGxE=1)
  g = newPop(founderPop[1:3], simParam=SPg)
  SPa = SimParam$new(founderPop)
  SPa$nThreads = 1L
  SPa$addTraitA(5)
  a = newPop(founderPop[4:6], simParam=SPa)

  expect_error(c(g, a), "GxE")
  expect_error(mergePops(list(a, g)), "GxE")

  # The validity check catches a gxe slot of the wrong length
  bad = g
  bad@gxe[[1]] = bad@gxe[[1]][1:2]
  expect_false(isTRUE(validObject(bad, test=TRUE)))
})

test_that("MERGE a Pop held in misc from a named popList preserves vector names", {
  founderPop = quickHaplo(nInd=4, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  pop@misc$p = pop
  pop@misc$m = matrix(1:8, nrow=4)
  pop@misc$value = 1:4
  pop@misc$valueNamed = setNames(1:4, letters[1:4])
  # Names on the list became argument names to c(), which then dispatched
  # to the default method and returned a list in place of a Pop.
  outPop = mergePops(list(pop[1:2], pop[3:4]))
  outPopNamed = mergePops(list(a=pop[1:2], b=pop[3:4]))
  expect_true(validObject(outPop))
  expect_true(validObject(outPopNamed))
  expect_identical(outPop@misc$p, pop@misc$p)
  expect_identical(outPopNamed@misc$p, pop@misc$p)
  expect_identical(outPop@misc$m, pop@misc$m)
  expect_identical(outPopNamed@misc$m, pop@misc$m)
  # Ordinary vectors retain source prefixes; while matrices and S4 call arguments are unnamed
  expect_identical(outPop@misc$value, c(1L, 2L, 3L, 4L))
  expect_identical(outPopNamed@misc$value, c(a1=1L, a2=2L, b1=3L, b2=4L))
  expect_identical(outPop@misc$valueNamed, c(a=1L, b=2L, c=3L, d=4L))
  expect_identical(outPopNamed@misc$valueNamed, c(a.a=1L, a.b=2L, b.c=3L, b.d=4L))
  # The same but with c() rather than mergePops().
  # Not testing c(a=pop[1:2], b=pop[3:4]) because that returns a list,
  # which we test above with mergePops(list(a=pop[1:2], b=pop[3:4])).
  outPop = c(pop[1:2], pop[3:4])
  expect_true(validObject(outPop))
  expect_identical(outPop@misc$p, pop@misc$p)
  expect_identical(outPop@misc$m, pop@misc$m)
  expect_identical(outPop@misc$value, c(1L, 2L, 3L, 4L))
  expect_identical(outPop@misc$valueNamed, c(a=1L, b=2L, c=3L, d=4L))
})

test_that("AGREE merged genotypes with arrays bound together in R", {
  set.seed(6029)
  # 13 sites leave the last byte of each haplotype part full, and a
  # tetraploid has more than two haplotypes per individual to keep in order
  founderPop = quickHaplo(nInd=7, nChr=2, segSites=13, ploidy=4L)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  before = unserialize(serialize(pop@geno, NULL))
  bindGeno = function(...){
    pops = list(...)
    lapply(seq_len(pop@nChr), function(chr){
      parts = lapply(pops, function(x) x@geno[[chr]])
      array(unlist(lapply(parts, as.vector)),
            dim=c(dim(parts[[1]])[1:2], sum(sapply(pops, nInd))))
    })
  }
  expect_identical(c(pop[1:3], pop[4:7])@geno, bindGeno(pop[1:3], pop[4:7]))
  expect_identical(c(pop[5:7], pop[1:2])@geno, bindGeno(pop[5:7], pop[1:2]))
  expect_identical(mergePops(list(pop[2], pop[integer()], pop[6:7], pop))@geno,
                   bindGeno(pop[2], pop[6:7], pop))
  expect_identical(c(pop[integer()], pop[3])@geno, bindGeno(pop[3]))
  # Merging reads the populations in place and must not write to them
  expect_identical(pop@geno, before)
})

test_that("splitPop", {
  # Create founder haplotypes and set simulation parameters
  founderPop = quickHaplo(nInd = 12, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  SP$addTraitA(10)
  #  Create population
  pop = newPop(founderPop, simParam = SP)

  # splitPop basic behavior
  by1 = sample(LETTERS[1:3], nInd(pop), replace = TRUE)
  mp1 = splitPop(pop, by = by1)

  expect_true(isMultiPop(mp1))
  expect_length(mp1@pops, length(unique(by1)))
  expect_identical(AlphaSimR:::.depthMultiPop(mp1), 1L)

  expect_identical(
    splitPop(pop, by = "A"),
    splitPop(pop, by = rep("A", length(pop)))
  )

  # splitPop recursive behavior
  mp2 = splitPop(
    pop,
    by = list(
      sample(LETTERS[1:2], nInd(pop), replace = TRUE),
      function(x) AlphaSimR:::getFam(x, famType = "B")
    )
  )

  expect_true(isMultiPop(mp2))
  expect_true(all(vapply(mp2@pops, isMultiPop, logical(1))))
  expect_identical(AlphaSimR:::.depthMultiPop(mp2), 2L)

  # Error handling
  expect_error(
    splitPop(newEmptyPop(ploidy = 2L, simParam = SP), by = list()),
    "`by` must have at least one grouping spec.",
    fixed = TRUE
  )

  expect_error(
    splitPop(double(), by = 1:5),
    "`x` must be a Pop or MultiPop object",
    fixed = TRUE
  )

  expect_warning(
    splitPop(pop, by = numeric(7)),
    "data length is not a multiple of split variable",
    fixed = TRUE
  )

  expect_error(
    splitPop(pop, by = list(c(NA_real_, 0))),
    "Grouping vector contains NA values.",
    fixed = TRUE
  )

  # split.default() recycling behavior
  expect_identical(
    splitPop(pop, by = 1:4),
    splitPop(pop, by = rep(1:4, length.out = nInd(pop)))
  )

  expect_error(
    splitPop(pop, by = list(list(1, 2, 3))),
    "Grouping spec must be an atomic vector or a function returning one.",
    fixed = TRUE
  )

  # splitPop works for MultiPop objects
  mp3 = splitPop(mp2, by = function(x) sample(LETTERS[1:2], length(x), replace = TRUE))

  expect_true(is(mp1, "MultiPop"))
  expect_true(all(vapply(mp3@pops, isMultiPop, logical(1))))
  expect_identical(AlphaSimR:::.depthMultiPop(mp3), 3L)

    # Level control tests (deterministic splitter)
  mp_nested = newMultiPop(pop[1:3], newMultiPop(pop[4:6], pop[7:9]))
  splitter = function(p) rep(c("A", "B"), length.out = nInd(p))

  # level = 1: only top-level Pop nodes are split
  res1 = splitPop(mp_nested, by = splitter, level = 1)
  expect_identical(res1[[1]], splitPop(mp_nested[[1]], by = splitter))
  expect_identical(res1[[2]], mp_nested[[2]])

  # level = 2: only Pop nodes at depth 2 are split
  res2 = splitPop(mp_nested, by = splitter, level = 2)
  expect_identical(res2[[1]], mp_nested[[1]])
  expect_identical(res2[[2]], splitPop(mp_nested[[2]], by = splitter))

  # level = 1:2: Pop nodes at depth 1 and 2 are split
  res12 = splitPop(mp_nested, by = splitter, level = 1:2)
  expect_identical(res12[[1]], splitPop(mp_nested[[1]], by = splitter))
  expect_identical(res12[[2]], splitPop(mp_nested[[2]], by = splitter))

  # level = Inf: split every Pop node encountered
  resInf = splitPop(mp_nested, by = splitter, level = Inf)
  expect_identical(resInf[[1]], splitPop(mp_nested[[1]], by = splitter))
  expect_identical(resInf[[2]], splitPop(mp_nested[[2]], by = splitter))

  # Error handling for level argument
  expect_error(
    splitPop(mp_nested, by = splitter, level = -1L),
    "`level` must be a positive integer or Inf",
    fixed = TRUE
  )

  expect_error(
    splitPop(mp_nested, by = splitter, level = 4L),
    "requested `level` exceeds max depth of `x` (2)",
    fixed = TRUE
  )

  expect_error(
    splitPop(mp_nested, by = splitter, level = c(1, NA)),
    "`level` must be a numeric vector of positive integers (no NA)",
    fixed = TRUE
  )

  expect_error(
    splitPop(mp_nested, by = splitter, level = c(1, Inf)),
    "cannot mix Inf with integer levels",
    fixed = TRUE
  )

  expect_error(
    splitPop(mp_nested, by = splitter, level = c(1, 1.5)),
    "`level` must be a numeric vector of positive integers (no NA)",
    fixed = TRUE
  )

  expect_error(
    splitPop(mp_nested, by = splitter, level = c(1, 5)),
    "requested level(s) exceed max depth of `x` (2)",
    fixed = TRUE
  )

  # splitPop using a data frame for grouping
  by1 = data.frame(level1 = by1)
  expect_warning(
    expect_identical(mp1, splitPop(pop, by = by1)),
    "Mapping rows of data frame (`by`) to individuals' identifiers (`x@id`) by order.\nConsider setting row names of `by` to match `x@id` for clarity.",
    fixed = TRUE
  )

  rownames(by1) = letters[pop@iid]
  expect_warning(
    splitPop(pop, by = data.frame(level1 = by1)),
    "Row names of data frame `by` don't match `x@id`. Mapping rows by order instead of names.",
    fixed = TRUE
  )

  # Specify row names of the data frame to match `x@id`
  by_df = data.frame(level1 = by1, row.names = pop@id)
  expect_identical(mp1, splitPop(pop, by = by_df))

  # splitPop can create nested MultiPop objects using a data frame with multiple columns
  # Founders have unknown parents, so each is a family of its own at level2
  flat = mergePops(mp2)
  nms = vapply(mp2@pops, function(x) nInd(mergePops(x)), integer(1))
  by_df = data.frame(level1 = rep(names(mp2@pops), nms),
                     level2 = AlphaSimR:::getFam(flat, famType = "B"),
                     row.names = flat@id)
  expect_identical(mp2, splitPop(pop, by = by_df))

  # A data frame with NA values in the grouping columns creates an uneven nested structure
  by_df = data.frame(level1 = c(rep("A", 4), rep("B", 8)),
                     level2 = c(rep(NA_character_, 4), rep(LETTERS[3:4], each = 4)),
                     level3 = c(rep(NA_character_, 8), rep("E", 4)),
                     row.names = pop@id)

  mp4 = newMultiPop(A = pop[1:4],
                    B = newMultiPop(
                      C = pop[5:8],
                      D = newMultiPop(E = pop[9:12])))

  expect_identical(mp4, splitPop(pop, by = by_df))


})

test_that("splitPop accepts vector levels when a Pop is at a skipped level", {
  founderPop = quickHaplo(nInd = 6, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  mp = newMultiPop(
    A = pop[1:2],
    B = newMultiPop(C = pop[3:4], D = pop[5:6],
                    E = newMultiPop(F = pop))
  )
  splitter = function(x) rep(c("G1", "G2"), length.out = nInd(x))

  result = splitPop(mp, by = splitter, level = c(2, 3))

  expect_identical(result[[1]], pop[1:2])
  expect_identical(result[[2]][[1]], splitPop(mp[[2]][[1]], by = splitter))
  expect_identical(result[[2]][[2]], splitPop(mp[[2]][[2]], by = splitter))
})

test_that("flattenMultiPop preserveNames", {
  founderPop = quickHaplo(nInd = 10, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)
  mp = newMultiPop(
    A = pop[1:2],
    B = pop[3:5],
    C = newMultiPop(D = pop[6:7], E = pop[8:10])
  )

  expect_identical(
    flattenMultiPop(mp, preserveNames = "auto"),
    newMultiPop(A = pop[1:2], B = pop[3:5], D = pop[6:7], E = pop[8:10])
  )
  expect_identical(
    flattenMultiPop(mp, preserveNames = "concatenate"),
    newMultiPop(A = pop[1:2], B = pop[3:5], C_D = pop[6:7], C_E = pop[8:10])
  )
  expect_identical(
    flattenMultiPop(mp, preserveNames = "none"),
    newMultiPop(pop[1:2], pop[3:5], pop[6:7], pop[8:10])
  )

  duplicateNames = newMultiPop(
    A = pop[1:2],
    B = pop[3:5],
    C = newMultiPop(D = pop[6:7], D = pop[8:10])
  )
  expect_identical(
    flattenMultiPop(duplicateNames, preserveNames = "concatenate"),
    newMultiPop(A = pop[1:2], B = pop[3:5], C_1 = pop[6:7], C_2 = pop[8:10])
  )
  expect_identical(
    expect_warning(
      flattenMultiPop(duplicateNames, preserveNames = "force"),
      "Duplicate names found in 'force' mode. Making names unique by appending suffixes.",
      fixed = TRUE
    ),
    newMultiPop(A = pop[1:2], B = pop[3:5], C_D = pop[6:7], C_D.1 = pop[8:10])
  )
})

test_that("flattenMultiPop handles unnamed and partly named nested children", {
  founderPop = quickHaplo(nInd = 6, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  unnamed = newMultiPop(
    A = pop[1],
    newMultiPop(pop[2], pop[3])
  )
  partlyNamed = newMultiPop(
    A = pop[1],
    B = newMultiPop(X = pop[2], pop[3])
  )

  auto = flattenMultiPop(unnamed, preserveNames = "auto")
  expect_null(names(auto))
  expect_identical(auto@pops, list(pop[1], pop[2], pop[3]))

  concatenated = flattenMultiPop(
    partlyNamed,
    preserveNames = "concatenate"
  )
  expect_identical(
    names(concatenated),
    c("A", "B_X", "B_2")
  )

  forced = flattenMultiPop(
    partlyNamed,
    preserveNames = "force"
  )
  expect_identical(
    names(forced),
    c("A", "B_X", "B_2")
  )

  none = flattenMultiPop(
    partlyNamed,
    preserveNames = "none"
  )
  expect_null(names(none))
})

test_that("flattenMultiPop labels unnamed elements by position when building names", {
  founderPop = quickHaplo(nInd = 6, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  # No names anywhere, so every name is built from positions.
  unnamed = newMultiPop(
    newMultiPop(pop[1], pop[2]),
    newMultiPop(pop[3], pop[4])
  )
  for (mode in c("concatenate", "force")) {
    expect_identical(
      names(flattenMultiPop(unnamed, preserveNames = mode)),
      c("1_1", "1_2", "2_1", "2_2"),
      info = mode
    )
  }
  expect_null(names(flattenMultiPop(unnamed, preserveNames = "auto")))

  # An unnamed MultiPop beside a named one takes its position as its prefix.
  partlyNamedTop = newMultiPop(
    a = newMultiPop(x = pop[1], y = pop[2]),
    newMultiPop(x = pop[3], y = pop[4])
  )
  for (mode in c("concatenate", "force")) {
    expect_identical(
      names(flattenMultiPop(partlyNamedTop, preserveNames = mode)),
      c("a_x", "a_y", "2_x", "2_y"),
      info = mode
    )
  }

  # Unnamed levels below a named one keep their own positions.
  deep = newMultiPop(
    a = newMultiPop(newMultiPop(pop[1], pop[2]), pop[3]),
    b = pop[4]
  )
  for (mode in c("concatenate", "force")) {
    expect_identical(
      names(flattenMultiPop(deep, preserveNames = mode)),
      c("a_1_1", "a_1_2", "a_2", "b"),
      info = mode
    )
  }
})

test_that("flattenMultiPop skips an empty nested MultiPop without changing names", {
  founderPop = quickHaplo(nInd = 6, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  mp = newMultiPop(
    A = newMultiPop(x = pop[1], y = pop[2]),
    E = newEmptyMultiPop(),
    B = newMultiPop(z = pop[3])
  )

  expect_identical(
    flattenMultiPop(mp, preserveNames = "auto"),
    newMultiPop(x = pop[1], y = pop[2], z = pop[3])
  )
  expect_identical(
    names(flattenMultiPop(mp, preserveNames = "concatenate")),
    c("A_x", "A_y", "B_z")
  )
  expect_identical(
    names(flattenMultiPop(mp, preserveNames = "force")),
    c("A_x", "A_y", "B_z")
  )
  expect_null(names(flattenMultiPop(mp, preserveNames = "none")))
})

test_that("flattenMultiPop preserves requested nested levels", {
  founderPop = quickHaplo(nInd = 8, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  mp = newMultiPop(
    A = pop[1:2],
    B = newMultiPop(
      C = pop[3:4],
      D = newMultiPop(E = pop[5:6], F = pop[7:8])
    )
  )

  result = flattenMultiPop(mp, level = 3)

  expect_true(isMultiPop(result))
  expect_identical(result[[1]], pop[1:2])
  expect_identical(
    result[[2]],
    newMultiPop(C = pop[3:4],
                D = newMultiPop(E = pop[5:6], F = pop[7:8]))
  )
})

test_that("mergeMultiPops preserves requested levels for mixed inputs", {
  founderPop = quickHaplo(nInd = 8, nChr = 1, segSites = 10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam = SP)

  mp = newMultiPop(
    A = pop[1:2],
    B = newMultiPop(C = pop[3:4], D = pop[5:6])
  )

  result = mergeMultiPops(mp, pop[7:8], level = 2)

  expect_true(isMultiPop(result))
  expect_identical(result[[1]], pop[1:2])
  expect_identical(
    result[[2]],
    newMultiPop(C = pop[3:4], D = pop[5:6])
  )
  expect_identical(result[[3]], pop[7:8])
})

test_that("mergeMultiPops of named MultiPops gives unnamed slots", {
  founderPop = quickHaplo(nInd=8, nChr=1, segSites=10)
  SP = SimParam$new(founderPop)
  SP$nThreads = 1L
  pop = newPop(founderPop, simParam=SP)
  a = newMultiPop(x=pop[1:2], y=pop[3:4])
  b = newMultiPop(pop[5:6], pop[7:8])
  merged = mergeMultiPops(a, b)
  expect_null(names(merged@id))
  expect_null(names(merged@iid))
  expect_null(names(merged@mother))
  expect_null(names(merged@sex))
  expect_identical(merged@id, pop@id)
})
