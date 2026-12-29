# Strict baseline comparison for issue #405 steps 1-2.
# Run in a fresh process for each build, on the same machine/toolchain:
# Rscript --vanilla step12_compatibility.R LIBRARY SNAPSHOT.rds [BASELINE.rds]
# Keep snapshots outside the repository. The baseline is devel 940bc897.
args = commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 2:3, dir.exists(args[1]))
library(AlphaSimR, lib.loc=args[1])

# Normalize the intentional additive-field changes in genetic parameter
# results and locus tables: bv -> agv, bvE -> agvE. Require duplicate aliases
# to be identical. Compare public genParam results by name because their field
# order changed during review; sorting still requires identical sets of names
# and values. Native results and locus tables retain strict field ordering
# after the rename. All attributes and numerical values must remain identical.
comparable = function(x){
  if(is.list(x)){
    fields = names(x)
    geneticResult = all(c("gv", "mu", "alpha") %in% fields)
    publicResult = geneticResult && "varA" %in% fields
    locusTable = all(c("freq", "freqE") %in% fields)
    if(geneticResult || locusTable){
      for(pair in list(c("bv", "agv"), c("bvE", "agvE"))){
        positions = match(pair, names(x), nomatch=0L)
        positions = positions[positions > 0L]
        if(length(positions)==2L){
          stopifnot(identical(x[[positions[1]]], x[[positions[2]]]))
        }
        if(length(positions)){
          names(x)[min(positions)] = pair[2]
          if(length(positions)==2L) x = x[-max(positions)]
        }
      }
    }
    if(publicResult){
      stopifnot(!anyDuplicated(names(x)))
      x = x[order(names(x))]
    }
    x = lapply(x, comparable)
  }
  x
}

parameters = function(SP){
  list(traits=SP$traits, names=SP$traitNames,
       varA=SP$varA, varG=SP$varG, varE=SP$varE, lastId=SP$lastId)
}

population = function(pop, SP){
  # Founder-store batch tags deliberately use unseeded randomness. Capture
  # their grouping, stable genome keys and decoded alleles, not the tag IDs.
  if(AlphaSimR:::.isGenomeKeys(pop@geno)){
    list(pop=AlphaSimR:::.decodedPop(pop, list(), SP, 1L)$pop,
         keys=pop@geno$key, batches=match(pop@geno$tag, unique(pop@geno$tag)))
  }else{
    list(pop=pop)
  }
}

measure = function(pop, SP){
  seed = .Random.seed
  split = pop@ploidy == 1L || pop@ploidy %% 2L == 0L
  read = AlphaSimR:::.decodedPop(pop, SP$traits, SP, 1L)
  tables = AlphaSimR:::calcGenParamMulti(read$maps, read$pop, 1L,
                                        locusTables=TRUE, splitImp=split)
  result = list(pop=population(pop, SP), haplotypes=pullSegSiteHaplo(pop, simParam=SP),
                ordinary=genParam(pop, simParam=SP),
                split=tryCatch(genParam(pop, simParam=SP, splitImp=TRUE),
                               error=conditionMessage),
                one=genParam(pop[1], simParam=SP, splitImp=split),
                tables=tables, bv=bv(pop, simParam=SP),
                varA=varA(pop, simParam=SP), genicVarA=genicVarA(pop, simParam=SP),
                selected=population(selectInd(pop, 5, use="bv", simParam=SP), SP),
                indexed=AlphaSimR:::getResponse(pop, 2:1, "bv", simParam=SP),
                custom=AlphaSimR:::getResponse(pop, rowSums, "bv", simParam=SP))
  # The public compatibility alias must remain, even though native results
  # now expose only AGV. Baseline devel predates the canonical public name.
  if("agv" %in% getNamespaceExports("AlphaSimR")){
    for(gp in list(result$ordinary, result$split, result$one)){
      if(is.list(gp)){
        stopifnot(all(c("agv", "bv") %in% names(gp)), identical(gp$agv, gp$bv))
      }
    }
    stopifnot(identical(result$ordinary$agv, agv(pop, simParam=SP)),
              identical(result$ordinary$bv, result$bv))
  }
  stopifnot(identical(.Random.seed, seed))
  result
}

runCase = function(ploidy, storage){
  set.seed(405100L + ploidy)
  founders = quickHaplo(30, 2, 20, ploidy=ploidy)
  SP = SimParam$new(founders, genoStorage=storage)
  SP$nThreads = 1L
  SP$setSexes("yes_sys")
  # The first two traits share loci; the remaining traits exercise the
  # epistatic/imprinting fallback and genotype decoding in both stores.
  SP$addTrait(6, mean=c(2, 4), var=c(1, 2), meanDD=0.3,
              corA=matrix(c(1, 0.5, 0.5, 1), 2))
  SP$addTrait(6, relAA=0.4)
  SP$addTrait(6, meanDD=0.3, varGxE=0.5, varEnv=1)
  if(ploidy %% 2L == 0L){
    SP$addTrait(6, meanDD=0.3, meanID=0.4, varID=0.2)
    SP$addTrait(6, meanDD=0.3, relAA=0.4, meanID=0.4, varID=0.2)
  }
  SP$setVarE(h2=rep(0.01, SP$nTraits))
  pop = newPop(founders, simParam=SP)
  result = list(initialParameters=parameters(SP), founders=measure(pop, SP),
                seedAfterFounders=.Random.seed)
  if(ploidy %% 2L == 0L){
    pop = randCross(pop, 20, nProgeny=2, simParam=SP)
    pop = self(pop, simParam=SP)
    result$descendants = measure(pop, SP)
    result$seedAfterCrossing = .Random.seed
  }
  SP$rescaleTraits(mean=seq_len(SP$nTraits), var=seq_len(SP$nTraits)+1)
  pop = resetPop(pop, simParam=SP)
  result$rescaledParameters = parameters(SP)
  result$rescaled = measure(pop, SP)
  result$finalSeed = .Random.seed
  result
}

snapshot = list()
for(storage in c("dense", "founder")){
  for(ploidy in 1:4){
    label = paste(storage, ploidy, sep="_")
    snapshot[[label]] = runCase(ploidy, storage)
    cat("Captured", label, "\n")
  }
}
saveRDS(snapshot, args[2], version=3)
cat("Saved", normalizePath(args[2]), "\n")
if(length(args)==3){
  baseline = comparable(readRDS(args[3]))
  current = comparable(snapshot)
  stopifnot(identical(names(current), names(baseline)))
  failed = character()
  for(label in names(current)){
    same = identical(current[[label]], baseline[[label]])
    cat(if(same) "IDENTICAL" else "DIFFERENT", label, "\n")
    if(!same){
      failed = c(failed, label)
      print(all.equal(current[[label]], baseline[[label]], tolerance=0))
    }
  }
  if(length(failed)) stop("Legacy output changed: ", paste(failed, collapse=", "))
  stopifnot(identical(current, baseline))
  cat("All eight scenarios preserve every captured value after the explicit field normalization.\n")
}
