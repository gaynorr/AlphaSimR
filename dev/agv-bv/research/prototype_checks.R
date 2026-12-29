# Checks of prototype_merit.R on top of AlphaSimR PR 402.
#
#   R_LIBS=/path/to/library/with/PR402 Rscript --vanilla prototype_checks.R
#
# Run from this directory. Every check() stops on failure. Run as a script,
# it writes the passed checks to results/prototype_checks.txt.

suppressMessages(library(AlphaSimR))
source("prototype_merit.R")
.needPR402()

.checks = new.env()
.checks$log = character()
check = function(ok, what){
  if(!isTRUE(ok)) stop("Check failed: ", what)
  .checks$log = c(.checks$log, what)
  invisible(TRUE)
}
near = function(x, y, tol=1e-9) max(abs(as.numeric(x) - as.numeric(y))) < tol
# TRUE when x differs from zero by one constant per trait (column)
isShift = function(x, tol=1e-9){
  all(apply(as.matrix(x), 2, function(v) diff(range(v)) < tol))
}
fails = function(expr) inherits(try(expr, silent=TRUE), "try-error")

# ============================================================================
# Diploid populations with sexes: founders, two lines selected in opposite
# directions, and their F1 from line A mothers and line B fathers. The
# populations differ in allele frequencies, and in the F1 the maternal and
# paternal alleles do too.
# ============================================================================
set.seed(2026)
fh = quickHaplo(nInd=100, nChr=5, segSites=40)
SP = SimParam$new(fh)
SP$nThreads = 1L
SP$setSexes("yes_sys")
SP$addTraitADI(8, meanDD=0.3, varDD=0.3, meanID=0, varID=1, name="ADI")
SP$addTraitADEI(8, meanDD=0.3, varDD=0.3, relAA=0.5, meanID=0, varID=1,
                name="ADEI")
SP$addTraitAD(8, meanDD=0.4, varDD=0.3, name="AD")
gen0 = newPop(fh, simParam=SP)
line = function(p, top){
  for(g in 1:4){
    fem = selectInd(p, 10, use="gv", sex="F", selectTop=top, simParam=SP)
    mal = selectInd(p, 10, use="gv", sex="M", selectTop=top, simParam=SP)
    p = randCross2(fem, mal, nCrosses=60, simParam=SP)
  }
  p
}
A = line(gen0, TRUE)
B = line(gen0, FALSE)
F1 = randCross2(A[A@sex == "F"], B[B@sex == "M"], nCrosses=60, simParam=SP)

# ---- AGV -------------------------------------------------------------------
check(all(vapply(list(gen0, A, F1), function(p){
  near(agvProto(p, simParam=SP), bv(p, simParam=SP) + id(p, simParam=SP))
}, logical(1))),
"AGV with pop as its own reference population equals PR 402's bv() + id() (A+D+I, A+D+E+I and A+D traits; founders, a selected line, an F1)")

check(near(colMeans(agvProto(A, refPop=A, simParam=SP)), 0) &&
        near(colMeans(agvProto(F1, refPop=F1, simParam=SP)), 0),
"AGV has zero mean in its reference population")

k = c(7, 3, 1)
check(near(agvProto(B[k], refPop=A, simParam=SP),
           agvProto(B, refPop=A, simParam=SP)[k, ]) &&
        near(agvProto(c(A, B), refPop=F1, simParam=SP),
             rbind(agvProto(A, refPop=F1, simParam=SP),
                   agvProto(B, refPop=F1, simParam=SP))),
"With a fixed reference population, subsetting, reordering or merging pop leaves every AGV unchanged")

check(!isShift(agvProto(gen0, refPop=A, simParam=SP) -
                 agvProto(gen0, refPop=B, simParam=SP)),
"Changing the AGV reference population changes fitted effects, not only the zero")

check(max(abs(agvProto(F1, simParam=SP)[, "AD"] -
                bv(F1, simParam=SP)[, "AD"])) > 1e-6,
"In an F1, full AGV differs from bv() even without imprinting effects: maternal and paternal alleles have different average effects")

# ---- GCA and BV ------------------------------------------------------------
check(all(vapply(c("sex", "female", "male", "average"), function(r){
  near(gcaProto(A, role=r, simParam=SP), gca(A, role=r, simParam=SP)) &&
    near(gcaProto(A, mates=B, role=r, simParam=SP),
         gca(A, mates=B, role=r, simParam=SP))
}, logical(1))),
"Defaults reproduce PR 402's gca() for every parental role, with and without mates")

check(near(gcaProto(A, role="female", selfing=FALSE, simParam=SP),
           gca(A, role="female", selfing=FALSE, simParam=SP)),
"selfing=FALSE reproduces PR 402's gca()")

check(near(gcaProto(A, mates=B, role="female", simParam=SP),
           gcaProto(A, matePop=B, role="female", simParam=SP)) &&
        fails(gcaProto(A, mates=B, matePop=B, simParam=SP)) &&
        fails(gcaProto(A, refPop=A[A@sex == "F"], role="sex", simParam=SP)) &&
        fails(bvProto(A, crossPlan=cbind(1, 1), simParam=SP)),
"mates= is an alias of matePop=; supplying both, a reference population without an evaluated sex, or a GCA cross plan other than \"testcross\" is an error")

check(near(bvProto(F1, matePop=B, refPop=A, simParam=SP),
           2*gcaProto(F1, matePop=B, refPop=A, simParam=SP)),
"BV is twice GCA for the same mate and reference populations and role")

gSex = gcaProto(F1, matePop=B, refPop=F1, role="sex", simParam=SP)
check(near(colMeans(gcaProto(F1, matePop=B, refPop=F1, role="female",
                             simParam=SP)), 0) &&
        near(colMeans(gSex[F1@sex == "F", , drop=FALSE]), 0) &&
        near(colMeans(gSex[F1@sex == "M", , drop=FALSE]), 0),
"GCA has zero mean in the reference population, within each sex for role=\"sex\"")

dF = gcaProto(gen0, matePop=B, refPop=A, role="female", simParam=SP) -
  gcaProto(gen0, matePop=B, refPop=F1, role="female", simParam=SP)
dS = gcaProto(gen0, matePop=B, refPop=A, role="sex", simParam=SP) -
  gcaProto(gen0, matePop=B, refPop=F1, role="sex", simParam=SP)
check(isShift(dF) && isShift(dS[gen0@sex == "F", , drop=FALSE]) &&
        isShift(dS[gen0@sex == "M", , drop=FALSE]) &&
        !near(dS[gen0@sex == "F", , drop=FALSE][1, ],
              dS[gen0@sex == "M", , drop=FALSE][1, ]),
"Changing the reference population adds one constant per trait and parental role")

check(!isShift(gcaProto(gen0, matePop=A, refPop=F1, role="female",
                        simParam=SP) -
                 gcaProto(gen0, matePop=B, refPop=F1, role="female",
                          simParam=SP)),
"Changing the mate population changes more than the zero")

k = c(9, 2, 5)
check(near(gcaProto(A[k], matePop=B, refPop=F1, simParam=SP),
           gcaProto(A, matePop=B, refPop=F1, simParam=SP)[k, ]) &&
        near(gcaProto(c(A, B), matePop=F1, refPop=F1, simParam=SP),
             rbind(gcaProto(A, matePop=F1, refPop=F1, simParam=SP),
                   gcaProto(B, matePop=F1, refPop=F1, simParam=SP))),
"With fixed mate and reference populations, subsetting, reordering or merging pop leaves every GCA unchanged")

check(!near(gcaProto(A[1:10], role="female", simParam=SP),
            gcaProto(A, role="female", simParam=SP)[1:10, ]) &&
        !near(gca(A[1:10], role="female", simParam=SP),
              gca(A, role="female", simParam=SP)[1:10, ]) &&
        !near(bv(A[1:10], simParam=SP), bv(A, simParam=SP)[1:10, ]),
"With the defaults, as with PR 402's gca() and bv(), subsetting pop changes the values")

gf = gcaProto(gen0, matePop=B, refPop=F1, role="female", simParam=SP)
gm = gcaProto(gen0, matePop=B, refPop=F1, role="male", simParam=SP)
ga = gcaProto(gen0, matePop=B, refPop=F1, role="average", simParam=SP)
check(!near(gf[, "ADI"], gm[, "ADI"], 1e-3) &&
        near(gf[, "AD"], gm[, "AD"]) && near(ga, (gf + gm)/2),
"Imprinting separates female and male GCAs; without imprinting or epistasis they coincide; the average role is their mean")

# Closed form for a diploid A+D+I trait, in AlphaSimR's codings
tr = SP$traits[[1]]
x = pullQtlGeno(F1, trait=1, simParam=SP)
pM = colMeans(pullQtlGeno(B, trait=1, simParam=SP))/2
pR = colMeans(pullQtlGeno(A, trait=1, simParam=SP))/2
slope = tr@addEff + tr@domEff*(1 - 2*pM)
xc = sweep(x, 2, 2*pR)
check(near(bvProto(F1, matePop=B, refPop=A, role="female",
                   simParam=SP)[, "ADI"], xc %*% (slope - tr@impEff)) &&
        near(bvProto(F1, matePop=B, refPop=A, role="male",
                     simParam=SP)[, "ADI"], xc %*% (slope + tr@impEff)),
"Diploid A+D+I: female and male BVs are the sum over loci of (x - 2p_R){a + d(1 - 2p_M) -/+ i}, with p_M from matePop and p_R from refPop")

# A simulated progeny test with AlphaSimR's own meiosis, for the A+D+I trait:
# each candidate and each member of the reference population is crossed to
# every mate, in the given role, with nProgeny progeny per cross.
oracle = function(cand, mates, ref, role, nProgeny=200L){
  progenyMeans = function(x){
    plan = cbind(rep(seq_len(x@nInd), each=mates@nInd),
                 rep(seq_len(mates@nInd), times=x@nInd))
    if(role == "female"){
      prog = makeCross2(x, mates, crossPlan=plan, nProgeny=nProgeny,
                        simParam=SP)
      who = match(prog@mother, x@id)
    }else{
      prog = makeCross2(mates, x, crossPlan=plan[, 2:1], nProgeny=nProgeny,
                        simParam=SP)
      who = match(prog@father, x@id)
    }
    g = gv(prog)[, "ADI"]
    list(mean=as.numeric(tapply(g, who, mean)),
         var=as.numeric(tapply(g, who, var))/(length(g)/x@nInd))
  }
  pc = progenyMeans(cand)
  pr = progenyMeans(ref)
  list(gca=pc$mean - mean(pr$mean),
       se=sqrt(pc$var + sum(pr$var)/length(pr$var)^2))
}
rmse = function(x, y) sqrt(mean((x - y)^2))
cand = gen0[1:12]; mates = B[1:12]; ref = F1[1:12]
ok = TRUE
for(r in c("female", "male")){
  o = oracle(cand, mates, ref, r)
  exact = gcaProto(cand, matePop=mates, refPop=ref, role=r,
                   simParam=SP)[, "ADI"]
  other = gcaProto(cand, matePop=mates, refPop=ref,
                   role=setdiff(c("female", "male"), r), simParam=SP)[, "ADI"]
  ok = ok && max(abs(o$gca - exact)/o$se) < 4 &&
    rmse(o$gca, exact) < rmse(o$gca, other)
}
check(ok,
"GCA matches a simulated progeny test with AlphaSimR's meiosis in each parental role, and not in the other role")

# ---- SCA -------------------------------------------------------------------
Fe = A[1:10]; Ma = B[1:10]
refF = F1[F1@sex == "F"]; refM = gen0[gen0@sex == "M"]
check(near(scaProto(Fe, Ma, simParam=SP), sca(Fe, Ma, simParam=SP)) &&
        near(scaProto(A[1:8], A[1:8], simParam=SP),
             sca(A[1:8], A[1:8], simParam=SP)),
"Default reference populations reproduce PR 402's sca(), selves included")

G = scaProto(Fe, Ma, center=FALSE, simParam=SP)
S = scaProto(Fe, Ma, refPop=list(female=refF, male=refM), simParam=SP)
gF = gcaProto(Fe, matePop=refM, refPop=refF, role="female", simParam=SP)
gM = gcaProto(Ma, matePop=refF, refPop=refM, role="male", simParam=SP)
mu = colMeans(gca(refF, mates=refM, role="female", center=FALSE, simParam=SP))
i = rep(seq_len(Fe@nInd), each=Ma@nInd)
j = rep(seq_len(Ma@nInd), Fe@nInd)
check(near(sweep(gF[i, ] + gM[j, ] + S, 2, mu, "+"), G),
"With separate reference populations, mean + female GCA + male GCA + SCA reconstructs every cross value G(i,j)")

# Largest row or column mean of testcross-ordered SCAs (males vary fastest)
maxMargin = function(S, nF, nM){
  max(vapply(seq_len(ncol(S)), function(t){
    m = matrix(S[, t], nrow=nF, ncol=nM, byrow=TRUE)
    max(abs(c(rowMeans(m), colMeans(m))))
  }, numeric(1)))
}
Sref = scaProto(refF, refM, refPop=list(female=refF, male=refM), simParam=SP)
check(maxMargin(Sref, refF@nInd, refM@nInd) < 1e-9,
"SCA has zero margins over the reference factorial")

check(near(scaProto(Fe, Ma, refPop=F1, simParam=SP),
           scaProto(Fe, Ma, refPop=list(female=F1, male=F1), simParam=SP)),
"A single refPop serves as both the female and the male reference population")

cpPos = cbind(c(3, 1, 7), c(2, 2, 9))
cpId = cbind(Fe@id[cpPos[, 1]], Ma@id[cpPos[, 2]])
rows = (cpPos[, 1] - 1)*Ma@nInd + cpPos[, 2]
Ssel = scaProto(Fe, Ma, crossPlan=cpPos, refPop=list(female=refF, male=refM),
                simParam=SP)
check(near(Ssel, S[rows, ]) && identical(rownames(Ssel), rownames(S)[rows]) &&
        near(scaProto(Fe, Ma, crossPlan=cpId,
                      refPop=list(female=refF, male=refM), simParam=SP), Ssel),
"crossPlan, by position or by ID, selects crosses without changing their SCA")

check(near(scaProto(Fe[c(5, 2)], Ma[c(9, 4)],
                    refPop=list(female=refF, male=refM), simParam=SP),
           S[c((5 - 1)*10 + c(9, 4), (2 - 1)*10 + c(9, 4)), ]),
"With fixed reference populations, each cross's SCA ignores which other crosses are evaluated")

check(!isShift(S - scaProto(Fe, Ma, simParam=SP)),
"Changing the SCA reference populations need not add one constant")

# ============================================================================
# Tetraploid
# ============================================================================
fh4 = quickHaplo(nInd=60, nChr=3, segSites=30, ploidy=4L)
SP4 = SimParam$new(fh4)
SP4$nThreads = 1L
SP4$addTraitADI(6, meanDD=0.5, varDD=0.3, meanID=0, varID=1, name="ADI4")
SP4$addTraitADEI(6, meanDD=0.5, varDD=0.3, relAA=0.5, meanID=0, varID=1,
                 name="ADEI4")
t0 = newPop(fh4, simParam=SP4)
t1 = randCross(t0, 60, simParam=SP4)
F4 = t1[1:8]; M4 = t0[1:8]; R4f = t1[9:30]; R4m = t0[31:60]
G4 = scaProto(F4, M4, center=FALSE, simParam=SP4)
S4 = scaProto(F4, M4, refPop=list(female=R4f, male=R4m), simParam=SP4)
gF4 = gcaProto(F4, matePop=R4m, refPop=R4f, role="female", simParam=SP4)
gM4 = gcaProto(M4, matePop=R4f, refPop=R4m, role="male", simParam=SP4)
mu4 = colMeans(gca(R4f, mates=R4m, role="female", center=FALSE, simParam=SP4))
i4 = rep(1:8, each=8)
j4 = rep(1:8, 8)
check(near(agvProto(t1, simParam=SP4),
           bv(t1, simParam=SP4) + id(t1, simParam=SP4)) &&
        near(gcaProto(t1, mates=t0, role="female", simParam=SP4),
             gca(t1, mates=t0, role="female", simParam=SP4)) &&
        near(scaProto(F4, M4, simParam=SP4), sca(F4, M4, simParam=SP4)) &&
        near(sweep(gF4[i4, ] + gM4[j4, ] + S4, 2, mu4, "+"), G4),
"Tetraploid A+D+I and A+D+E+I: AGV equals bv() + id(), defaults reproduce gca() and sca(), and the SCA reconstruction holds")

# ----------------------------------------------------------------------------
version = as.character(packageVersion("AlphaSimR"))
cat(sprintf("%d checks passed (AlphaSimR %s)\n", length(.checks$log), version))
if(sys.nframe() == 0L){
  dir.create("results", showWarnings=FALSE)
  writeLines(c(sprintf("%d checks passed with AlphaSimR %s",
                       length(.checks$log), version),
               paste("-", .checks$log)),
             "results/prototype_checks.txt")
}
