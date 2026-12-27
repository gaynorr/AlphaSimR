# Total-dosage AGV and the parental-origin extension

**Decision, 2026-12-25:** `agv()` will use total allele dosage and preserve the
calculation currently called `bv()`. `varA()` and its calibration remain tied
to that component. A separate parental-origin option is possible future work,
not part of the agreed initial API. No implementation has changed.

This note preserves the distinction with López-Carbonell et al. (2026), checked
against manuscript source `60d82cb` and AlphaSimR `devel` at `940bc897`.

## Two additive projections of an individual's own GV

At one diploid locus, let M and P be maternal and paternal 0/1 dosages,
X=M+P the total dosage, Z=P-M the origin contrast, and H indicate heterozygosity.
With the paper's sign convention, apart from a constant intercept:

    G = a*(X-1) + d*H + i*Z

The chosen total-dosage AGV is the centered regression on X:

    A_total = alpha_X*(X-E[X])
    alpha_X = a + d*Cov(X,H)/Var(X) + i*Cov(X,Z)/Var(X).

The response includes the full GV, including imprinting. Imprinting therefore
contributes whenever it covaries with total dosage. Its slope contribution is
zero when Cov(X,Z)=0, including equally frequent reciprocal heterozygotes.
One coefficient on X cannot distinguish M/P=0/1 from M/P=1/0.

The preprint's imprinting extension instead fits M and P jointly:

    A_origin = alpha_M*(M-E[M]) + alpha_P*(P-E[P]).

Total dosage constrains alpha_M=alpha_P; the origin-specific fit relaxes that
constraint. Under random union with the same allele frequency p in both
origins, q=1-p:

    alpha_M = a + d*(q-p) - i
    alpha_P = a + d*(q-p) + i
    A_origin = [a+d*(q-p)]*(X-2*p) + i*(P-M).

The plus/minus i terms attach to different inherited alleles. This is the
paper's explicit joint-regression definition (`Main.tex`, near lines 719 and
764), not an algebraic inconsistency. “Regress on allele dosage” must specify
which predictors are meant.

## Why current `bv() + id()` gives the origin-specific fit

AlphaSimR residualizes the origin contrast against total dosage, then fits it:

    S = (Z-E[Z]) - Cov(X,Z)/Var(X)*(X-E[X])
    ID = Cov(G,S)/Var(S) * S.

For a matched single-locus reference, A_total+ID is the joint projection on X
and Z, equivalently M and P. `averageEffect` and `ImpDeviation` in
`src/calcGenParam.cpp` implement these steps, with zero-variance cases handled
separately. After the rename, the corresponding sum will be `agv() + id()`.

ID is not generally the raw imprinting contribution i*Z: dominance and the
reference distribution can contribute too. It adds the remaining linear
origin information without counting the total-dosage projection twice.
At one locus in the reference, A_total and ID are orthogonal.

The package sums locuswise projections using its independent-locus reference
convention. Neither component nor their sum is an unrestricted empirical
multilocus regression under arbitrary linkage disequilibrium. Likewise,
`varA + varI` is not a universal formula for the observed variance of their
sum across loci or in another target population; covariance must be included.

## Example: the paper's Table C2

For a=1, d=0.75, i=0.5, p=0.6 and Hardy-Weinberg frequencies:

| Maternal/paternal | Total AGV: current `bv()` | `id()` | Paper's origin-specific AGV |
| --- | ---: | ---: | ---: |
| 0/0 | -1.02 | 0.00 | -1.02 |
| 0/1 | -0.17 | 0.50 | 0.33 |
| 1/0 | -0.17 | -0.50 | -0.67 |
| 1/1 | 0.68 | 0.00 | 0.68 |

The agreed `agv()` will return the first numeric column, not the sum. The paper
requires the last column because it permits different origin coefficients.

Both remain own-value quantities. Inherited origin is distinct from future
parental role. For example, with a=1, d=0, i=0.5 and both origin frequencies
0.5, reciprocal heterozygotes have origin-specific AGVs +0.5 and -0.5, but
both have centered BV zero within either role when mates have frequency 0.5.
Their maternal-role BVs are 0.5*(X-1), paternal-role BVs 1.5*(X-1), and GCAs
half those values. A richer own-value fit does not replace BV or GCA.

## Example: different origins without imprinting

Let a=1, d=1, i=0. Form the reference by independent union of gametes with
maternal allele frequency 0.2 and paternal allele frequency 0.8.

| Maternal/paternal | Reference frequency | GV | Total AGV | Origin-specific AGV |
| --- | ---: | ---: | ---: | ---: |
| 0/0 | 0.16 | -1 | -1 | -1.36 |
| 0/1 | 0.64 | 1 | 0 | 0.24 |
| 1/0 | 0.04 | 1 | 0 | -0.96 |
| 1/1 | 0.16 | 1 | 1 | 0.64 |

The total slope is 1; the origin slopes are 0.4 and 1.6. Each origin's
substitution is averaged over a different distribution of the other allele.
Equal-GV reciprocal heterozygotes therefore receive different origin-specific
components. Their residual deviations compensate; no biological imprinting
has been introduced.

AGV variance is 0.32 for total dosage and 0.4352 for separate origins. Weighted
residual mean square falls from 0.2176 to 0.1024. The larger model improves the
fit in this reference, but that does not establish better prediction in a
new population or of progeny. The distinction can matter even at i=0, so an
API must not switch predictor spaces automatically when imprinting is added.

## Why total dosage is the initial AlphaSimR contract

| Consideration | Total dosage | Separate origins |
| --- | --- | --- |
| Existing behavior | Preserves current `bv()`, decomposition and calibration | Changes values and corresponding additive variance in affected populations |
| Paper alignment | Matches the total-dosage formulation | Matches its imprinting extension |
| Marker models | Same predictor type as ordinary dosage-based models; no guarantee of identical fitted effects | Matching predictor space generally needs origin-specific inputs |
| Origin coding | No origin predictor; imprinted GV itself still needs meaningful origin coding | Requires consistent biological origins in reference and evaluated individuals |
| Founder/imported haplotypes | Avoids fitting an extra contrast to arbitrary ordering | Can interpret arbitrary ordering as a biological origin distinction |
| Progeny performance | Remains separate from BV/GCA | Also remains separate from BV/GCA |

A future origin-specific API would need a matched variance interface and an
explicit decomposition contract. `splitImp` currently separates ID from the
residual without changing the total-dosage component; it should not silently
change AGV's definition. Any change to `h2` or calibration needs separate review.

## Later `refPop` and evidence

Fit effects and centering in `refPop`, then evaluate targets without refitting.
For any future origin-specific extension, use the same M/P convention and
reference for both components. `agv(pop, refPop=R) + id(pop)` would mix
references if `id()` still fitted in pop.

A homozygous reference has M=P: total dosage can vary while separate origin
effects are unidentified for extrapolation to heterozygotes. A zero convention
does not mean the missing contrast was identified. A reference with fixed
total dosage similarly needs a policy for its unidentified total-dosage slope.

The numerical examples were checked on 2026-12-25 with independent base-R
weighted regressions; the simple imprinting BVs were checked by progeny
enumeration. With a=1, d=0.75 and reference frequencies
(0.45, 0.30, 0.10, 0.15), adding i=0.5 changed the total slope from
1.176471 to 1.235294.
These were algebra checks, not a new package build or test run. Existing
[devel checks](research/devel_checks.R) reproduce the paper's tables. The
historical [prototype](research/prototype_merit.R) returns the origin-specific
sum; its `agvProto()` is not the agreed new `agv()`.
