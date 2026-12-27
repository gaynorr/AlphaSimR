# AGV, BV, GCA and reference populations: working plan

Updated 2026-12-25. This is the implementation plan for issue #405 on branch
`agv_bv_refPop`, based on `devel` at `940bc897`. Work in
`AlphaSimR-wt-bv_across_pops`; this bundle lives in `dev/agv-bv/`.
A fresh fetch on 2026-12-25 confirmed that this base still matches `devel`.
The older `QG-vignette_AGV_polish` worktree has been removed after preserving
its useful vignette edits here and its original dirty file in a backup; its
branch remains. See the [workspace README](README.md) for the backup and
planned cleanup of these temporary collaboration files.

Implement one reviewable checkpoint at a time. Gregor authorized checkpoints
1–2, which are now implemented and awaiting review. They add `agv()` and make
AGV naming canonical in `genParam()` and its internal calculations while
preserving the legacy BV interfaces and results. They do not implement new
`use=` selectors, the `est()` family, a new meaning of `bv()`, warnings or
`refPop`. The prior QuanGen, bibliography and NEWS edits remain for review.
Gregor subsequently authorized the comparison article and its cross-links
from checkpoint 3; these are now implemented for review as described below.
See [implementation review](IMPLEMENTATION_REVIEW.md) for the current patch
and validation status. Do not continue to later checkpoints without review.

## Agreed direction

- **`agv()` uses total allele dosage.** Gregor confirmed this on 2026-12-25.
  It preserves current `bv()` calculations, centering, names, dimensions,
  supported cases and imprinting convention. GV includes imprinting before
  projection; the result includes any imprinting contribution explained by
  total dosage. Do not switch predictor spaces automatically for imprinted
  traits. A parental-origin option is outside the initial implementation.
- **Keep `agv()`, `bv()` and `gca()` as distinct public functions.** New BV is
  twice centered GCA, with matching mates, parental role and meiosis settings.
  Its switch occurs after the unchanged AGV interface is available.
- **Keep the decomposition additive.** `varA()` and existing `h2` calibration
  continue to describe total-dosage AGV. Neither becomes a variance of BV.
- **Use `est()`, `setEst()`, `meanEst()` and `varEst()`.** Retain the EBV names
  through compatibility wrappers and one physical `Pop@ebv` matrix. The store
  can contain different estimated quantities; its name does not identify a
  model's target. A physical slot rename is optional separate work.
- **Give BV and GCA their own summaries:** `meanB()`, `varB()`, `meanGCA()`
  and `varGCA()`. Exact signatures and release timing remain for review.
  `meanA()` is a candidate whose timing remains open, especially before `refPop`.
- **Handle `refPop` as a separate follow-up issue.** It must distinguish the
  evaluated individuals, the reference and the mates. Do not fold it into the
  first rename patch.

The [compatibility proposal](COMPATIBILITY_and_prediction_API_proposal.md)
owns the migration details. The [theory note](AGV_imprinting_definition_note.md)
preserves the total-dosage versus parental-origin distinction and examples.
The [#405 draft](ISSUE_405_draft.md) and [refPop draft](ISSUE_refPop_draft.md)
are for manual submission; no posting is authorized by this plan.

## Scientific contract

| Quantity | API after transition | Meaning |
| --- | --- | --- |
| Total-dosage AGV | `agv(pop)` | Own GV projected onto total dosage using the existing locuswise reference convention |
| Origin-specific additive fit | `agv(pop) + id(pop)` | Joint maternal/paternal fit in the paper's matched one-locus comparison; retained as theory, not the default AGV |
| BV | `bv(pop, mates=, role=)` | Twice centered expected progeny deviation for the specified mating settings |
| GCA | `gca(pop, mates=, role=)` | Same progeny quantity on half the BV scale |
| SCA | `sca(females, males)` | Cross-specific deviation with the stated factorial/reference conventions |
| Estimated values | `est(pop)` | Stored model/user results; inspect model, response, scale and reference to interpret them |

The paper is [López-Carbonell et al. (2026)](https://doi.org/10.64898/2026.11.23.767970),
manuscript source `60d82cb`. Its imprinting extension uses separate maternal
and paternal predictors. That is a different predictor space, not evidence
that total-dosage AGV omits imprinting from GV. The package combines locuswise
projections under its independent-locus reference convention; neither fit
should be called an unrestricted empirical multilocus regression under LD.
With `splitImp=TRUE`, ID is separate; default DD already includes it, so adding
ID to the default decomposition would count it twice.

For diploids without epistasis, twice GCA matches the paper's linear
progeny-regression BV under matching baselines. With epistasis or polyploid
dominance, expected progeny merit need not be linear in dosage. The planned
API uses twice centered expected progeny merit in all supported cases;
document that extension rather than claiming universal equivalence to a
linear regression coefficient.

With `role="sex"`, GCA/BV center females and males separately. Consequently,
AGV and BV can differ by sex-specific constants even for purely additive
traits. Within-sex rankings may agree while cross-sex comparisons and pooled
correlations differ. With dominance, effects also depend on the reference and
mates. In a diploid locus without imprinting, the total-dosage AGV slope is
`a + d*(q-p)*(1-F)/(1+F)` when dosage varies; the own-mates BV slope is
`a + d*(q-p)`. Fully inbred lines are a useful counterexample: their AGV slope
is `a` while dominance can change their BV.

Use the genotypic and additive value terminology of
[Endelman and Dawson (2026)](https://academic.oup.com/g3journal/article/16/8/jkag139/8712880):
distinguish substitution effects `alpha` from diploid homozygote parameter `a`
and heterozygote parameter `d`; review polyploids in their own parameterization.
Do not mechanically rename `addEff`, `gv_a` or historical EBV terminology in
method descriptions. The neutral estimate store does not change a fitted
model's target, which depends on its predictors, records and assumptions.

## Review checkpoints

### 1. Add unchanged AGV access

**Implemented; awaiting review.** `agv(pop, simParam=NULL, nThreads=NULL)`
uses the current total-dosage additive component and does not depend on
`bv()`. The existing `bv()` calculation is retained. The patch includes
`R/popSummary.R`, generated export/help, `_pkgdown.yml`, NEWS and focused tests.
Acceptance checks cover names, shapes, supported traits/ploidies, centering
and exact numerical equivalence without changing arithmetic or RNG behavior.
The imprinting examples distinguish total AGV from the additional origin
component; Table C2 uses their sum under its matched reference convention.

### 2. Make AGV canonical in the decomposition

**Implemented; awaiting review.** `genParam()$agv` is the canonical additive
component. Following review, `$agv` occupies the additive-component entry
and `$bv` is appended as an identical R-level compatibility alias. Named `$bv`
access still works; code relying on its old numeric position must use a name.
This avoids the silent `NULL` that removing a public list field would cause.
After the later BV switch, its help must explain why legacy
`genParam()$bv` and the function `bv()` differ.

The R/C++ calculations, locus tables, trait calibration and internal consumers
use AGV names without changing arithmetic or accumulation order. Compiled
results contain only `agv` and, in locus tables, `agvE`; the compatibility
alias belongs only to the public R result. The former C++ `bvE` is now `agvE`:
a Hardy-Weinberg AGV used for genic additive variance. AGV does not
absorb ID, and `varA()` and heritability calibration retain their definitions.
The [implementation review](IMPLEMENTATION_REVIEW.md) records verification
and any checks still needed.

### 3. Update terminology and teaching examples

Review the existing QuanGen port, then work through Roxygen, classes, traits,
C++ comments, tests and articles in small batches. Prioritize `QuanGen`,
`traits`, `Imprinting`, `CombiningAbility`, `CustomTraits`, `GenomicSelection`
and `PedigreeBLUP`. Existing inventory counts are review aids, not a blind
replacement list. Keep each intermediate version accurate about current APIs.

#### Comparison article: AGV, BV and GCA

**Implemented; awaiting review.** Gregor authorized the article and links on
2026-12-25. [Additive genetic values, breeding values and combining ability](../../vignettes/articles/AGV_BV_GCA.Rmd)
is a permanent teaching deliverable
for checkpoint 3, with its BV migration section finalized at checkpoint 6.
It should help readers choose the quantity appropriate to their simulation.

The article has a definition table covering own versus progeny performance,
reference, mates, parental role, centering and scale, followed by small
executable examples:

- Matched additive/HWE cases where AGV equals twice centered GCA, with the
  required reference, mating and centering assumptions stated explicitly.
- Dominance in an inbred or other non-HWE population, showing why AGV and
  progeny-based BV differ; then change mates while keeping candidates fixed.
- Sex-specific centering and a compact imprinting example. Distinguish
  total-dosage AGV from the additional parental-origin fit without changing
  the agreed `agv()` definition.
- Consequences for rankings and variances: `varA()` continues to describe
  AGV, while progeny-based BV has four times the GCA variance under matching
  settings. Use available summaries rather than assuming future APIs exist.
- Migration of an older script from `bv()` to `agv()` when its intended
  quantity is own-performance AGV. Before the BV switch, demonstrate
  progeny-based BV explicitly as `2*gca(..., center=TRUE)` and explain that
  the current `bv()` still equals `agv()`; after the switch, use `bv()` and
  verify its equality with twice GCA. Keep `est()` and `refPop` extensions
  for their separate phases.

Keep detailed decomposition theory in QuanGen, factorial GCA/SCA and trial
estimation in CombiningAbility, and extended origin effects in Imprinting.
Cite Endelman and Dawson for terminology and López-Carbonell et al. for the
AGV/BV distinction, with the total-dosage versus parent-specific qualification.
Use analytical expected values as checks, not only agreement between wrappers.

The article patch adds these links:

| Source | Link location |
| --- | --- |
| `vignettes/articles/QuanGen.Rmd` | Introduction/reading guide and the AGV versus progeny-performance discussion |
| `vignettes/articles/CombiningAbility.Rmd` | Introduction/reading guide and the comparison with individual genetic-value decomposition |
| `R/popSummary.R`: `agv()` and `bv()` | Details/article guidance and see-also references |
| `R/hybrids.R`: `gca()` | Breeding-value discussion and see-also references |

The comparison article links back to the existing articles. CombiningAbility
and `gca()` help now use AGV for the own-value component and state the current
legacy `bv()` behavior. Validation covers pinned roxygen generation, executable
examples, pkgdown article navigation and rendered cross-links; see the
[implementation review](IMPLEMENTATION_REVIEW.md#comparison-article-and-links).
The remaining terminology pass and later runtime checkpoints remain separate.

Specific passages needing scientific review:

- Accuracy examples `cor(ebv(...), bv(...))`: `cor(est(...), agv(...))` preserves
  the current calculation; comparison with new BV needs explicit mating/role
  settings and a model-target explanation.
- `Imprinting` selection contrasts currently compare `use="bv"` with GCA;
  the old side becomes `use="agv"`. Its equivalence table and `gca()` help
  must describe when AGV agrees with twice GCA.
- `varA()` and QuanGen variance examples keep the additive meaning.
  CombiningAbility comparisons involving hybrid `bv()` also need AGV wording.
- Keep historical NEWS intact. Update development release notes and regenerate
  help with the pinned roxygen version; execute article examples separately
  because `R CMD check` does not build `vignettes/articles/`.

### 4. Propagate `use="agv"` and `use="est"`

Add both names together. Preserve old `use="bv"` behavior until the BV switch
and keep `use="ebv"` as a compatible estimate-store alias. Audit all consumers,
including selection, model training, exports, summaries and custom responses;
some bypass `getResponse()`.

| Consumer | Required handling |
| --- | --- |
| `getResponse()` and ordinary/family selection | Explicit new names, legacy behavior, later BV mating arguments and warning coverage |
| `selectPop()` / `selectMultiPop()` | Continue refusing within-population-centered AGV until a common reference is supported |
| `parentAverage()` / `mendelianSampling()` | Translate `est` to `@ebv`; retain restrictions on AGV/BV pending refPop and inheritance contracts |
| `calcGCA()` | Add `est` where the estimate store is supported |
| `setPhenoGCA()` / `setPhenoProgTest()` | Currently use GV/phenotype; no automatic AGV/est addition |

Consider a shared internal resolver. Before switching `use="bv"`, ensure
`mates`, `role` and `selfing` are forwarded or explicitly rejected with a
callable-response alternative; they must not be silently ignored. A one-sex
population needs supplied mates for reproductive BV. Training on role-specific
BVs requires an intentional target; do not assume it is equivalent to training
on total AGV. Fixed references alone do not establish a half-parent
transmission identity under epistasis or polyploid dominance.

### 5. Introduce the estimate family and adapters

Introduce `est`, `setEst`, `meanEst`, `varEst` and `use="est"` before or with
the first migration release. Preserve the EBV interfaces' argument order,
defaults, column names, supported classes, append/replace and `onlyValues`
behavior. `HybridPop` has no estimate matrix; correct misleading help without
adding support as part of a rename. Retain the single `Pop@ebv` matrix.

Review new quantity selectors separately from the pure naming bridge.
`setEBV(value="bv")` must retain its historical model-specific meaning through
an adapter if canonical `setEst(value="bv")` gains reproductive meaning.
Genomic additive/dominance effects and pedigree solutions need different
support contracts. Keep `targetPop` for now; it combines different roles
across prediction paths and cannot simply be renamed `refPop`.

Document that training records and models determine what fitted effects
estimate. `varEst()` describes variation of the stored estimates, not their
estimation-error variance or necessarily the variance of the true target.
Retain model-solution slots and review metadata or a validated `est<-`
accessor separately. Details and acceptance checks live in the compatibility
proposal rather than being repeated here.

### 6. Switch BV after migration decisions are agreed

Proposed signature preserves the current three positional arguments:

```r
bv(pop, simParam=NULL, nThreads=NULL, mates=NULL,
   role=c("sex", "female", "male", "average"), selfing=TRUE)
```

Delegate to centered GCA. Review names/defaults before release, including
sex-specific centering, average-role hermaphrodites, explicit roles for mixed
sex codes, missing mates and odd-ploidy restrictions. `selfing=TRUE` differs
from the current `randCross()` default. Guide positional mate mistakes toward
`mates=` rather than silently changing argument order.

Apply the coordinated `use="bv"` transition and migration warning. The
proposed `SP$switchOffBvWarning(TRUE/FALSE)` changes messages only; exact
control, frequency, lifecycle and release schedule remain open in the
compatibility proposal. No global R option or numerical switch is intended.

Verify `BV=2*GCA`, but use independent analytical evidence as well: Tables C1
and C2, matched diploid slopes, non-HWE/inbred examples, and the paper's Price
identity under its assumptions. Reuse sex-map, epistasis, imprinting and
quadrivalent tests. Move tests and examples asserting old `bv()` semantics
to `agv()`. Check warning toggles leave values, selected IDs and RNG unchanged.
Finalize the comparison article's migration examples and linked help for the
new `bv()` meaning in this same checkpoint.

### 7. Add BV/GCA summaries

The mean functions return one value per trait; variance functions return
named population covariance matrices with divisor n. Use the arguments of
the quantity summarized, including mates, role and selfing. Proposed
`meanGCA()` retains `center=TRUE` plus an uncentered option; `varGCA()` always
summarizes centered GCA. Initially match the underlying functions' `Pop`
support; use `calcPopValue()` for explicit mapping over a `MultiPop`.

For matching settings, `varB=4*varGCA`; pooled sex-centered results weight
within-sex covariance by candidate counts. Centered means are zero while
candidates are their own reference. `meanGCA(center=FALSE)` gives expected
progeny means. Agree whether `meanA()` and `meanB()` ship before `refPop` or
wait for useful nonzero reference contrasts. GCA summaries can precede the
BV switch; BV summaries must accompany the new meaning. These new names need
not emit a legacy-BV migration warning.

For a complete equally weighted factorial and matching baselines, female
GCA variance + male GCA variance + SCA variance reconstruct cross variance.
Do not generalize this to arbitrary crossing plans. Keep `varSCA()` outside
initial scope. Update manual summaries in CombiningAbility, Imprinting and
`gca()` examples; check means/covariances, names and independent cross values.

### 8. Integrate and finish #405

Run the relevant tests at each checkpoint, then package check, coverage of
changed behavior, documentation consistency and executable article checks.
Check thread independence and seeded reproducibility where affected; if C++
changes, follow repository sanitizer/valgrind requirements. Record platform
limitations rather than claiming unrun checks passed. Bump the development
version once when preparing the PR, based on then-current `devel`.

A two-release transition is recommended but not agreed: first ship unchanged
AGV plus the estimate family and notice; later switch BV. GCA summaries can
ship first, BV summaries with the switch. Do not merge the switched behavior
into a release intended to provide only the migration bridge.

## Separate refPop phase

The [follow-up draft](ISSUE_refPop_draft.md) carries the detailed contract:
fit AGV effects and centering in the reference; keep mates and future parental
role distinct for BV/GCA; specify SCA reference margins; and preserve values
when the same candidates are subset, reordered or evaluated in batches.
Address fixed/singular reference loci, self-exclusion, sex-specific baselines,
selection, summaries, prediction and the open parent-average questions from
[#291](https://github.com/gaynorr/AlphaSimR/issues/291).

The older prototype's AGV is origin-specific. Its total-dosage component is
useful evidence for the selected definition; do not reuse the whole sum as
`agv()`. The existing `setEBV` target-population calculation provides another
check for supported additive/dominance models. Origin-specific AGV options,
reference caching, allele-frequency shorthand, arbitrary GCA cross plans and
new SCA summary interfaces remain separate decisions.

## Evidence and validation status

Current checkpoint results and limitations belong in the
[implementation review](IMPLEMENTATION_REVIEW.md). The records below predate
this implementation and must not be treated as validation of its changes:

- [devel_checks.R](research/devel_checks.R) and its [stored report](research/results/devel_checks.txt):
  35 checks recorded at `940bc897`, including Tables C1/C2, role/scaling and
  model examples. Origin-specific comparisons explicitly use total AGV + ID.
- December prototypes: 25 checks plus 30 example checks passed on an adapted
  copy at `940bc897` on 2026-12-24. Archived source/results retain the PR 402
  APIs and definition; see [research README](research/README.md).
- Scratch-library baseline recorded 2026-12-24: OpenMP build; 1,058 tests in
  50 files, no failures; seven x86-64 seeded-result tests skipped on this Mac.
  Confirm those seeded results in suitable CI.
- QuanGen port: recorded clean diff check, unchanged 158 parsed R expressions
  and 20 chunk headers, and rendering against a `940bc897` build with links
  and citations resolved.
- These historical checks preceded package checking and coverage for the
  implementation. Current results, tool versions and the remaining sanitizer/
  valgrind requirements are recorded in the [implementation review](IMPLEMENTATION_REVIEW.md).

The full pre-consolidation planning snapshot is retained under `archive/`.
