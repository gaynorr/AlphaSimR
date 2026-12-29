# Distinguish AGV and BV: add agv(), define bv() as 2*gca(), and update terminology

@gaynorr I thought about this a bit more and the AGV/BV split will lead to some additional downstream decisions that we would best do in a consistent way with clear terminology, but also ensure backwards compatibility, where this is possible. It's tricky and I am getting a bit lost in the many details and angles, so I am sharing this as a step on this path not as the finalised proposal. Below are some notes from Codex, Claude, and me.

I propose expanding this issue from documentation alone to a coordinated API
and terminology change, implemented in small steps with review between them.
Our choice for `agv()` is now **total allele dosage**, preserving today's
`bv()` calculation. Then `bv()` would become twice centered GCA, for specified
mates and parental role. Estimated values would move from `ebv` to `est` in
the same transition, while their old interfaces keep working.

**Working-copy status (2026-12-25):** the first two steps below are implemented
and awaiting Gregor's review: unchanged `agv()` and canonical AGV names in the
decomposition, retaining the legacy BV aliases and results. New `use=` names,
`est()` and the BV meaning change remain deferred. This table describes the
full transition, not changes all included in the current patch. See
[implementation review](IMPLEMENTATION_REVIEW.md) for its validation status.
The separately authorized AGV/BV/GCA comparison article and its cross-links
from step 3 are also implemented for review; the broader terminology pass
remains open.

| Quantity | Interface before transition | Intended interface |
| --- | --- | --- |
| Total-dosage AGV: the additive projection of an individual's own GV | `bv(pop)` | `agv(pop)` |
| Origin-specific additive fit | `bv(pop) + id(pop)` | `agv(pop) + id(pop)` |
| Progeny-based BV | `2*gca(pop, mates=..., role=...)` | `bv(pop, mates=..., role=...)` |
| Stored estimated values | `ebv(pop)`, `use="ebv"` | `est(pop)`, `use="est"` |

The origin-specific row preserves an important distinction from
[López-Carbonell et al. (2026)](https://doi.org/10.64898/2026.11.23.767970).
The paper's imprinting model fits maternal and paternal dosages jointly.
Total-dosage AGV already includes the imprinting contribution explained by
total dosage; `id()` supplies the additional linear origin information. Thus
Table C2 corresponds to the sum, using its matched one-locus reference.
This does not change the chosen `agv()` definition or add an origin-specific
API option to the initial scope. The package retains its independent-locus
reference convention, rather than claiming unrestricted joint multilocus OLS.

Use the terminology of
[Endelman and Dawson (2026)](https://academic.oup.com/g3journal/article/16/8/jkag139/8712880):
distinguish additive substitution effects from homozygote and heterozygote
parameters, and use the additive value parameterization for the statistical
decomposition. Reserve BV terminology for progeny-based merit.

What the complete transition would change for users:

- **Centering and mates.** GCA centers females and males separately under
  `role="sex"`. Consequently, new BV can differ from AGV even for additive
  traits when the sexes have different allele frequencies. With dominance,
  changing mates can change BV; fully inbred lines give a clear example.
- **Imprinting and supported cases.** Maternal and paternal BVs differ. The
  new GCA-based route needs mates for single-sex populations, an explicit role
  for mixed hermaphrodite/sexed populations, and supported even ploidy.
  `agv()` preserves the existing AGV cases.
- **Variances.** `varA()` remains the variance of total-dosage AGV, and `genParam()`
  and `h2` retain their current interpretation. BV and GCA get their own summaries.
- **Estimates.** `Pop@ebv` can already hold estimated GV, GCA and external
  predictions. The model and training records determine the target: own-record
  dosage fits and testcross fits need not estimate the same quantity. Pedigree
  fits can combine own and progeny information. `est()` makes no false promise
  that every stored column estimates the newly defined BV.

| Values | Mean | Variance | Status |
| --- | --- | --- | --- |
| `gv()` | `meanG()` | `varG()` | Existing |
| `agv()` | `meanA()` | `varA()` | Preserve `varA`; timing of `meanA` open |
| `bv()` | `meanB()` | `varB()` | New |
| `gca()` | `meanGCA()` | `varGCA()` | New |
| `est()` | `meanEst()` | `varEst()` | Rename existing EBV summaries with wrappers |

TODO: For completeness, we likely want
meanSCA() and varSCA()!?

For matched settings, `varB()` is four times `varGCA()`; neither replaces
`varA()`. Centered AGV/BV/GCA means are zero while candidates are their own
reference. They cannot show a genetic trend without a fixed reference;
`meanG()` remains available, and proposed `meanGCA(center=FALSE)` describes
expected progeny mean. Explicit `refPop` belongs in a separate follow-up issue.

Proposed implementation sequence, aligned with the working-plan checkpoints:

1. Add `agv()` with exactly the current `bv()` behavior, including its
   total-dosage imprinting convention. Leave `bv()` unchanged. **Implemented;
   awaiting review.**
2. Make AGV naming canonical in `genParam()` and internal consumers while
   preserving decomposition, trait calibration and `varA()`. Retain
   `genParam()$bv` as an R-level compatibility alias of `$agv`. Following
   review, `$agv` is the main entry and `$bv` is appended; named access is
   preserved, rather than the old BV position. **Implemented; awaiting review.**
3. Update terminology and examples across the package in small reviewed
   batches. Add a dedicated AGV/BV/GCA comparison article, linked from QuanGen,
   CombiningAbility and the `agv()`, `bv()` and `gca()` help pages. Demonstrate
   when the values agree or differ, mates/role/centering effects, and migration
   of older scripts. Keep examples accurate before the BV switch and finalize
   them with step 6. The already ported QuanGen edits are available for review;
   the [comparison article](../../vignettes/articles/AGV_BV_GCA.Rmd) and its
   cross-links are now implemented for review. The
   [working plan](AGV_BV_refPop_plan.md#comparison-article-agv-bv-and-gca)
   records the scope and link checklist.
4. Add `use="agv"` and `use="est"` across supported consumers, retaining
   existing selectors through the transition. Audit response, selection,
   prediction, summary and export paths. This step is deferred.
5. Add `est()`, `setEst()`, `meanEst()` and `varEst()` with EBV wrappers and one
   physical `Pop@ebv` matrix. Review model-specific selectors separately.
   Gregor explicitly deferred this estimate phase from the current work.
6. After migration communication, redefine `bv()` as `2*gca(..., center=TRUE)`
   and align its response paths and mating settings.
7. Add BV/GCA summaries with matching arguments. GCA summaries can precede
   the BV switch; agree timing and the SCA-summary question separately.
8. Integrate the reviewed steps, verify compatibility and documentation, and
   record the agreed release transition. Keep `refPop` as a separate issue.

Decisions still to agree with Chris:

1. **Releases and warning.** Suggested: release `agv` and `est` first, while
   `bv()` retains its old calculation and announces the change; switch BV in
   a later release. Enable a migration warning by default, once per R session,
   also for `use="bv"`. Gregor's `SP$switchOffBvWarning(TRUE/FALSE)` or a field
   like `SP$onBv` could control it. The switch changes messages only. Settle
   saving, cloning, older objects and re-enabling behavior. Warnings cannot
   guarantee old numerical results when users skip releases or suppress them.
2. **BV arguments and routing.** Preserve the original positional arguments;
   use GCA's `mates`, `role` and `selfing` contract. Selection must forward these
   settings or reject them, rather than silently ignore them as some paths do now.
3. **Legacy names.** Suggested: retain `genParam()$bv` as an additive alias of
   `$agv`, explaining its difference from `bv()`. Removing it silently returns
   `NULL`. Keep EBV names working without extra messages during the BV transition.
4. **Setter selectors.** Suggested: let `setEst(value=...)` name a calculation
   on fitted effects corresponding to true `gv`, `agv`, `gca` or `bv`. Current
   genomic `"bv"` becomes `"agv"`; new `"bv"` doubles supported GCA. Pedigree
   support needs its own contract. `setEBV()` preserves its defaults, names and
   old meanings through a compatibility wrapper. A model's training response
   still determines what the fitted effects estimate.
5. **Storage and summaries.** Keep `@ebv` for now; consider `est(pop) <- values`
   for external matrices. A later `@est` rename requires saved-object and
   direct-slot-code migration and is not part of this change. Decide whether
   `meanA()` and `meanB()` arrive together with `varB()` or wait for `refPop`,
   explaining their current zero means. Do not reinterpret old stored columns.

Acceptance checks for the complete transition must preserve current AGV and
setter results, while retaining
numerical fixes already documented on `devel`. Check BV/GCA roles, mates,
ploidy and summaries against independent analytical examples, including inbred
lines and the paper's Tables C1/C2. For C2, compare the paper's AGV with
`agv()+id()`, not `agv()` alone. Check the matched complete-factorial
GCA/SCA decomposition, migration warnings, saved objects, positional calls and
all downstream consumers. Estimated-value variance need not equal the true
variance of its target. These are draft implementation proposals, not released APIs.
