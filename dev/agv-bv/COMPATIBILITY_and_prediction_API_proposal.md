# AGV/BV migration and estimated-value compatibility

Updated 2026-12-25. This is the detailed compatibility contract for the
[working plan](AGV_BV_refPop_plan.md) and [issue #405 draft](ISSUE_405_draft.md).
The implementation base is `devel` at `940bc897`, on `agv_bv_refPop`.
No new API described here is implemented. **Decided** records Gregor's choices;
**proposed** items still need agreement with Chris and review before coding.

## Decided scope

- `agv()` uses total allele dosage and preserves current `bv()` numerically.
  It includes the part of imprinting projected onto dosage. The paper's
  separate-origin fit is a different projection; retain that distinction in
  the [theory note](AGV_imprinting_definition_note.md). A new origin-specific
  argument is not part of the agreed initial scope.
- Keep the scientific functions `agv()`, `bv()` and `gca()`. New `bv()` will be
  twice centered GCA with specified mates and parental role. `varA()`, trait
  calibration and the additive decomposition retain their current meaning.
- Move the general estimated-value interface to `est()` / `setEst()` /
  `meanEst()` / `varEst()` and `use="est"`, retaining EBV compatibility names.
  Keep one physical `Pop@ebv` matrix for now.
- Give BV and GCA their own summaries: `meanB()`, `varB()`, `meanGCA()` and
  `varGCA()`. Exact signatures, role-wise output and release timing are in the
  working plan. The timing of `meanA()` remains open.
- Explicit `refPop` support is a separate follow-up. Do not silently rename
  `targetPop`: its roles differ among existing setter paths.

## Preserve calculations while changing names

| Existing interface | Planned canonical interface | Required compatibility |
| --- | --- | --- |
| Current `bv()` | `agv()` | Same values, centering, shapes, names and supported cases |
| `genParam()$bv` | `genParam()$agv` | Proposed: keep `$bv` as a documented additive alias; never make it progeny BV |
| `ebv()` | `est()` | Same stored matrix and `MultiPop` simplification |
| `setEBV()` | `setEst()` | Preserve old argument positions, defaults, selectors, column names, append/replace, `onlyValues` and `targetPop` behavior through a wrapper |
| `meanEBV()` | `meanEst()` | Same column means and population-hierarchy handling |
| `varEBV()` | `varEst()` | Same population covariance matrix, with divisor n |
| `use="ebv"` | `use="est"` | Both retrieve the same stored columns in every supported consumer |

Removing `$bv` from an ordinary list could silently return `NULL`. Retaining
it avoids that failure, but documentation must explicitly distinguish the
legacy list field from the redefined `bv()` function.

The first setter bridge preserves `value="gv"` in both interfaces. Subsequent
selector changes are separate patches. A permanent literal `setEBV = setEst`
alias is insufficient once the selectors differ: old `setEBV(value="bv")`
must preserve its old model-specific meaning, not start returning twice GCA.
Do not change legacy column labels merely because new names are clearer.

Use the new vocabulary in help, examples and messages. **Proposed:** keep EBV
names working without a second migration message while `bv()` is changing;
no deprecation or removal date is agreed. Preserve supported classes: the
current estimate accessors reject `HybridPop`, which has no `ebv` slot,
despite some existing help text suggesting otherwise.

## The deliberate change in `bv()`

Old calls cannot reveal whether their author intended AGV or progeny BV.
The new calculation can change results, even when the function call runs:

- With `role="sex"`, females and males have separate zeros. Different allele
  frequencies between sexes can therefore change values and across-sex
  correlations even for purely additive traits; within-sex rankings are
  preserved in that additive case.
- With dominance, AGV depends on the individual's reference genotype
  distribution, while BV depends on the mates. Inbred lines make a clear
  example: dominance can affect their BV while leaving their AGV unchanged.
- With imprinting, maternal and paternal BVs differ. Inherited allele origin
  is distinct from an individual's future parental role.
- The GCA-based route requires mates for a single-sex population, an explicit
  role for a mixture of hermaphrodites and sexed individuals, and supported
  even ploidy. Retain the old AGV cases through `agv()`.

Preserve the first three positional arguments of `bv()`. **Proposed:** add
`mates`, `role` and `selfing` using GCA's names and defaults, and always use
`center=TRUE`. Review this contract before GCA's first release.

`use="bv"` needs the same transition. Some current paths bypass `bv()` and
silently ignore mating arguments. Forward those settings deliberately or
reject them; never calculate BV for unintended mates. The working plan lists
the affected selection, summary, prediction and export paths, including
`calcGCA()`, `parentAverage()` and `mendelianSampling()`. The last two use a
response name as a slot name, so `"est"` needs explicit translation to `@ebv`.

## Proposed release and warning policy

**Recommended, not yet agreed: two releases.** First release the unchanged
`agv` calculation and the `est` family, together with an announcement in
`bv()`. `meanGCA()` and `varGCA()` can accompany GCA. In a later release,
change `bv()` and add its summaries. Decide whether `meanA()` arrives with
those summaries or with `refPop`; its self-reference mean is zero.

The migration warning would be enabled by default and cover both `bv()` and
`use="bv"`, through shared notification logic. Suggested controls remain:

- Gregor's `SP$switchOffBvWarning(TRUE/FALSE)`: TRUE suppresses the warning,
  FALSE restores it.
- An alternative in the style of `SP$onShortfall`, such as `SP$onBv` with
  `"warning"`, `"none"` and optionally `"error"`.

The warning switch affects notification only: no changes to calculations,
references, mates, RNG state or unrelated warnings. An explicit error policy,
if adopted, would stop an ambiguous legacy call rather than change its value.
**Recommended:** show the warning once per R session, store the user's choice
in `SimParam`, keep notification history outside it, and let re-enabling cause
another warning at the next call. Older saved objects would default to warnings
enabled. Settle persistence, cloning, separate simulations and notification
reset rules before implementation. See the prior discussion in
[PR 402](https://github.com/gaynorr/AlphaSimR/pull/402).

The bridge message must say that `bv()` *will change* and that `agv()` preserves
its current calculation. After the switch it must say that `bv()` *now returns*
twice centered GCA. New functions such as `varB()` need no legacy-call warning.
Cross-linked help and a migration example must explain centering, role, mates,
scale and the historical meaning. A warning informs users; it cannot preserve
old results for users who skip the bridge release or suppress messages.

## What estimated values mean

The store can hold GV, AGV, GCA, BV or externally supplied estimates. The model,
training response, population and scale determine their interpretation; a
column name such as `est_GV_` does not establish the target.

An additive dosage model trained on own records targets a dosage-based linear
projection under its model and training assumptions. It is not guaranteed to
recover the package's AGV exactly with incomplete markers, LD or shrinkage.
Training on testcross/progeny means instead targets their mean performance
with those mates; a GCA interpretation also requires matching scale and
centering. Pedigree fits combining own and progeny records can blend those
sources of information; there is no universal AGV/BV mixing coefficient.
The numerical examples in [research/devel_checks.R](research/devel_checks.R)
illustrate particular designs, not general identities for all fitted models.

| Current `setEBV()` path | Returned quantity in inspected devel |
| --- | --- |
| `RRsol`, `value="gv"` | Fitted model's genetic-value prediction |
| `RRsol`, `value="bv"` | Additive marker prediction; `targetPop` supplies observed genotype moments for dosage regression |
| `RRsol`, `value="female"` or `"male"` | GCA on the supported parental-role scale, not twice GCA |
| `PedSol`, `value="bv"` | Fitted additive pedigree effect, recentered on training or target individuals |
| `PedSol`, `value="gv"` | That effect plus the first fitted fixed-effect level |

**Proposed selector contract:** `setEst(value=...)` names the calculation on
fitted effects corresponding to `gv`, total-dosage `agv`, `gca` or `bv` on
true effects. Current genomic `value="bv"` becomes canonical `"agv"`; a new
`"bv"` would double a supported GCA calculation. Retain old selectors and
meanings in `setEBV()`. State model support explicitly: a pedigree-only
additive effect cannot reconstruct general dominance/imprinting/epistasis
responses to alternative mates. Its canonical selector remains to be agreed.

`varEst()` measures dispersion of stored estimates, not estimation-error
variance. Its value need not equal the corresponding true genetic variance:
training on testcross records does not make it identically `varGCA()` or
one-quarter of `varA()`.

## Storage and future schema work

Keep one `Pop@ebv` matrix behind both function families. A validated
`est(pop) <- values` is a proposed route for external matrices, distinct from
`setEst()` applied to a fitted solution. Direct writes to `@ebv` must remain
visible through both interfaces. Do not create two writable alias slots.

A later `@est` rename is optional. It would require saved-object conversion,
validation and changes to constructors, subsetting, merging and consumers.
A converter cannot fix scripts still containing `pop@ebv`. `RRsol@bv` and
`PedSol@ebv` do not need renaming for this interface change. Never infer a
quantity from an old column label or automatically reinterpret/rescale it.

Metadata is separate work. Useful fields include requested quantity, model,
training response, trait, scale, reference, mates and role. It must survive
append, replacement, subset, merge and serialization. `miscPop` is cleared by
subset/merge, and matrix attributes need explicit preservation. Current merge
checks column counts, not scientific compatibility; arbitrary direct slot
writes can invalidate provenance.

## Existing fixes and required verification

Released `upstream/master` at `e4ef305d` is version 3.0.3; development base
`940bc897` already changes some predictions. In diploid dominance models,
released `setEBV(value="bv", targetPop=...)` uses allele-frequency
`a+d*(1-2*p)`; devel uses observed genotype moments. Polyploid and female/male
fixes are also documented in NEWS. Preserve those fixes: naming compatibility
does not promise numerical identity across all historical versions.

Verify the old/new name pairs, positional calls, column names, scalar and
multitrait shapes, `MultiPop`, direct `@ebv` writes, and saved objects. Test
warning state independently of values and RNG, including indirect paths and
older `SimParam` objects. Check `BV=2*GCA` and `varB=4*varGCA` under matched
settings, against independent analytical examples rather than wrappers alone.
The paper's Table C2 validates `agv()+id()`, not total-dosage `agv()` alone;
Table C1 and the imprinting note provide the corresponding total-dosage checks.
Keep `varA()` and calibration unchanged. Full implementation checks and their
recorded provenance are maintained in the working plan.
