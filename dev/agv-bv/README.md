# AGV/BV/GCA transition workspace

Updated 2026-12-25. Start with the [working plan](AGV_BV_refPop_plan.md).

**Canonical location:** `AlphaSimR-wt-bv_across_pops/dev/agv-bv/`, branch
`agv_bv_refPop`, based on `devel` at `940bc897`. The old
`AlphaSimR_bv_across_pops` path forwards here for existing editor links.
`devel` was fetched and still matched this base on 2026-12-25.
The older `AlphaSimR-wt-QG-vignette_AGV_polish` worktree has been removed.
Its useful QuanGen edits were already ported here; its branch is retained,
and its exact uncommitted file and patch are saved in
[the retirement backup](../../../worktree-backups/qg-retired-2026-12-25/).

**Current review:** checkpoints 1–2 are implemented and awaiting Gregor's
review. They add unchanged total-dosage `agv()` and make AGV naming canonical
in the decomposition while retaining the legacy BV interfaces and results.
No new `use=` selectors or `est()` interfaces are included. See
[implementation review](IMPLEMENTATION_REVIEW.md) for the patch and its
validation status. The remaining checkpoints need separate review.
The subsequently authorized comparison article and its cross-links from
checkpoint 3 are also ready for review; the rest of that checkpoint remains open.

## Current decisions

- `agv()` uses **total allele dosage**, preserving current `bv()`. This is
  settled; the parental-origin distinction is retained as theory rather than
  an unresolved default or a new API commitment.
- New `bv()` will be twice centered `gca()` under matching mating settings.
  `varA()` and existing calibration keep their total-dosage interpretation.
- The next estimate phase will use `est()` / `setEst()` / `meanEst()` /
  `varEst()` with compatible EBV wrappers and one physical `Pop@ebv` matrix.
  That phase is deferred; the current patch does not implement it.
- Work in reviewed steps. Warning details, release scheduling, setter
  selectors and summary timing remain open where the documents say so.
- `refPop` is a separate follow-up and is not implemented here.
- The [AGV/BV/GCA comparison article](../../vignettes/articles/AGV_BV_GCA.Rmd)
  and links from QuanGen, CombiningAbility and all three function help pages
  are implemented for review. Its migration examples use current APIs;
  checkpoint 6 will update them when `bv()` changes meaning.

## Active documents

| File | Purpose |
| --- | --- |
| [Implementation review](IMPLEMENTATION_REVIEW.md) | Current patch scope and validation status |
| [Working plan](AGV_BV_refPop_plan.md) | Agreed contract, review checkpoints, code audit and recorded verification |
| [Issue #405 draft](ISSUE_405_draft.md) | Concise proposal for Gregor to submit and discuss with Chris |
| [Compatibility proposal](COMPATIBILITY_and_prediction_API_proposal.md) | Legacy scripts, warnings, estimate wrappers, model interpretation and storage |
| [AGV theory note](AGV_imprinting_definition_note.md) | Total versus parental-origin regressions, equations, examples and refPop implications |
| [refPop issue draft](ISSUE_refPop_draft.md) | Separate reference-population scope and open questions |

## Evidence and historical material

[research/README.md](research/README.md) indexes the baseline-check script,
stored results, December prototypes, working document, figures and whiteboard
images. They remain together so their relative dependencies work. Their older
origin-specific `agvProto()` is not the agreed new `agv()`; historical code and
rendered reports are preserved rather than silently reinterpreted.

[archive/README.md](archive/README.md) describes the pre-consolidation planning
snapshot. It is provenance, not another current plan. This development bundle
is excluded from R package builds by `.Rbuildignore`.

The separate [haplotype/locus-value notes](../../../AlphaSimR-wt-hapValue_and_locusValue/NOTES_hapValue_and_locusValue.md)
remain with their own worktree and have an updated link to this research.
An IDE tab named `AGV_BV_estimation_research_log.md` was mentioned during the
work, but no such file was found on disk; it is not included in this bundle.

## Temporary files and eventual cleanup

All of `dev/agv-bv/` is temporary collaboration material, intended to be
included in the planned PR so Chris and David can review the same evidence
and decisions with their agents. Keep it during that review. The planned
cleanup below is subject to review; no files are being deleted now. The
whole `dev` directory is excluded from R package builds by `^dev$` in
`.Rbuildignore`.

| Files | Before deleting them later |
| --- | --- |
| `AGV_BV_refPop_plan.md`, `COMPATIBILITY_and_prediction_API_proposal.md` | Resolve the decisions and transfer the agreed API contracts, migration guidance and required checks into package documentation and tests. |
| `ISSUE_405_draft.md`, `ISSUE_refPop_draft.md` | Record the agreed issue text and follow-up scope on GitHub; retain links to those discussions. |
| `AGV_imprinting_definition_note.md` | Preserve the relevant total-dosage/origin distinction and analytical examples in the permanent articles, help and tests. |
| `research/` (all scripts, reports, figures, archives and its README) | Review the historical evidence, promote useful checks to tests or maintained examples, and retain any provenance still needed in the discussion. |
| `archive/` (snapshot and its README) | Finish comparing the consolidated plan against the historical drafts; the PR history then preserves the review record. |
| `IMPLEMENTATION_REVIEW.md`, this `README.md` | Transfer the final validation results and remaining limitations to the PR, and remove these indexes with the temporary bundle. |

Package source, generated help, tests, NEWS, references and the QuanGen
article are permanent outputs, not part of this cleanup. The retirement
backup is outside this worktree and is not included in the planned PR.
