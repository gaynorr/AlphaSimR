# Issue #405: AGV implementation and comparison article for review

2026-12-25, branch `agv_bv_refPop`, based on freshly checked upstream `devel`
`940bc897`. This is a local review patch; it has not been committed, pushed or
submitted as a PR. No version bump yet.

## Scope

The numbered checkpoints now agree between the working plan and issue draft.
This patch implements the first two: unchanged AGV access, then canonical AGV
naming in the decomposition. Broader terminology/example migration and new
`use=` selectors are later checkpoints. The estimate family is explicitly
deferred at Gregor's request. Gregor subsequently authorized the comparison
article and its links from checkpoint 3; that documentation pass is included
below, without advancing the later runtime changes.

- `agv(pop, simParam=NULL, nThreads=NULL)` returns the existing **total-dosage**
  additive component. It does not add `id()` or depend on the `bv()` wrapper.
- `genParam()$agv` is canonical; `$bv` remains an identical compatibility alias.
  Following review, `agv` occupies the main additive-component entry and
  the R-level `bv` alias is appended after all other entries. Named `bv` access
  still works; its old numeric list position is no longer preserved. Code
  assuming exact list length, names or positional BV access needs updating.
- R and C++ calculations, locus tables, calibration and existing BV selection
  consumers use AGV names internally. Private C++ results and locus tables
  contain only `agv`/`agvE`, with no duplicate BV fields. The public R result
  alone supplies the compatibility alias.
- `bv()`, `use="bv"`, `varA()`, `h2` and trait calibration retain their
  calculations. No warning or new meaning of BV is introduced here.
- No `est()`, `setEst()`, new estimate selectors or slot changes. `Pop@ebv`,
  prediction-model slots and all existing estimate APIs are unchanged.

Review the new accessor and decomposition in `R/popSummary.R`, calibration
lookups in `R/Class-SimParam.R`, two response lookups in `R/selection.R`, and
AGV names in `src/calcGenParam.cpp`. Help, exports, NEWS and the
pkgdown index accompany the public interface. Generated help uses the pinned
roxygen2 8.1.2 with its default loader.

The previously ported QuanGen, bibliography and NEWS changes remain in this
review patch. The article's current-API paragraph now includes `agv()` while
its examples retain the working legacy names until the teaching-example pass.

## Compatibility evidence

New `tests/testthat/test-agv.R` checks ploidies 1–4, multiple traits, shared
locus tables, additive/dominance/epistatic/imprinting effects, calibration,
rescaling, legacy selection, dimensions, RNG and thread independence.
Existing analytical `genParam` and imprinting tests now check the canonical
name as well as the old one.

The imprinting test independently regresses GV on total dosage and on separate
maternal/paternal dosages. It verifies that `agv()` is the former and that
`agv()+id()` is the latter for the matched one-locus example. Unequal reciprocal
genotype frequencies also verify that imprinting can contribute to total AGV.

[research/step12_compatibility.R](research/step12_compatibility.R) compares
whole numerical snapshots from separate baseline and candidate installations.
It explicitly normalizes the intentional private-field rename and public
list ordering before comparing numerical results with `identical()`; it also
checks the public compatibility alias separately. Population captures preserve
decoded genomes, IDs and bookkeeping but normalize the unseeded founder-store
batch tags.
The baseline source was checked against `940bc897` across all 70 R/source/
DESCRIPTION files. Repeated baseline runs are bit-identical in eight scenarios.

## Comparison article and links

Added [Additive genetic values, breeding values and combining ability](../../vignettes/articles/AGV_BV_GCA.Rmd)
at Gregor's request on 2026-12-25. It compares the quantities using deterministic
one-locus populations: matched HWE, inbred dominance with changed mates and
reversed rankings, sex-specific centering, and imprinting. The last example
distinguishes total-dosage AGV from a separate maternal/paternal regression and
from future parental merit. Variance and migration examples retain current API
behavior: `bv()` still returns AGV, and progeny-based BV is explicitly twice
centered GCA. Endelman and Dawson support the terminology; López-Carbonell
et al. support the AGV/BV distinction with the imprinting qualification.

QuanGen and CombiningAbility link to the new article, as do `agv()`, `bv()`
and `gca()` help. Nearby CombiningAbility and GCA-help terminology now uses AGV
for own-value decomposition. NEWS and the active plan/draft record this
deliverable. The remainder of checkpoint 3 is still open.

Validation for this documentation pass:

- All new article chunks executed, including exact Mendelian offspring
  enumeration, analytical dosage slopes, centering, ranking, variance and
  ordinary-regression checks. Independent review found no scientific blocker.
- The new article, QuanGen and CombiningAbility executed and rendered in a
  pkgdown preview using the current package. All five requested inbound links
  and the article-index entry are present; 166 local links/fragments among the
  rendered pages passed checks. Both cited references resolve, and the figure
  has descriptive alternative text.
- Pinned roxygen2 8.1.2 with its default loader regenerated help, including
  Gregor's intervening Roxygen edits and TODOs. The installed package has no
  undocumented objects, datasets, S4 classes or S4 methods (`tools::undoc()`).
- The scratch installation reused compiled objects only after checking that
  all corresponding native sources match this worktree. R runtime expressions
  are unchanged by the article/link pass. `git diff --check` passes.
- Pandoc reports its existing `--mathjax` option deprecation warning. No full
  package check, coverage or sanitizer run was repeated for documentation-only
  changes; the earlier runtime results and limitations remain recorded below.

The rendered article is `site/articles/AGV_BV_GCA.html` under
`/private/tmp/alphasimr-agv-article-20261225/`, alongside the build/link-check
scripts and logs. These are temporary review
artifacts, not committed website output. No commit, push or PR was made.

## Native-result review adjustment

Gregor requested AGV-only native results on 2026-12-25. Both C++ return paths
now construct `agv`/`agvE` directly, without `bv`/`bvE` fields. Native test
consumers and the snapshot comparison follow those names. No arithmetic or
accumulation order changes. The native code has no remaining BV identifiers
or return fields. The package rebuilt successfully with OpenMP, and all eight
baseline comparisons are bit-identical after the explicit name/order
normalization. The public alias is checked separately. This follow-up's logs
are under `/private/tmp/alphasimr-native-agv-20261225/`.

The focused AGV, genetic-parameter, genetic-value, imprinting and reproducibility
tests passed against the rebuilt package: 140 test blocks, 5,132 passing
assertions, no failures, warnings or skips. The AGV file includes 137 assertions,
including absence of native BV fields and agreement of grouped/standalone
AGV tables after matching ordered genotype classes. The full package check
and coverage below have not been repeated for this field-name-only cleanup;
sanitizers and valgrind remain pending as already recorded.

## Validation before this adjustment

The checks below apply to the initial patch, before the reviewed list layout
and native-field cleanup. They are retained as prior results, not new checks.

- `R CMD build` passed; the source tarball contains no `dev/` material.
- `R CMD check` finished with **Status: OK**, including examples, vignettes,
  their rebuilds and the PDF manual. Tests reported 14,081 passing expectations,
  no failures, seven x86-64-only skips and two REML convergence warnings in
  `test-missingTraits.R`. Rerunning that file against the frozen baseline
  reproduced both warnings, with no failures.
- The new AGV test file passed all 106 assertions. The existing analytical
  genParam and imprinting fixtures passed, including their new AGV assertions.
- All eight frozen-baseline comparisons passed with `identical()`, including
  numerical values, legacy field order, calibration, selections and RNG state.
- Pinned roxygen2 8.1.2 generated the help and export. `tools::undoc()` on the
  installed package found no undocumented objects or S4 methods.
- The QuanGen article executed and rendered with the candidate package. Pandoc
  emitted its existing `--mathjax` option deprecation warning.
- Local `covr::package_coverage(clean=TRUE)` and its HTML report completed:
  91.47% overall, 99.76% for `R/popSummary.R`, 99.30% for
  `src/calcGenParam.cpp`. All 97 coverage records intersecting changed executable
  lines were exercised (six calibration, 12 summary/accessor, two selection and
  77 C++ records); no relevant new uncovered path was found.
- `git diff --check` and active-note link checks passed. Final source, tests,
  help and exports match the checked tarball; the only source formatting change
  made by R's build was a terminal newline on the unchanged `src/optimize.h`.

Build/check/snapshot logs and temporary tool/library installations are under
`/private/tmp/alphasimr-agv-step12-20261225/`. Runtime checks used R 4.6.1,
Homebrew clang 23.1.5 and OpenMP on Apple Silicon; baseline and candidate
snapshots used the same compiler. Coverage uses covr 4.1.0.

The initial local build lacked the OpenMP header path. A temporary Makevars
file supplies the installed header and R's OpenMP runtime; no global R
configuration or package dependency was changed.

R-hub sanitizers require the reviewed code on a remote branch. Local Docker
and valgrind are unavailable. These required compiled-code checks remain for
PR preparation; they must not be reported as passed. Apple Silicon also
cannot run the repository's x86-64 seeded-result fixtures.

## Worktree and temporary documents

`AlphaSimR-wt-QG-vignette_AGV_polish` was removed after checking it had no
unique commits and preserving its exact dirty vignette and diff in
`../worktree-backups/qg-retired-2026-12-25/` relative to the active worktree.
The branch remains available. All implementation work is in
`AlphaSimR-wt-bv_across_pops`.

`.Rbuildignore` contains `^dev$`. The [README cleanup manifest](README.md#temporary-files-and-eventual-cleanup)
marks the entire design bundle as temporary material for the planned
collaborative PR, to be removed after its decisions and useful evidence have
been transferred to permanent documentation, tests and issues.
