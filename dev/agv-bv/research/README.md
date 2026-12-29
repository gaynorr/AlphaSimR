# Research evidence and historical prototypes

Current decisions are in the [working plan](../AGV_BV_refPop_plan.md).
This directory preserves the earlier calculations and their provenance.
The historical prototypes use origin-specific AGV (`bv()+id()` in the
inspected package), whereas the agreed new `agv()` uses total dosage.
Do not apply historical API proposals as current implementation instructions.

## Current implementation checks

[step12_compatibility.R](step12_compatibility.R) compares separate baseline and
candidate package installations for checkpoints 1–2. Its header gives the
commands and describes the unseeded founder-tag normalization. See the
[implementation review](../IMPLEMENTATION_REVIEW.md) for current results;
the older results below retain their original dates.

## Baseline checks

[devel_checks.R](devel_checks.R) targets `devel` at `940bc897`, after PR 402.
Its [stored result](results/devel_checks.txt) records 35 checks of the paper's
tables, BV/GCA summaries and particular fitted-model examples. The helper named
`agv` uses current `bv()` until the new accessor exists; the paper's
origin-specific values are checked separately as that value plus `id()`.
These results were recorded on 2026-12-24, not rerun during consolidation.

From this directory, with a separate library containing the intended build:

```sh
R_LIBS=/path/to/library/with/devel Rscript --vanilla devel_checks.R
```

## December 19–20 research

| Material | Contents |
| --- | --- |
| [working_document.qmd](working_document.qmd), [rendered report](working_document.html) | Earlier theory, PR 402 review, reference roles, proposed APIs and numerical examples |
| [prototype_merit.R](prototype_merit.R) | Origin-specific `agvProto`, plus BV/GCA/SCA reference prototypes |
| [prototype_checks.R](prototype_checks.R), [results](results/prototype_checks.txt) | 25 checks against PR 402, reference invariance and simulated progeny |
| [prototype_examples.R](prototype_examples.R), [report source](prototype_examples.qmd), [rendered report](prototype_examples.html) | Six worked examples and 30 checks; outputs in [results](results/prototype_examples.txt) |
| [Whiteboard overview](whiteboard_overview.jpg), [detail](whiteboard_detail.jpg) | Reference/evaluation/mating-population roles used in the earlier report |
| [Original ZIP](AlphaSimR_bv_across_pops_2026-12-20.zip) | December 20 snapshot |
| [Earlier draft](archive/2026-12-19_before_condensation/working_document.qmd) | Expanded working document before its first condensation |

The prototype source and results are preserved byte for byte. They target
PR 402 (`284fd32`, version 3.0.2.9023), and require adaptation for subsequent
trait API changes. On a copy, replacing `addTraitADI`/`addTraitADEI` with
`addTrait` and replacing slot-existence checks with nonempty-effect checks
allowed all 55 checks to pass at `940bc897` on 2026-12-24. That adaptation is
not applied to these archived originals.

The historical `working_document.qmd` uses base R and knitr; render from this
directory with `quarto render working_document.qmd`. The prototype reports
need their intended AlphaSimR version or an explicitly adapted copy. Keep the
recorded scientific assumptions and package version attached to any results
reused in implementation tests. In particular, evidence for the origin-specific
sum must not be relabeled as evidence for total-dosage `agv()` alone.
