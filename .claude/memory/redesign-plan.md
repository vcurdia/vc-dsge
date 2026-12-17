---
name: redesign-plan
description: Branch redesign-projections-regimes — staged solveree, projections (switched-regime + actual-model forecast rows), declared regimes + pfsim; status in doc/redesign-progress.md
metadata:
  type: project
---

**Decided 2026-12-17 (Vasco).** Do the vc-dsge redesign once, on branch
`redesign-projections-regimes` (also in vc-tools, for `perfectforesightree`),
in worktrees `~/matlab/vc-dsge-redesign` and `~/matlab/vc-tools-redesign`.
The main checkouts serve live projects (the HPC runs sim-scenarios on
`main`), so they stay untouched.

The design is in `doc/redesign-projections-regimes.md` and the status and
next steps are in `doc/redesign-progress.md`. The motivating discussion is in
Vasco's notes, `journal/2026-12-17-vc-dsge-redesign-projections-and-regimes.org`.

**Binding naming rule:** a variable in an equation ends in exactly one of
`_t`/`_tL`/`_tF`. Qualifiers go in the name (`xp_tF`, `pif4p_t`), never
`x_tS`.

**How to apply:** work package by work package (WP0 fixtures → WP7 merge).
Every work package must pass the bitwise or byte-identity compatibility tests
against the WP0 fixtures. Don't merge or tag until Vasco says so.
