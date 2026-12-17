# Redesign progress: projections and regimes

Running status for branch `redesign-projections-regimes` (vc-dsge and
vc-tools). The design is in `doc/redesign-projections-regimes.md`.
**Every session: read this file first, and update it, commit and push it
before stopping.**

## How to resume
- Worktrees: `~/matlab/vc-dsge-redesign`, `~/matlab/vc-tools-redesign`,
  both on branch `redesign-projections-regimes`. The main checkouts
  `~/matlab/vc-dsge` and `~/matlab/vc-tools` must stay on `main`; never edit
  them.
- Start the Claude session in `~/matlab/vc-dsge-redesign`, then
  `/add-dir ~/notes/unrestricted ~/unrestricted/perceived-policy-rule ~/unrestricted/sim-scenarios`
  (`~/matlab/vc-tools-redesign` is no longer needed: `perfectforesightree`
  moved into vc-dsge on 2026-12-17).
- MATLAB: `matlab -nodisplay -nosplash -batch "..."`. For redesign tests, call
  the project's `setpath`, then `test/redesign/setpath_redesign.m`, in a fresh
  session. For WP0 fixtures, use the main path only (the project's
  `setpath`, without `setpath_redesign`).

## Status

| WP | Status | Notes |
|---|---|---|
| setup | done 2026-12-17 | branches, worktrees, design doc, progress file, `test/redesign/setpath_redesign.m` |
| 0 fixtures | in progress | mydsge done 2026-12-17 (`test/redesign/fixtures/MANIFEST.md`); next perceived-policy-rule `nk1yjtbl` SPFCPI, then sim-scenarios ELB |
| 1 perfectforesightree | not started | now in vc-dsge (`perfectforesightree.m`, repo root), moved from vc-tools on `main` 2026-12-17; can run in parallel (background agent) |
| 2 staged solveree | not started | |
| 3 kalmanfilter | not started | |
| 4 projections | not started | finalize the declaration API first (design §6.3) |
| 5 regimes + pfsim | not started | port the *current* `ModelSim` ELB code (check sim-scenarios commits since the WP0 fixture hash) |
| 6 docs/examples | not started | |
| 7 merge/adopt | not started | only when Vasco says so; no jobs running |

## Blockers
- None. (2026-12-17: the MATLAB license error -9 / hostid mismatch was fixed by
  Vasco. Checked: R2024a Update 7, Symbolic Math and Parallel Computing
  licensed, 8 cores; `setpath_redesign` correctly switches `DSGE.Model` and
  `perfectforesightree` to the worktrees.)

## Open questions for Vasco
- None.

## Decisions (2026-12-17)
- Measurement errors stay as states, no `ObsEq.R` (WP3). A possible future
  rework to take them out of the states is noted in design §6.2.
- WP0 ELB fixture: sim-scenarios `sim/makesim.m` as it is now, with
  `sim.CheckELB = 1` set only in a scratch copy; outputs under the
  gitignored `test/redesign/work/`.

## Found along the way (don't fix inside a compatibility WP)
- `solveree.m`: with `KFInitState` set, the value goes to a local `s00`
  instead of `KF.s00`, so it is ignored (and `KF.s00` is never set). Fix
  only as a deliberate, separately tested change.

## Next steps
1. WP0, generating fixtures from `main`
   (`test/redesign/fixtures/`, with a `MANIFEST.md` of commit hashes, file
   list and generating script). Start with `example/mydsge`, then
   perceived-policy-rule `nk1yjtbl` SPFCPI (spec and estdraws), then the
   sim-scenarios spec.
2. WP1 in the background (`perfectforesightree.m` in vc-dsge), WP2 in the
   foreground.

## Log
- 2026-12-17: setup. Branches created from `main` (vc-dsge `a72dd06`,
  vc-tools `9bde155`); design and progress docs written; MATLAB license
  blocker found; it was fixed the same day and verified.
- 2026-12-17: moved `perfectforesightree.m` from vc-tools into vc-dsge, on
  `main` in both repos, at Vasco's explicit request (a deliberate exception
  to "never edit main"). Why: it was the only vc-tools file the redesign
  touches, and its only callers are DSGE simulation code; with it in
  vc-dsge, WP1 and WP5 live in one repo and branch. Code unchanged (a help
  history line only); vc-tools keeps a frozen `perfectforesightree_old.m`
  with a renamed function, so nothing is shadowed. Checked: all 25 callers
  under `~/unrestricted` use sim setpaths that add both vc-dsge and
  vc-tools; MATLAB resolves each name to one file. Pushed vc-dsge first
  (`aafb94e`) then vc-tools (`d1c4833`), so the function was never absent.
  Merged `main` into both redesign branches. WP0 fixtures from `main` are
  unaffected (same code). Merge caveat: none now — it's already on `main`.
- 2026-12-17: WP0 mydsge fixtures done. Ran main's `setupdsge` +
  `estimatedsge` unchanged in `test/redesign/work/mydsge-main` (51 min;
  stage-2 R-hat up to 1.14), then `test/redesign/wp0_mydsge_fixtures.m`
  (404 draws: postlpdf, priorlpdf, loglh, solveree x2, dksmoother, irf,
  perfectforesightree ELB cases A/B). Found: prior+loglh differs from
  postlpdf by up to 1.5e-11 (summation order), confirming rule 4.
