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
  `/add-dir ~/matlab/vc-tools-redesign ~/unrestricted/perceived-policy-rule ~/unrestricted/sim-scenarios`.
- MATLAB: `matlab -nodisplay -nosplash -batch "..."`. For redesign tests, call
  the project's `setpath`, then `test/redesign/setpath_redesign.m`, in a fresh
  session. For WP0 fixtures, use the main path only (the project's
  `setpath`, without `setpath_redesign`).

## Status

| WP | Status | Notes |
|---|---|---|
| setup | done 2026-12-17 | branches, worktrees, design doc, progress file, `test/redesign/setpath_redesign.m` |
| 0 fixtures | not started | MATLAB works (license fixed 2026-12-17) |
| 1 perfectforesightree | not started | vc-tools; can run in parallel (background agent) |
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
- An `ObsEq.R` measurement-error matrix in the Kalman filter (WP3), or keep
  measurement errors as states?
- Which sim-scenarios spec and `ModelSim` run to use for the WP0 ELB fixture.

## Next steps
1. WP0, generating fixtures from `main`
   (`test/redesign/fixtures/`, with a `MANIFEST.md` of commit hashes, file
   list and generating script). Start with `example/mydsge`, then
   perceived-policy-rule `nk1yjtbl` SPFCPI (spec and estdraws), then the
   sim-scenarios spec.
2. WP1 in the background (vc-tools worktree), WP2 in the foreground.

## Log
- 2026-12-17: setup. Branches created from `main` (vc-dsge `a72dd06`,
  vc-tools `9bde155`); design and progress docs written; MATLAB license
  blocker found; it was fixed the same day and verified.
