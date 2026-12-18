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
- Background agents: do NOT use the Agent tool's `isolation: worktree`.
  It puts the worktree inside the main checkout
  (`~/matlab/vc-dsge/.claude/worktrees/`), which the WP1 agent did
  (removed 2026-12-17; the main checkout is clean). Instead create a worktree
  by hand, e.g. `git -C ~/matlab/vc-dsge-redesign worktree add
  ~/matlab/vc-dsge-<task> <branch>`, and point the agent at it.
- MATLAB: `matlab -nodisplay -nosplash -batch "..."`. For redesign tests, call
  the project's `setpath`, then `test/redesign/setpath_redesign.m`, in a fresh
  session. For WP0 fixtures, use the main path only (the project's
  `setpath`, without `setpath_redesign`).

## Status

| WP | Status | Notes |
|---|---|---|
| setup | done 2026-12-17 | branches, worktrees, design doc, progress file, `test/redesign/setpath_redesign.m` |
| 0 fixtures | done 2026-12-17 | mydsge, perceived-policy-rule `nk1yjtbl` SPFCPI, sim-scenarios ELB; see `test/redesign/fixtures/MANIFEST.md`. Checks must run single-threaded |
| 1 perfectforesightree | in progress (background agent, own worktree) | `perfectforesightree.m` at vc-dsge root; merge its branch when done |
| 2 staged solveree | done 2026-12-17 | stages `evalmats`, `presolve`, `solvegensys`, `postsolve`, `kfmats`, `fullsolution` (Hidden); hooks `PreSolveFcn`/`PostSolveFcn` (char); independent review: no behavior difference, guard fixes applied; check_wp0 17/17 + simscen bitwise |
| 3 kalmanfilter | done 2026-12-17 | `kalmanfilter` method (`LH0`, `KeepStates`), vendored `private/kfstep.m`; postlpdf/loglh bitwise (check_wp0 17/17); SMC smoke run identical on main and branch; `wp2_check_stages` 20/20 |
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
- `smc.m` header still mentions a `postlpdf` "ReturnParts split" that was
  never made; it uses `loglh` + `priorlpdf`. Fix with the SMC validation.
- README lists `sims/kf` as a dependency; since WP3 vc-dsge no longer calls
  it (WP6: update README / example `setpath`).
- `solveree.m`: with `KFInitState` set, the value goes to a local `s00`
  instead of `KF.s00`, so it is ignored (and `KF.s00` is never set). Fix
  only as a deliberate, separately tested change.

## Next steps
1. WP1: merge the background agent's branch when it reports (review it
   first; rerun check_wp0 + check_wp0_simscen after the merge).
   WP4 (projections): finalize the declaration API first (design §6.3) —
   needs Vasco's input before coding.
2. **Every WP must pass** (fresh sessions):
   `cd test/redesign/work/mydsge-main; matlab -batch "setpath; addpath('../..'); setpath_redesign; check_wp0"`
   (17 checks, bitwise; ~5 min) and
   `matlab -batch "addpath('<repo>/test/redesign'); check_wp0_simscen(1)"`.
   Both pass on main and on the branch as of 2026-12-17.

## Rules learned in WP0
- Bitwise checks: same machine and `maxNumCompThreads(1)`. MKL results
  depend on the thread count (ppr: 1e-15 in G1, 1e-9 in postlpdf).
- Test prior samples: small `NDraws` (100–1000) in a parallel pool, never
  the serial 10000 default (Vasco, 2026-12-17).
- perceived-policy-rule's current setup differs from the estimated one;
  use the setup at `7f90af3` for the `nk1yjtbl` fixtures.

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
- 2026-12-17: WP0 done. perceived-policy-rule `nk1yjtbl` fixture: the
  current setup (`55b35cc`, rn5y fix) builds a different model than the one
  estimated, so mats is regenerated from the setup at `7f90af3`; its
  structural matrices equal the HPC ones bitwise (solution 4.9e-15 apart:
  other machine). sim-scenarios ELB fixture from `makesim` with
  `CheckELB = 1` (ELB binds in all three policies). Found that bitwise
  reproduction needs `maxNumCompThreads(1)`; all three fixtures were
  regenerated single-threaded and verified. Prior sample cut to 1000 draws
  in parallel after Vasco pointed out the serial 10000 default.
- 2026-12-17: shared checks `check_wp0` / `check_wp0_simscen` written and
  passing on main and branch. WP1 started as a background agent in its own
  worktree. WP2 implemented: `solveree` is now a driver over six stage
  methods (code moved verbatim; the `KFInitState` quirk kept), plus
  `PreSolveFcn`/`PostSolveFcn` (empty defaults; pre may edit rows, post may
  not touch REE/StateEq; size and NaN guards). All compatibility checks
  bitwise; stage/hook tests 13/13.
- 2026-12-17: WP2 reviewed by an independent agent: no behavior difference
  on the no-hook path. Applied its guard suggestions: ObsEq/AuxEq NaN/Inf
  check after hooks (Status 0), class/sparsity/realness in the layout
  guard, hook properties typed `char` (a handle becomes its name), stage
  methods `Hidden`, docs (hooks must not modify obj; guard errors are
  programming bugs and stop the run). WP3 done: `kalmanfilter` with `LH0`
  keeps postlpdf bitwise; kf vendored as `private/kfstep.m`; SMC smoke
  (400 particles) identical on main and branch, log-MDD -399.9987448261.
