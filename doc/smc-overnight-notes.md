# SMC first-draft — overnight handoff notes

**Written:** 2026-09-25, unattended session (user asleep, accept-edits mode).
**Status:** complete first DRAFT, **NOT run, NOT validated.** No MATLAB was
executed. Nothing was pushed. The `perceived-policy-rule` project repo was not
touched. The four live estimations are unaffected (see "Safety" below).

Read this before running anything. It is the map of what I wrote, the
assumptions I made, and the things I could not verify without executing MATLAB.

---

## What was written

All in `~/matlab/vc-dsge/+DSGE/@Model/`:

| File | New/changed | Role |
| --- | --- | --- |
| `loglh.m` | **new** | Kalman log-likelihood alone (copy of the filter loop from `postlpdf`). Can reuse a precomputed `Mats`. |
| `postlpdf.m` | **UNCHANGED** | Deliberately left as-is (see Safety). SMC uses `priorlpdf`+`loglh` directly, not a modified `postlpdf`. |
| `smcmutate.m` | **new** | One RWMH mutation sweep for a block of particles at tempering level phi. The parallel unit. |
| `smc.m` | **new** | The driver: prior init, adaptive tempering, resampling, mutation, log-MDD, save, `NSeeds` replication, finalize (writes redux for `sim('PostDraws')`). |
| `smcdiagnostics.m` | **new** | Per-stage trace tables/plots + across-seed convergence (log-MDD dispersion, per-param spread). |

Plus doc/memory: `doc/smc-design.md` (design), this file, and
`.claude/memory/smc-plan.md` (updated).

---

## Safety — why the running jobs are not at risk

- **No existing file was modified.** `postlpdf.m` is byte-for-byte the original
  (I initially refactored it, then reverted — see below). All five relevant
  files are either new (`loglh.m`, `smcmutate.m`, `smc.m`, `smcdiagnostics.m`)
  or unchanged (`postlpdf.m`).
- SMC obtains the separate prior/likelihood it needs by calling `priorlpdf` and
  the new `loglh` **directly**, never through a modified `postlpdf`. Since MATLAB
  reloads changed `.m` files on the next call, leaving `postlpdf` untouched
  removes any chance of perturbing a live estimation or the standard MCMC path.
- `loglh.m` duplicates the Kalman filter loop from `postlpdf` (same arithmetic,
  same normalization). The small cost is a duplicated loop until a later,
  jobs-are-finished cleanup optionally routes `postlpdf` through `loglh`.
- **Verify at runtime** (cheap, not a correctness risk): that
  `priorlpdf(expandparam(x)) + loglh(expandparam(x))` equals `postlpdf(x)` for a
  few `x` (see Phase 5 step 1). This checks `loglh` copied the loop faithfully.

---

## Validation plan (Phase 5) — do this first, on `example/mydsge`

1. **loglh faithfulness** (must pass before anything else): confirm that the
   new `loglh` reproduces the likelihood piece of `postlpdf`:
   ```matlab
   setpath; load('example/mydsge/mydsge')   % or wherever the built model is
   x  = model.Post.Mode;
   xf = model.expandparam(x);
   a  = model.postlpdf(x);
   b  = model.priorlpdf(xf) + model.loglh(xf);
   [a, b, a-b]     % third number must be ~0 (to ~1e-9)
   ```
   Also test a non-solving draw: `loglh` should return -inf and `postlpdf` -inf.

2. **Smoke test SMC small**:
   ```matlab
   c=parcluster('Processes'); c.NumWorkers=4; c.parpool(4); clear c
   op.SMC.NParticles = 500; op.SMC.NMHSteps = 2; op.SMC.Verbose = 1;
   model.smc(op.SMC)
   ```
   Watch the per-stage log: phi should climb 0->1 over some tens of stages, ESS
   should hover near the target after resampling, acceptance should settle near
   ~0.25 as cTune adapts, log-MDD should be finite.

3. **Agreement with RWMH**: run the example's MCMC (already modernized in
   `example/estimatedsge.m`) and compare posterior means/SDs and the log-MDD
   (`analyzepost` reports `Post.LogMgLikelihood`; SMC reports `run.LogMDD`).
   They should agree within Monte Carlo error. This is the real correctness
   test.

4. **Replication**: `op.SMC.NParticles=1000; op.SMC.NSeeds=3; model.smc(op.SMC)`
   then check `model.Post.SMCSample.Convergence` — log-MDD sd small, no flagged
   params.

Only after the example passes should this be tried on a `perceived-policy-rule`
spec.

---

## Assumptions I made (verify these)

1. **`priordraw` returns the FULL param vector** (Param.N x N) and I subset with
   `Post.EstimateIdx`. Confirmed from `makepriorsample.m`/`priordraw.m` reading,
   but double-check the row dimension at runtime.
2. **Redux file schema** = `{N, Param, LPDF}` with `Param` in *estimated,
   unexpanded* space, because `postdraw.m` does
   `expandparam(draws.Param(:,...))`. `smcfinalize` writes exactly this and sets
   `Post.MCMCSample.FileNameRedux` so `postdraw` (hence `sim('PostDraws')`)
   works. Verify `sim('PostDraws')` runs after SMC.
3. **`kf` signature** in `loglh` is copied verbatim from the old `postlpdf`
   (`[stt,sigtt,lh,ObsVarhat]=kf(...)`, `lh*[1;1]`). Unchanged, so should match.
4. **`updateoptions`, `TimeTracker`, `gcp`** are all available on the path (used
   elsewhere in the package). Yes for the first two; `gcp` needs the Parallel
   Computing Toolbox (already used by `mcmc`).
5. **`Post` is a plain struct** — dynamic `Post.SMCSample.*` writes are fine
   (same as `Post.MCMCSample`). Confirmed: `Model.m` declares `Post` untyped.

---

## Known limitations / TODOs (not blockers, but review)

- **`Resume` option is declared but not implemented** in `smc.m` (state is saved
  each run to `<tag>-state.mat`, but re-entry logic is a stub). Fine for now;
  SMC runs are short relative to the old multi-day chains.
- **`unique(X','rows')` for the unique-particle fraction** is O(N log N) each
  stage and compares exact doubles; it is a rough health metric, not exact.
  Acceptable, but if N is very large consider sampling.
- **Weighted-covariance mutation proposal** uses the whole-cloud covariance
  (Herbst-Schorfheide style). No blocking (Chib-Ramamurthy) yet — a later
  enhancement if mixing is poor in high dimension.
- **`choosephi` bisection** targets ESS relative to *current* ESS. Standard, but
  the very first step (uniform weights, ESS=N) can take a large jump; watch
  stage 1 in the smoke test.
- **`analyzepost`-style plots/report** are not produced by SMC (only
  `smcdiagnostics`). If you want the full prior-posterior PDF panels and LaTeX
  report, we can route the SMC redux draws through the existing `analyzepost`
  later.
- **log-MDD accuracy** is the single most error-prone quantity. The accumulation
  `logMDD += logsumexp(logW + dphi*loglik)` is the textbook estimator, but the
  agreement-with-RWMH test (Phase 5 step 3) is what actually certifies it.
- I did **not** run `checkcode`/lint. Please run MATLAB `checkcode` on the five
  files; I wrote defensively but cannot catch a typo without executing.

---

## Suggested next actions when you're back

1. Run Phase 5 steps 1-2 on `example/mydsge` (fast).
2. If equivalence + smoke test pass, run steps 3-4 (agreement + replication).
3. Report back the per-stage log and the RWMH-vs-SMC comparison; I'll fix
   whatever the validation surfaces.
4. Once green on the example, decide whether to try a `perceived-policy-rule`
   spec (only after the current four runs finish, to avoid contention).

Nothing here is committed yet — the working tree has the five changed/new files
plus this note. Commit when you've had a chance to review.
