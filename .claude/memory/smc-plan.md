---
name: smc-plan
description: SMC posterior sampler for vc-dsge — UNVALIDATED first draft written 2026-09-25; full design in doc/smc-design.md
metadata:
  type: project
---

**Status update (2026-09-25, overnight): a full first DRAFT of the SMC code is
written but NOT YET RUN/VALIDATED.** See `doc/smc-overnight-notes.md` for the
handoff (what was written, assumptions, TODOs before running). Files ADDED (all
new, nothing existing modified): `loglh.m`, `smcmutate.m`, `smc.m`,
`smcdiagnostics.m`. **`postlpdf.m` was deliberately left UNCHANGED** — to avoid
any risk to the four running jobs, SMC calls `priorlpdf`+`loglh` directly rather
than a refactored `postlpdf`. (An optional backward-compatible `ReturnParts`
refactor of `postlpdf` can be done later once jobs finish.) Next step is
validation on `example/mydsge` (Phase 5), which requires running MATLAB — not
yet done.

**Original plan.** Add a Sequential Monte Carlo (SMC) posterior sampler to
vc-dsge as a drop-in alternative to the RWMH/MCMC estimator. Motivation:
irregular (cliff-shaped / multimodal) posteriors and millions-of-draws cost in
the `perceived-policy-rule` project.

**The full design, rationale, diagnostics spec, effort estimate, and the
Julia-vs-MATLAB discussion live in `doc/smc-design.md` in this repo. Read that
first.** Summary of decisions:

- Build in vc-dsge (`+DSGE/@Model/`), NOT the project repo — SMC is generic.
- Validate against `example/mydsge` (fast: 18 params, 3 obs) before project specs.
- Only intrusive change to existing code: **backward-compatible split of
  `postlpdf`** so likelihood and prior evaluate separately (SMC tempers the
  likelihood only). Add `op.ReturnParts` (default 0 = unchanged behavior);
  factor Kalman loop into a `loglh` helper.
- New files (additive): `smc.m` (driver, mirrors `mcmc.m`), `smcmutate.m`
  (RWMH mutation kernel, mirrors `mcmcchain.m` but in-memory), `smcdiagnostics.m`
  (per-stage + across-seed diagnostics), `loglh.m` helper. Plus a
  `Post.SMCSample` struct.
- Algorithm: adaptive tempering (bisection to hold ESS target), systematic
  resampling on ESS<0.5N, adaptive-scale RWMH mutation (target accept ~0.25,
  NOT 0.8), log-MDD accumulation. Herbst-Schorfheide 2014 is the blueprint.
- Parallel throughout (`parfor` over particle blocks, reuse
  `parcluster('Processes')`/`parpool`) — including the example.
- Convergence: no R-hat/augment. Within-run = ESS + acceptance (automatic).
  Across-run = replication (`NSeeds>1`): independent seeded runs must agree on
  posterior moments and log-MDD.

**Effort ~4.5-6 working days** + validation compute. ~70% of plumbing exists.
Biggest risk: log-MDD accumulation + resample-weight bookkeeping — validate
against a known-good RWMH posterior (phase 5).

**Also done this session (2026-09-25):** modernized `example/estimatedsge.m` to
mirror the project's mature workflow (explicit parallel pool, MaxPost guard,
staged MCMC with skip/augment logic + `NDrawsKeep`, scaled down to run fast),
with a commented SMC block showing the intended future call. See
[[estimation-architecture]].
