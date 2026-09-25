---
name: estimation-architecture
description: vc-dsge estimation seams — postlpdf, genmats, the MCMC path, and the test model
metadata:
  type: reference
---

Key facts for working on estimators in vc-dsge (`+DSGE/@Model/`):

- **The estimator seam is `postlpdf(obj,x)`** — it computes prior log-pdf
  (`priorlpdf`), solves the model (`solveree`: gensys or fast-JW with fallback),
  then runs a Kalman filter loop accumulating the log-likelihood. Returns `-inf`
  on bad RE status. Every sampler (RWMH, and the planned SMC — see [[smc-plan]])
  talks to the model only through this function. It knows nothing of gensys /
  Kalman internals.
- **`genmats`** does symbolic declaration + Jacobians ONCE at setup, emitting a
  purely numeric matrix-filling `mats(theta)`. Post-setup everything is numeric.
  Model is linear.
- **MCMC path:** `mcmc.m` (driver: `parfor jChain=1:NChains` -> `mcmcchain`) ->
  `mcmcchain.m` (RWMH inner loop, streams draws to disk in blocks) ->
  `calibratemcmc.m` (adaptive jump-scale search to hit a target rejection rate,
  ~65-85%) -> `mcmcconvergence.m` (R-hat etc.) -> `mcmcredux`/`postdraw`.
- **Prior sampling:** `priordraw` / `makepriorsample` draw from the prior and
  filter `solveree` failures via `Prior.LPDFCorrection`. `postdraw` resamples
  the stored posterior (used to seed later MCMC stages).
- **Prior spec codes** (in `model.Param`): 'C' calibrated, 'B' Beta, 'G' Gamma,
  'N' Normal, 'IG1' Inverse-Gamma type 1.
- **Test/validation model:** `example/mydsge` — 18 params, 3 observables, small
  and fast. `example/setupdsge.m` builds it; `example/estimatedsge.m` estimates
  it (now mirrors the mature staged workflow with a parallel pool). Exercise new
  estimator code here before the heavy `perceived-policy-rule` specs.
- **Parallel:** use `parcluster('Processes')` + `parpool`; chains (and planned
  SMC particles) run under `parfor`.
