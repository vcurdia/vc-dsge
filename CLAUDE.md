# vc-dsge

Object-oriented MATLAB toolbox to simulate and estimate DSGE models, including
Bayesian estimation via MCMC. Central class: `DSGE.Model` (in `+DSGE/@Model/`).
See `README.md` for setup, dependencies, and the class overview.

## Branch `redesign-projections-regimes` (current work on this branch)

This checkout is the redesign worktree (`~/matlab/vc-dsge-redesign`). The
work is the projections + regimes redesign of vc-dsge (including
`perfectforesightree.m`, moved here from vc-tools on 2026-12-17). **Read `doc/redesign-progress.md` first**,
then `doc/redesign-projections-regimes.md` (design, naming convention,
compatibility rules, work packages). Never edit the main checkouts
`~/matlab/vc-dsge` / `~/matlab/vc-tools`, and never merge or push `main`.
Update, commit and push the progress file at every stopping point.

## Project memory

Durable memory lives in `.claude/memory/` (git-tracked). Start by reading
`.claude/memory/MEMORY.md` — it indexes the notes. Current focus:

- `smc-plan.md` — **planned work (not yet coded):** add a Sequential Monte
  Carlo (SMC) posterior sampler alongside the RWMH/MCMC estimator. The full
  design, rationale, and the Julia-vs-MATLAB discussion live in
  `doc/smc-design.md` in this repo. Read that before implementing.

## Key architecture notes for agents

- The estimator talks to the model ONLY through `postlpdf(obj,x)` — prior +
  `solveree` (gensys / fast-JW with fallback) + Kalman filter loop. New
  samplers plug in at this seam.
- `genmats` does symbolic Jacobian work ONCE at setup and emits a purely
  numeric `mats(theta)`. After setup, evaluation is all numeric.
- MCMC path: `mcmc.m` (driver, `parfor` over chains) -> `mcmcchain.m` (RWMH
  kernel) -> `calibratemcmc.m` (jump-scale tuning) -> `mcmcconvergence.m`.
- Test/validation model: `example/mydsge` (18 params, 3 observables) — small
  and fast. Set up with `example/setupdsge.m`, estimate with
  `example/estimatedsge.m`. Always exercise new estimator code here first.
- Use parallel (`parfor` / `parcluster('Processes')` + `parpool`) throughout,
  including in the example.
