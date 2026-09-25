# Adding Sequential Monte Carlo (SMC) to vc-dsge — design & rationale

**Status:** design only — NO code written yet. This document captures the full
discussion and a concrete implementation plan so the work can be picked up
later and executed directly.

**Author of decisions:** Vasco Cúrdia. **Drafted:** 2026-09-25.

---

## 0. TL;DR

- **Goal:** add a Sequential Monte Carlo (SMC) posterior sampler to vc-dsge as a
  drop-in alternative to the existing RWMH/MCMC estimator, motivated by
  irregular (cliff-shaped / possibly multimodal) posteriors and very large draw
  counts (millions) in the `perceived-policy-rule` project.
- **Where:** in **vc-dsge** (`+DSGE/@Model/`), alongside `mcmc.m`/`mcmcchain.m`.
  SMC is a generic estimator, not model-specific, so it belongs in the toolbox.
- **Validate against:** the bundled **`example/mydsge`** model (18 params, 3
  observables) — small and fast — before running on the heavy
  `perceived-policy-rule` specs.
- **No change to existing code.** The likelihood/prior separation SMC needs is
  provided by a new `loglh` helper; SMC calls `priorlpdf`+`loglh` directly.
  `postlpdf.m` is left untouched so the running jobs cannot be affected. (An
  optional backward-compatible `postlpdf` refactor to remove the duplicated
  filter loop can happen later — see §4.2.) Everything is purely additive.
- **Julia vs MATLAB:** decided to stay in MATLAB and add SMC here. Julia was
  considered and set aside (see §6). The two decisions are orthogonal; SMC
  delivers the robustness/parallel-scaling wins without the migration risk.
- **Effort estimate:** ~4.5–6 working days of implementation + validation
  compute (see §7).

---

## 1. Motivation — why SMC, why now

The project's current estimator is Random-Walk Metropolis-Hastings (RWMH). The
posteriors of the perceived-policy-block specs (`nk1yjt`, `nk1yjtsp`,
`nk1yjtbl`, `nk1yjtblsp`) are irregular: cliff-shaped ridges and plausible
multimodality. On such posteriors the RWMH workflow is fragile and expensive:

- a single global proposal covariance cannot be good everywhere;
- mode-finding (`maxpost`) can land on or near a cliff, giving a poor Hessian to
  seed the chain;
- convergence must be babysat (R-hat across chains, augment if not there yet);
- reliable inference needs millions of draws per spec.

SMC (Herbst & Schorfheide 2014; Chib–Ramamurthy; Creal) addresses exactly these
pain points:

- **Robust to irregular posteriors** — a *population* of particles is tempered
  from the prior to the posterior, so it does not depend on a good starting
  point and copes with multimodality far better than a single chain.
- **Self-tuning** — the proposal covariance and scale are re-estimated at every
  tempering stage from the current particle cloud, automating the manual
  jump-calibration loop.
- **Parallel-friendly** — particles are independent within a stage, so they
  parallelize across workers better than a handful of long serial chains.
- **Free marginal likelihood** — SMC produces the log marginal data density
  (log-MDD) as a by-product, enabling direct model comparison across the four
  spec variants (something the RWMH pipeline does not give).

---

## 2. The current RWMH workflow (what SMC replaces)

The project `est_*` scripts implement a mature, hand-supervised, multi-stage
workflow (see `perceived-policy-rule/estimation/est_nk1yjt*_*.m`):

1. `maxpost` → posterior mode + Hessian (proposal covariance seed).
2. **Stage 1:** short MCMC (~200k) seeded from mode/Hessian. `calibratemcmc`
   tunes the jump scale to hit a target rejection rate (~65–85%; the user aims
   ~80% acceptance region), rebuilds the proposal covariance from the draws.
3. **Stage 2:** larger MCMC (~400k) with the tuned proposal; update covariance
   again.
4. **Stage 3:** final long run (1m–several m) for the actual inference.
5. Convergence checked manually (`mcmcconvergence`, R-hat across chains); augment
   chains (`op.MCMC.Augment=1`) if not converged.

Key vc-dsge machinery this relies on (all reusable by SMC):

| Piece | File | Role |
| --- | --- | --- |
| Posterior log-pdf | `postlpdf.m` | prior + solveree/gensys + Kalman filter loop |
| Prior log-pdf | `priorlpdf.m` / `priorpdf.m` | prior density alone |
| Prior sampling | `priordraw.m`, `makepriorsample.m` | prior draws (filters `solveree` failures via `LPDFCorrection`) |
| Posterior draws | `postdraw.m` | resample from stored posterior |
| RE solution | `solveree.m` | gensys / fast-JW with fallback; Kalman matrices |
| RWMH driver | `mcmc.m` | `parfor` over `NChains`, calls `mcmcchain` |
| RWMH kernel | `mcmcchain.m` | the inner MH loop (streams draws to disk) |
| Jump calibration | `calibratemcmc.m` | adaptive scale search to hit target rejection rate |
| Convergence | `mcmcconvergence.m` | R-hat etc. |

**Critical seam:** every estimator talks to the model through `postlpdf(obj,x)`
only. It does not care about gensys or the Kalman filter internals. SMC plugs in
at exactly this seam.

---

## 3. How the workflow changes under SMC

SMC collapses steps 2–5 (the staged, hand-tuned restart loop) into a **single
`model.smc(op.SMC)` call**:

| Current RWMH step | Under SMC |
| --- | --- |
| `maxpost` | **Optional** (nice for reporting; not needed to sample) |
| 200k tune stage | **Gone** — folded into early tempering stages |
| Manual covariance update ×2 | **Gone** — automatic every stage |
| Acceptance-rate eyeball (~80%) | **Automatic** — per-stage adaptive scaling (target ~0.25, see note) |
| 400k intermediate stage | **Gone** |
| Final 1m–several m | Replaced by "N particles × mutation steps," self-sized |
| R-hat across chains + augment | Replaced by **stability across independent seeded runs** (see §5) |
| `model.sim(...,'PostDraws')` | **Unchanged** (particles are weighted draws) |

**Acceptance-rate note.** RWMH-within-SMC targets a *low* acceptance (~0.2–0.3,
big moves), NOT the ~0.8 heuristic used for a single long chain. Different
regime — do not carry the 0.8 target over.

**On "convergence."** SMC has no long chain to mix, so there is no burn-in,
trace-plot, or R-hat-over-time question. Instead:

- *Within a run*, health is monitored automatically via ESS and mutation
  acceptance (both load-bearing in the algorithm).
- *Across runs*, convergence/accuracy is judged by **replication**: run SMC a
  few times with different seeds (independent, embarrassingly parallel) and
  confirm the posterior moments and the log-MDD agree. This replaces the
  R-hat/augment loop. You do not "augment" an SMC run; if accuracy is
  insufficient you increase particle count (or mutation steps) and relaunch.

---

## 4. Implementation plan

### 4.1 Location & compatibility

- Code lives in **`~/matlab/vc-dsge/+DSGE/@Model/`**, next to the MCMC methods.
- Develop and validate against **`example/mydsge`** (fast), then the
  `perceived-policy-rule` specs.
- **Only touch to shared, in-use code:** backward-compatible `postlpdf` split.
  Must not disrupt any running estimation.

### 4.2 Likelihood/prior separation — PURELY ADDITIVE (postlpdf untouched)

SMC tempers only the likelihood: `phi*loglik + logprior`, so it needs the prior
and likelihood separately. `postlpdf.m` computes them fused.

**Decision (2026-09-25): do NOT modify `postlpdf.m`.** While the four project
estimations are running, editing `postlpdf` is an avoidable risk — MATLAB
reloads changed `.m` files on the next call, so any subtle error would corrupt a
live run. Instead the separation is achieved purely additively:

- New helper **`loglh(obj,x,op)`** — the Kalman likelihood alone (a copy of the
  filter loop from `postlpdf`, byte-for-byte in the arithmetic, with the same
  `(2*pi)` normalization). Can optionally reuse a precomputed `Mats`.
- SMC code (`smc.m` init, `smcmutate.m`) evaluates the tempered target as
  `priorlpdf(expandparam(x)) + phi*loglh(expandparam(x))` directly. It never
  calls a modified `postlpdf`.
- `postlpdf.m` is left exactly as-is. **Zero possibility of affecting the
  running jobs or the standard MCMC path.**

Optional later cleanup (after the jobs finish and validation passes): refactor
`postlpdf` to call `loglh` internally (with a backward-compatible `ReturnParts`
option) to remove the duplicated filter loop. Not required for SMC to work.

### 4.3 New files (all additive, in `+DSGE/@Model/`)

| File | Role | Mirrors |
| --- | --- | --- |
| `smc.m` | Public driver: tempering outer loop, orchestration, save/resume, diagnostics, final report | `mcmc.m` |
| `smcmutate.m` | One RWMH mutation sweep for a block of particles at level phi (parallel kernel, returns in-memory — no disk streaming) | `mcmcchain.m` |
| `smcdiagnostics.m` | Per-stage + across-seed diagnostics and plots | `mcmcconvergence.m` |
| `loglh.m` (helper) | Kalman likelihood alone, factored from `postlpdf` | — |

Plus a `Post.SMCSample` struct on the model (parallel to `Post.MCMCSample`) to
store state/results.

### 4.4 `op.SMC` options (defaults tuned to ~40 params / 10 workers)

```
op.NParticles      = 4000;    % main knob (replaces NDraws across stages)
op.NPhi            = [];       % [] = adaptive tempering (recommended)
op.ESSTargetTemper = 0.95;     % choose next phi so ESS = 0.95 * current ESS
op.ESSThreshResamp = 0.5;      % resample when ESS < 0.5 * NParticles
op.NMutate         = 1;        % RWMH sweeps per particle per stage
op.NMHSteps        = 3;        % MH steps within a sweep (H-S "Nmh")
op.TargetAccept    = 0.25;     % mutation target (~0.2-0.3, NOT 0.8)
op.CTune           = 0.5;      % initial mutation scale (adapts)
op.NBlocksPar      = 10;       % particle blocks across workers (= NumWorkers)
op.Lambda          = 2;        % fixed-schedule bend if NPhi set: phi_n=(n/N)^lambda
op.NSeeds          = 1;        % >1 => independent replicate runs for convergence
op.Resume          = 0;
```

### 4.5 `smc.m` algorithm

```
1. Initialize: particles theta_i ~ prior (reuse priordraw / makepriorsample,
   which already filter solveree failures via LPDFCorrection). Weights W_i=1/N.
   Precompute loglik_i, logprior_i for all i (parfor).
2. phi = 0; n = 0.
3. While phi < 1:
   a. TEMPER: bisection on delta-phi so ESS(new weights) =
      ESSTargetTemper * ESS(now), capped at phi=1. Incremental weight
      w_i ~ exp((phi_new - phi) * loglik_i).
   b. Update W_i, normalize. Accumulate log-MDD increment:
      logMDD += log( sum_i W_i * exp((phi_new - phi) * loglik_i) ).
   c. RESAMPLE if ESS < ESSThreshResamp * N (systematic resampling); reset W=1/N.
   d. MUTATE: build proposal covariance Sigma from current weighted particle
      cloud; parfor over NBlocksPar particle blocks -> smcmutate at level
      phi_new, NMHSteps each. Collect acceptance rate.
   e. ADAPT scale: c <- c * f(mean accept vs TargetAccept) (H-S logistic rule).
      This is the automated version of the manual jump calibration.
   f. phi = phi_new; n = n+1; log stage diagnostics; save state (resume point).
4. Final weighted particle cloud = posterior sample, written in the format
   postdraw/sim expect, so model.sim(...,'PostDraws') is UNCHANGED.
```

**Parallelism (required in example too):** step (d)'s `parfor` over particle
blocks reuses the existing `parcluster('Processes')` / `parpool` setup exactly
as the MCMC path does. Particles within a stage are independent, so worker
utilization is better than a few long serial chains.

### 4.6 `smcmutate.m`

Essentially `mcmcchain`'s inner MH loop, stripped to: given a block of
particles, their current `(loglik, logprior)`, level phi, proposal covariance
Sigma, and `NMHSteps` — run RWMH against target `phi*loglik + logprior`, return
updated particles + per-particle new `(loglik, logprior)` + accept count. Reuses
`loglh` and `priorlpdf`. Returns in memory to `smc.m` (no per-block file I/O,
unlike `mcmcchain`).

### 4.7 `est_*` integration (project side, later)

The staged `for s=1:3` block in each `est_*` file collapses to:

```matlab
%% SMC
vcdiary([specname,'-smc'])
tt.start('smc')
op.SMC.NParticles = 4000;
op.SMC.NSeeds     = 3;        % convergence via replication
model.smc(op.SMC)
save([specname,'-smc'])
model.sim(op.sim,'Dist','PostDraws')   % unchanged
save(specname)
tt.stop('smc')
diary off
```

`maxpost` above it becomes optional (keep for reporting).

---

## 5. Diagnostics — `smcdiagnostics.m`

### A. Per-stage (logged live, stored in `Post.SMCSample.Trace`)

| Diagnostic | Tells you | Analog to current workflow |
| --- | --- | --- |
| phi schedule (phi_n vs n) | How hard the posterior is; crawling phi => trouble | (new) |
| ESS before/after resample | Weight degeneracy; core health metric | (new) |
| # resample events & at which phi | Where the posterior "bites" | — |
| Mutation acceptance / stage | Proposal quality | the "hit ~80%" check — now automatic |
| Adaptive scale c_n | How the proposal self-tunes | manual jump rescale |
| Unique-particle fraction | Post-resample diversity (low => raise N or NMHSteps) | trace-plot mixing intuition |
| Running log-MDD | Marginal likelihood accumulating | new — free model comparison |

### B. Across-seed (when `NSeeds>1`) — replaces R-hat/augment

| Diagnostic | Convergence verdict |
| --- | --- |
| **log-MDD mean ± sd across seeds** | The Herbst–Schorfheide accuracy gauge. Tight sd => enough particles. Primary "converged?" number. |
| Posterior mean/quantile spread across seeds, per param | Direct analog of R-hat: do independent runs agree? |
| Max/worst-param disagreement flag | One-glance pass/fail |

Helper `smccompareseeds` (or a mode of `smcdiagnostics`): takes N seeded runs,
prints log-MDD dispersion + per-param cross-seed moment table, flags any param
whose cross-seed spread exceeds tolerance. This is the "launch a few, confirm
they agree" step — parallel, stateless, no augmenting.

**Plots:** phi-vs-stage, ESS-vs-phi, acceptance-vs-phi, scale-vs-phi, and
cross-seed posterior overlays.

---

## 6. Julia vs MATLAB — the decision and the reasoning

**Decision: stay in MATLAB; add SMC to vc-dsge. Julia set aside (not rejected
forever, but a separate, later, bigger question).**

Discussion summary:

- **Why Julia was considered:** speed on millions of draws; gradient-based
  samplers (NUTS/HMC via Turing.jl / AdvancedHMC) via automatic differentiation;
  a modern ecosystem (Symbolics.jl + build_function mirrors vc-dsge's `genmats`).
- **Why vc-dsge is already well-suited:** `genmats` does the symbolic Jacobian
  work **once at setup** and emits a purely numeric matrix-filling function
  `mats(theta)`. After setup everything is numeric — AD-friendly and a near
  1:1 match for a Symbolics.jl + build_function port. The model is linear; the
  estimator talks to the model only through `postlpdf`. Architecture is clean.
- **The one genuinely hard part of a Julia port:** differentiating through
  gensys / the QZ (generalized Schur) decomposition — needs an implicit-function
  adjoint / custom ChainRules. This is the main risk and the main reason
  gradient-based sampling is not free.
- **On NY Fed's DSGE.jl:** it does **NOT** use Turing/NUTS by default. It uses
  **RWMH and SMC** — both gradient-free. So the marquee Julia advantage
  (gradients/NUTS) is not what the reference DSGE package leans on anyway.
- **Key insight:** **SMC is gradient-free.** It sidesteps the gensys-adjoint
  problem entirely while delivering the robustness and parallel-scaling wins that
  actually hurt the project. So the high-ROI, low-risk move is SMC-in-MATLAB;
  Julia/NUTS remains a distinct, optional, later bet whose principal added value
  (gradients) SMC does not even require.
- **Frontend-over-DSGE.jl option** (build a friendly wrapper around NY Fed's
  package) was considered and dis-preferred: it cedes control of what happens
  under the hood.
- **Agent-assisted migration feasibility:** plausible in principle given the
  clean architecture, but the revalidation burden (matching a known-good
  posterior) and the gensys-adjoint risk make it a poor first move relative to
  adding SMC in place.

**Bottom line:** SMC and Julia are orthogonal. Adding SMC to vc-dsge fixes the
sampling pain (irregular posteriors, parallel scaling, model comparison via MDD)
without leaving MATLAB or taking on migration risk. Do SMC first.

---

## 7. Effort estimate

| Phase | Work | Time |
| --- | --- | --- |
| 1 | `postlpdf` split + `loglh` helper; verify old callers unaffected | ~0.5 day |
| 2 | `smc.m` core loop (adaptive temper, resample, MDD) + `smcmutate.m` | ~1.5–2 days |
| 3 | `smcdiagnostics.m` + cross-seed comparison + plots | ~1 day |
| 4 | Wire `Post.SMCSample`, save/resume, `sim('PostDraws')` compatibility | ~0.5–1 day |
| 5 | Validate on `example/mydsge`, then a project spec: SMC posterior vs known-good RWMH posterior; check agreement | ~1 day + compute |

**Total ≈ 4.5–6 working days** + validation compute. ~70% of the plumbing
already exists. **Biggest risk:** getting the log-MDD accumulation and the
resample-weight bookkeeping exactly right — phase 5 (agreement with a known-good
RWMH posterior) is designed to catch this.

---

## 8. Open items / decisions already made

- [x] Build in vc-dsge (not the project repo). **Confirmed.**
- [x] `postlpdf` split is acceptable, must be backward-compatible. **Confirmed.**
- [x] Validate against `example/mydsge` (fast). **Confirmed.**
- [x] Use parallel (`parfor`/`parpool`) throughout, including the example.
      **Confirmed.**
- [ ] Coding to happen later — this document + updated example + repo memory are
      the "ready to go" deliverables for now.

---

## 9. References

- Herbst, E. & Schorfheide, F. (2014), "Sequential Monte Carlo Sampling for DSGE
  Models," *Journal of Applied Econometrics*. (Adaptive tempering, ESS-based
  resampling, adaptive mutation scaling, log-MDD estimation — the blueprint.)
- Herbst, E. & Schorfheide, F. (2015), *Bayesian Estimation of DSGE Models*,
  Princeton. (Ch. on SMC.)
- Creal, D. (2012), "A Survey of Sequential Monte Carlo Methods for Economics and
  Finance."
- Chib, S. & Ramamurthy, S. (2010), "Tailored randomized block MCMC methods for
  DSGE models." (Blocking ideas for the mutation step.)
- NY Fed DSGE.jl — reference implementation of RWMH + SMC for DSGE models.
