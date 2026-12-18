# vc-dsge redesign: projections and regimes

**Branch:** `redesign-projections-regimes`, in both `vc-dsge` and `vc-tools`.
**2026-12-17 update:** `perfectforesightree.m` moved from vc-tools to the
vc-dsge repo root, on `main` in both repos (code unchanged; vc-tools keeps a
frozen `perfectforesightree_old.m`). So all redesign code work, WP1
included, is now in vc-dsge; the vc-tools branch carries no code changes.
**Worktrees on Vasco's workstation:** `~/matlab/vc-dsge-redesign` and
`~/matlab/vc-tools-redesign`. The main checkouts `~/matlab/vc-dsge` and
`~/matlab/vc-tools` stay on `main` and are used by every live project.
**Decided:** 2026-12-17 (Vasco). The full discussion is in Vasco's notes:
`~/notes/unrestricted/journal/2026-12-17-vc-dsge-redesign-projections-and-regimes.org`
and `journal/2026-12-17-vc-dsge-changes-for-expected-policy-rule.org`.
**Status and next steps:** `doc/redesign-progress.md`. Read it first.

This document is self-contained, so a session that can't read the notes can
still work from it.

---

## 1. Why

Two needs from projects lead to one redesign:

1. **Projections** (perceived-policy-rule). Some expectations are not
   expectations of the model being solved:
   - expectations under a *switched regime*, e.g. agents put probability
     chi on an absorbing switch to a perceived policy rule next period;
   - *forecast observables* at long horizons (1-, 5-, 10-year average
     inflation surveys).

   Today these need chains of forecast states (one state and one
   expectational error per horizon), a parallel "perceived block" that gets
   the initial condition or the continuation wrong, or hand-edited matrix
   rows.
2. **Regimes** (sim-scenarios, monetary-policy-natural-rate, simulated
   expectations). Several kinds of simulation are needed:
   - ZLB/ELB under perfect foresight, where the regime sequence is found by
     guess-and-verify;
   - rule or model changes after a date T, anticipated or not.

   Today sim-scenarios builds the ELB regime by overwriting the policy-rule
   row by row number (`sim/ModelSim.m`, around lines 742 and 945–1000). The
   bound `elbcrit` is computed outside the model, and `perfectforesightree`
   is rerun over the full horizon at every ELB iteration.

Both are additive features built on one internal change: `solveree` split
into stages. Vasco decided to do the whole redesign once rather than patch
now and redesign later.

## 2. The math

### 2.1 Switched-regime projection (exact)
The switched regime S is absorbing and has no chi, so it is a self-contained
linear RE model. Its gensys solution is `y^S_t = G^S_1 y^S_{t-1} + G^S_2 e_t`.
Let `M` map the actual state vector `y_t` into the submodel's state slots,
and `S_z` select variable z. Then, for a switch at t+1 starting from the
actual state at t:

    E_t z^S_{t+h} = S_z (G^S_1)^h M y_t  ==  C^z_h y_t,   h >= 1

(plus a constant from `GBar^S`, which is zero in deviations). For a weighted
horizon, `C = S_z (sum_h w_h (G^S_1)^h) M`. Build the sum with a running
product of powers. Don't use `(I-G)^{-1}`, because G can have unit or
near-unit roots.

- **Validity off the equilibrium path (checked in the code).** In
  `gensysvb` and `fastgensysJaeWonvb`, `G1 = real(z*G0I*[tmat*b; 0]*z')`
  and `b*z' = Q*Gamma1`. So `G1*v` depends on `v` only through
  `Gamma1*v`. Applying `G^S_1` to `M y_t` (which is not on the submodel's
  equilibrium path) is therefore the correct stable forecast. A numerical
  check is still required (test P2).
- If the submodel is indeterminate, the draw is rejected (`Status=0`).
- C changes with the parameters, so it is recomputed for every draw. This
  is why genmats can't write it out as formulas.
- In the actual model, `C y_t` is a *contemporaneous* term with no
  expectational error, so gensys handles it as an ordinary term.

### 2.2 Actual-model projection
`E_t z_{t+h} = S_z G_1^h y_t`, where `G_1` is the actual model's own
solution. It is only allowed in `ObsEq` and `AuxEq` rows, which don't feed
back into the dynamics. In a `StateEq` it would be circular, so it is an
error there. It is added after gensys and before the Kalman-filter
quantities are built.

### 2.3 Regimes and perfect foresight
A regime is the same `StateVar` with some `StateEq` replaced. With a known
regime sequence and a terminal (absorbing) regime solved by gensys, the
time-varying solution comes from the backward recursion in
`perfectforesightree.m` (vc-dsge root; in vc-tools until 2026-12-17). The ELB is an endogenous regime sequence,
found by guess-and-verify.

## 3. Naming convention (Vasco, binding)

Every variable that appears in an equation ends in **exactly one** timing
suffix: `_t` (t), `_tL` (t-1) or `_tF` (t+1, E_t). Any other qualifier
(perceived, switched regime, horizon) is part of the **name**, never of the
suffix. So there are no tokens like `x_tS`.

- Belief states keep a `p` in the name: `ximp_t`, `pistarp_tL`, `Rap_t`.
- A projection variable is a *declared name*. Example: `xp` is declared as
  "x under regime S".
  - `xp_tF` means `E_t x^S_{t+1}`.
  - `xp_t` means h = 0, i.e. the actual `x_t`.
  - `xp_tL` is an error.
- Multi-horizon projections are their own declared names, used with `_t`.
  Examples: `pif4p_t` = `E_t pi^S_{t+4}`; `pi5yp_t` = 20-quarter average.
- Consequence: existing equation text barely changes. In
  `'(1-chih)*x_tF + chih*xp_tF'` and
  `'cpiha + 400*thetacpih*(pif4p_t + ximecpihp_t) - SPFCPIH4_t'`, only the
  declarations change (projections instead of states).

## 4. What the code does now (facts the design relies on)

- `solveree.m` is one block:
  1. `obj.mats(x,op)`;
  2. NaN/Inf checks;
  3. fast gensys, then falls back to gensysvb → `Mats.REE` (`eu` check);
  4. `Mats.KF` (`StateVarBar`, `ObsVarBar = HBar + H*StateVarBar`, `s00`,
     `sig00` via `lyapcsdvb`);
  5. the full solution `gbar`, `g1 = [G1 0; H*G1 0; Phi*G1 0]`, `g2`.

  There is no step between the solve and the Kalman-filter quantities.
- Every consumer goes through `solveree`:
  - `postlpdf`, `loglh` (SMC), `irf`, `states`, `sd`, `vd`,
    `makepriorsample`, `dksmoother` (via the Mats it gets);
  - projects: perceived-policy-rule `sim/makesim.m` (`simfcn`), and
    sim-scenarios `sim/ModelSim.m` and `getstates.m`, which read
    `REE.G1/G2/GBar` directly.

  Direct `obj.mats(...)` calls only read `AuxParam`: `loadmcmcdraws:51`,
  `analyzepost:275`, and `pickmaxpost:44` / `maxpostreport:23` with
  `'SolveREE',0`.
- `postlpdf` repeats `loglh`'s filter loop line for line instead of calling
  it. `kf` comes from `~/matlab/sims/kf/kf.m`, an external dependency.
- **genmats static-row convention.** Rows with no lead (`cv`) are reduced to
  `Gamma0 = -Gamma1_orig`, `Gamma1 = Gamma4`, and their eta column is
  removed. Forward rows treat contemporaneous terms as the shifted "lag"
  block. So a projection coefficient must go into `Gamma0` for static rows
  and into `Gamma1` for forward rows, with the sign conventions in
  `genmats.m` lines 302–347. genmats knows the row type, which is why it
  should place these terms itself.
- Measurement errors are states. The filter has no `R` matrix.
- `DSGE.Model` is a handle class (`matlab.mixin.Copyable`) with public
  properties. `mats` stores a handle to a *named* function, which survives
  `save`/`load` and `parfor`.
- `perfectforesightree` (vc-dsge root since 2026-12-17; formerly vc-tools):
  - it uses `eval` for 5 matrices per period, and `pinv(Gamma0)` per period;
  - it always recurses over the full horizon;
  - it takes `REEend` (the terminal solution) as input, so gensys is already
    not rerun.
- Known subclass: `LSAP.Model` (`~/unrestricted/lsap-soe/sim/lib/+LSAP/@Model`).
  It overrides no solver methods; don't add method names that clash with it
  (`SetObsVar`, `SetStateVar`, `SetShockVar`, `SetObsEq`, `SetStateEq`,
  `SetModelName`).
- The SMC code (`smc.m`, `smcmutate.m`, `smcdiagnostics.m`, `loglh.m`) is an
  unvalidated first draft (see `doc/smc-overnight-notes.md`). Keep the
  signature of `loglh`, including passing in an already-solved Mats.

## 5. Compatibility rules (hard constraints)

1. Existing setups must generate **byte-identical** `mats_*.m`, apart from
   the timestamp line.
2. `solveree(x,varargin)` keeps its signature and fills the same `Mats`
   fields, with the same early returns and `Status` / `StatusMessage`
   behaviour.
3. New properties have empty defaults, so old saved models load and behave
   exactly as before. Nothing is renamed or removed.
4. `postlpdf`/`loglh` give **bitwise identical** results on the fixtures.
   Keep the summation order: `p = prior; p = p + lh_t ...; p = p - norm`.
5. Any vendored Kalman filter gets a name that doesn't clash with
   `sims/kf/kf.m`, e.g. a function in the package or under `private/`.
6. `perfectforesightree` keeps its signature and outputs (REE sequences equal
   to 1e-10).
7. Bitwise comparisons run on the same machine with
   `maxNumCompThreads(1)` (MKL results depend on the thread count; found
   in WP0). See `test/redesign/fixtures/MANIFEST.md`.
8. Never modify the main checkouts or `main`. Never merge or tag until Vasco
   says so (WP7).

## 6. Design

### 6.1 Staged solveree (internal; Tier 1)
```matlab
Mats = obj.evalmats(x,op);        % obj.mats(x,op) + NaN/Inf checks
Mats = obj.presolve(x,Mats,op);   % switched-regime projections; PreSolveFcn
Mats = obj.solvegensys(Mats,op);  % fast/regular gensys, eu
Mats = obj.postsolve(x,Mats,op);  % actual-model projections; PostSolveFcn
Mats = obj.kfmats(Mats,op);       % StateVarBar, ObsVarBar, s00, sig00
Mats = obj.fullsolution(Mats);    % gbar, g1, g2
```
- `solveree` runs the stages in order and returns early on `Status=0`,
  exactly as today.
- `PreSolveFcn` / `PostSolveFcn` are optional properties holding function
  *names* (char), signature `Mats = f(obj,x,Mats,op)`, as an escape hatch.
  The pre-solve stage may edit the Gamma, `ObsEq` and `AuxEq` rows; the
  post-solve stage may edit only `ObsEq` and `AuxEq` rows, never `REE`.
- Method names are proposals. Check them against `LSAP.Model` and the
  existing methods.

### 6.2 Kalman filter method
- **Done (WP3, 2026-12-17):** `[lh,StateVartt,SIGtt] =
  obj.kalmanfilter(Mats,data,op)`, options `LH0` (accumulator start,
  default 0) and `KeepStates` (default 1). `loglh` calls it with `LH0 = 0`;
  `postlpdf` calls it with `LH0 = prior` and `KeepStates = 0`, so its sum
  is `prior + lh_1 + ... - norm` as before. (`prior + loglh(x)` is *not*
  bitwise: up to 1e-9 apart on the fixtures.) The filter step is
  `private/kfstep.m`, a verbatim copy of `sims/kf/kf.m`, so vc-dsge no
  longer calls `sims/kf`.
- **Decided (Vasco, 2026-12-17): measurement errors stay as states; no
  `ObsEq.R` in this redesign.** Reason: `R` is not a filter-only change.
  `dksmoother` assumes no measurement noise (`Ft = Ht*P*Ht'`, draws only
  structural shocks), `kf` from `sims/kf` has no `R` argument, and
  `states`/`sd` read measurement errors from `draw.StateVar`/`ShockVar`.
  An `R` would need a vendored filter, a reworked smoother (`F = HPH'+R`,
  simulated measurement noise in the DK draw, smoothed measurement errors
  as a separate output) and new terms in `states`/`sd`, for the gain of a
  smaller state vector.
- **Possible future rework (not in this redesign):** move measurement errors
  out of the states via an optional `ObsEq.R` (empty default = today's
  behaviour, bitwise). Scope: the KF method (6.2), `dksmoother`, `states`,
  `sd`, and the ME declarations in specs. Worth it if state dimension
  becomes the bottleneck (e.g. many survey observables with ME). Keep the
  `kalmanfilter` interface able to take an `R` later.

### 6.3 Projections (Tier 2, part 1)
Declarations in the setup. **Decided (Vasco, 2026-12-17):**
- **One `Regime` struct for all regimes.** A switched-regime submodel is
  `model.Regime.S.Model` (a full `DSGE.Model` with the same `Param` list,
  saved inside the spec) plus `model.Regime.S.StateMap` (exceptions only).
  WP5's regimes of the same model use the same struct, with `.StateEq` row
  replacements by equation label instead of `.Model`. Alternatives
  considered: a separate `SubModel` property for projections (keeps the two
  features apart, but two places to list regimes), and S declared as row
  replacements + parameter overrides built by vc-dsge (less to maintain in
  setups, but less flexible: S may differ in more than rows).
- **Projections are a cell table** `model.Projections = {name, base,
  regime, horizons, weights; ...}`, like the `Param`/`StateVar` tables.
  Horizon-1 names are used as `xp_tF` (`xp_t` = the base variable);
  multi-horizon names only as `pif4p_t`; weights a scalar (all horizons)
  or a vector the length of the horizons. Alternative considered: an
  `addprojection(...)` method per projection (more explicit and
  extensible, but unlike the setup style).

```matlab
model.Regime.S.Model    = sub;                  % DSGE.Model, same Param list
model.Regime.S.StateMap = {'xim','ximp'; 'pistar','pistarp'; ...
                           'Ra','Rap'; 'Ra1','Ra1p'; ...};  % exceptions only;
                                                % identical names map by default
model.Projections = {...
%  name     base   regime  horizons  weights
  'xp',     'x',   'S',    1,        1;       % used as xp_tF (and xp_t = x_t)
  'pip',    'pi',  'S',    1,        1;
  'pif4p',  'pi',  'S',    4,        1;       % used as pif4p_t
  'pi5yp',  'pi',  'S',    1:20,     1/20;
  'pif4',   'pi',  'A',    4,        1;       % actual-model; ObsEq/AuxEq only
  };
```
- genmats parses projection tokens following the naming convention
  (`xp_tF` → h=1, `xp_t` → h=0 → the base variable itself, `pif4p_t` →
  the declared horizon weights). It takes the symbolic Jacobian of each
  equation with respect to each projection term and writes the coefficient
  vectors, as functions of the parameters, into `mats_*.m`. It also
  validates the declarations: regime A in a `StateEq` is an error, `_tL`
  on a projection is an error, and the base and map names must exist.
- `presolve` (regime S):
  1. solve the submodel (`sub.solveree(x)`, no observables, so no Lyapunov
     solve);
  2. compute `C = S_z * sum_h w_h G^h * M`;
  3. add coefficient × C into the right Gamma block (static vs forward
     row), `ObsEq.H` or `AuxEq.Phi`;
  4. reject the draw if the submodel fails.
- `postsolve` (regime A): add coefficient × `S_z * sum_h w_h G1^h` into
  `ObsEq.H` or `AuxEq.Phi`.
- The submodel uses the *same names* as the actual model, so M is the
  identity by name except for the declared exceptions (belief states).
  Projects may generate the submodel from the same setup with a flag
  (actual model with chi = 0 and the perceived rule parameters).

### 6.4 Regimes and pfsim (Tier 2, part 2)
- Regimes are declared by **equation label**, replacing whole equations:
  ```matlab
  model.Regimes = {...
  %  regime  label    replacement equation
    'ELB',  'rule',  'R_t - (elb - ra - pia)/400';
    'AIT',  'rule',  '...';
    };
  ```
  This needs optional labels on `StateEq`, e.g. a second column
  `{label, eq}`. A plain cell of strings keeps working.
- genmats writes the per-regime matrices symbolically. Constants like the
  bound become parameters, and the static/forward row reduction is done per
  regime. All regimes share `StateVar` and `ShockVar`.
- `obj.pfsim(...)` moves the guess-and-verify ELB loop and the regime-sequence
  handling out of `ModelSim`. It has an explicit option for an
  **anticipated** change at T (backward recursion over the whole path) vs an
  **unanticipated** one (the baseline until T, then the new solution). A
  parameter change at T needs only `mats(x_alt)`.
- `perfectforesightree` speed-ups (WP1, in vc-dsge), same outputs:
  - no `eval`;
  - an LU solve (`\`) instead of `pinv` (decide whether to warn on near
    singularity);
  - skip periods already in the terminal regime with no anticipated shocks
    left;
  - optionally return or accept a cache, so REE(k+1:end) can be reused
    when only `RegIdx(1:k)` changes;
  - split the shock-dependent constant from the G1/G2 sequence, so draws
    with the same regime sequence share it (needed for simulated
    expectations: N draws × periods × iterations);
  - an optional all-at-once ELB update (OccBin-style), with a check for
    reversals, as a `pfsim` option.
- Combining with projections: the C terms are part of the actual-model rows
  and carry over to every regime that doesn't replace those rows. The
  switched path inside C ignores the ELB (a known limitation; fixing it
  needs simulated expectations).

## 7. Work packages

| WP | Content | Repo | Tests (pass criteria) |
|---|---|---|---|
| 0 | Fixtures from `main`: `postlpdf`/`loglh` on 200 prior + 200 posterior draws, `dksmoother` (fixed seed), generated `mats_*.m`, `perfectforesightree` / ELB paths, for `example/mydsge`, perceived-policy-rule `nk1yjtbl` (SPFCPI), and one sim-scenarios spec. Record the commit hashes. | vc-dsge `test/redesign/` | fixtures saved and documented |
| 1 | `perfectforesightree` speed-ups | vc-dsge (moved from vc-tools 2026-12-17) | REE sequences equal to 1e-10; ELB paths identical; timing table |
| 2 | Staged `solveree` + Pre/PostSolveFcn | vc-dsge | P1: fixtures bitwise identical (`postlpdf`, `loglh`, `dksmoother`, `irf`); old `.mat` models load |
| 3 | `kalmanfilter` method; `postlpdf` = prior + `loglh`; vendored kf | vc-dsge | P1 bitwise; SMC example still runs |
| 4 | Projections in genmats + presolve/postsolve | vc-dsge | P0: byte-identical mats files for existing setups; P2: off-equilibrium G^S_1 check against a direct solve or a long perfect-foresight path; P3: closed-form switched-regime example; P4: chi=0 equals the model without projections; P5: chi=1 equals one step of the switched solution; P6: projection H rows equal the explicit forecast chains (e.g. pif1..4) to 1e-10 |
| 5 | Regimes by label + `pfsim` | vc-dsge | reproduce the sim-scenarios ELB paths from WP0; a regime-declared ELB equals the hand-built one |
| 6 | Docs + examples (`doc/`, README, `example/`) | vc-dsge | the examples run |
| 7 | Merge and adopt: perceived-policy-rule `nk1yjtrs`, then sim-scenarios `ModelSim` → `pfsim` | projects | all WP0 checks on all 3 projects; merge only when Vasco says so and no jobs are running |

Stop at the end of every WP: tests pass, the progress file is updated, the
branch is committed and pushed.

## 8. Environment and safety

- MATLAB on the workstation: `matlab -nodisplay -nosplash -batch "..."`.
  Toolboxes: Symbolic Math (genmats), Parallel Computing. Use `parfor` /
  `parpool` as the vc-dsge CLAUDE.md says.
- **Path for redesign tests:** projects' `setpath.m` hard-code
  `~/matlab/vc-dsge` and `~/matlab/vc-tools`. Test scripts must call
  `test/redesign/setpath_redesign.m`, which removes the main checkouts from
  the path and adds the worktrees. Never edit the projects' `setpath.m`.
- Fixture generation (WP0) runs with the *main* path, i.e. the projects'
  own `setpath`. The main code is only read, never edited.
- Long runs can go to the HPC as batch jobs. Vasco's HPC uses its own
  vc-dsge checkout on `main`; never check the branch out there.
- Don't write outputs into the project repos (perceived-policy-rule,
  sim-scenarios). Read their specs, write all outputs under
  `test/redesign/`, and keep committed fixtures small (a few MB).

## 9. Agents
- Main session: implements WP2 → WP3 → WP4 → WP5, which share files.
- Parallel: WP1 (`perfectforesightree.m`, vc-dsge root) as a background
  agent. It touches only that file and its tests, so it doesn't collide
  with WP2–WP5 (use its own worktree or coordinate commits).
- After each WP: an independent reviewer agent gets the diff plus this
  document (not the implementer's conclusions) and checks for bugs and
  compatibility breaks.
- WP4/WP5: a separate test-writer agent writes the package tests (P3, the
  ELB example) from this spec alone.
- No multi-agent editing of `genmats` / `solveree`.
