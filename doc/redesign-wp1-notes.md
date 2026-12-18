# WP1 notes: perfectforesightree speed-ups

2026-12-17. Branch `worktree-agent-a83d0a9df7393deaa` (from
`redesign-projections-regimes` at `92faf51`). Only `perfectforesightree.m`
(repo root) changed. New tests are in `test/redesign/wp1_*.m`. The
reference is vc-tools' frozen `perfectforesightree_old`.

## What changed

The signature and outputs are the same: `REE(1:T+1)` with `GBar`, `G1`,
`G2`. The new options are name-value pairs after `shocks`. There is an
optional second output, `Cache`.

1. **No `eval`.** Fields are read directly. The per-regime pieces
   (`cv`, `Gamma0(cv,:)`, `Gamma1(cv,:)`, `Gamma1` with the `cv` rows
   zeroed) are built once per call. The input checks and their error
   messages are unchanged.
2. **LU instead of `pinv`.** For each period, `rc = rcond(A)`. If
   `rc >= RcondTol` (default `1e-9`), it uses `[L,U,p] = lu(A,'vector')`
   and triangular solves. Otherwise, or if `rc` is NaN, it runs exactly the
   original `pinv` computation for that period. The fallback is silent;
   `Cache.Info.NPinv` and `Cache.Info.Rcond` report it.
3. **Terminal skip** (`'SkipTerminal'`, default 1). The terminal block is
   the trailing run of periods in regime `regidx(T)`. Period `T` is always
   solved. If its `G1`/`G2` equal `REEend`'s to `SkipTol` (default `1e-10`,
   relative to `max(1,max|REEend.G|)`), `REEend` is a fixed point of that
   regime. In that case, every period in the block gets
   `G1 = REEend.G1` and `G2 = REEend.G2`, with no solve, and shares
   period T's LU factors for its constant. `GBar = REEend.GBar` is also
   used where no anticipated shock is left, if the same check passes for
   `GBar`. If `regidx(T)` is a regime that `REEend` does not solve (for
   example an ELB peg up to T), the check fails and nothing is skipped.
   Trailing all-zero shock columns are dropped. This is exact: adding
   `G2*0` changes nothing.
4. **Cache** (`[REE,Cache] = ...(...,'Cache',Cache)`). The cache is used
   only if T, StateEq, REEend and the options are identical (`isequal`).
   Otherwise the call recomputes everything. With
   `kd = last t where regidx changed`, periods after `kd` keep their
   `G1`/`G2` and LU factors.
5. **Constant split.** This uses the same cache. If the shocks changed,
   `ks` is the last period whose shock (column `ks+1`) changed. Only `GBar`
   is recomputed for periods `kd < t <= ks`, using the stored LU factors
   (one pair of triangular solves per period). This lets draws with the
   same regime sequence share `G1`/`G2`.

Reused and recomputed periods use the same operations as a fresh call, so
cached results are **bitwise** equal to a fresh call.

The original's exact arithmetic is available as
`'RcondTol',inf,'SkipTerminal',0`. This is bitwise equal to
`perfectforesightree_old` on all 800 random cases, and on the full
sim-scenarios run.

Not done here (WP5): the all-at-once ELB update, and changes to `pfsim` or
`ModelSim`. `ModelSim` gets items 1–3 with no change. It needs WP5 to use
the cache.

## The near-singular decision, and the main finding

**The 1e-10-vs-original criterion cannot be met on the sim-scenarios
models by any non-`pinv` solver, because the original is itself wrong by
up to 2e-8 there.** Their period systems have `rcond` from 1e-6 down to
5e-8. `pinv` (SVD, then a multiply by an explicit pseudo-inverse) loses
about cond·eps per period, and the recursion accumulates the loss over
the periods. A 34-digit `vpa` recursion on the same double inputs shows
this (`wp1_check_pfree`, 18 cases, max abs error over all t, GBar/G1/G2):

| case | old (pinv) | new | new, no skip | new − old |
|---|---|---|---|---|
| mydsge WP0 A | 3.7e-14 | 5.7e-15 | 1.3e-15 | 3.6e-14 |
| mydsge WP0 B | 1.1e-13 | 5.7e-15 | 1.3e-15 | 1.1e-13 |
| sim-scen opt, last call | 2.8e-10 | 7.4e-11 | 9.6e-12 | 3.5e-10 |
| sim-scen rulenorn, last call | 9.6e-10 | 3.1e-12 | 5.7e-13 | 9.6e-10 |
| sim-scen rulern, last call | 2.3e-12 | 2.9e-13 | 4.3e-14 | 2.3e-12 |
| worst captured call (54) | 3.2e-09 | 8.5e-13 | 2.3e-13 | 3.2e-09 |
| worst random, model 2 (n=38) | 2.0e-08 | 1.4e-11 | 1.0e-11 | 2.0e-08 |
| worst random, model 3 (n=38) | 7.2e-09 | 7.3e-12 | 2.3e-12 | 7.2e-09 |

The new code's error is at most 7.4e-11 in every case. That value comes
from the terminal skip. `REEend` (from gensys) is a fixed point only to
4.5e-11 for opt. Without the skip, the error is at most 1e-11. In every
case where new and old differ by more than 1e-10, the difference equals
the old error. It does not mean the new code is wrong.

The choices:
- **LU + `rcond` + `pinv` fallback below 1e-9.** Calling `rcond` costs
  about one more LU, and the whole thing is still about 5× cheaper than
  `pinv`. Below about 1e-9 there is no "right" answer to match: LU and
  `pinv` differ at the cond·eps level, and for a singular system only
  `pinv` gives a finite result. So the old computation is kept there.
  This keeps old behaviour, for example a finite garbage answer instead of
  Inf/NaN when the system is singular.
- **No warning.** The old code never warned, and `ModelSim` calls this
  about 66 times per run. Warnings would be a visible behaviour change.
  The diagnostics are in `Cache.Info`.
- **Why not raise `RcondTol` until sim-scenarios matches.** The cutoff
  would have to be about 1e-5, and that would put every sim-scenarios
  period back on `pinv`. That would lose the speed-up and also keep the
  less accurate answer.
- **The skip.** The task suggested "REE(t) = REEend there". Over long
  terminal blocks the old recursion does not stay at `REEend`: it drifts
  from it by rounding noise, up to 3.5e-10 over 60 periods for opt. That
  drift is error, not information: the vpa recursion stays within 1e-11.
  The skip sets the block to `REEend` exactly. Its distance from the vpa
  recursion is bounded by `REEend`'s own fixed-point residual, which is
  gated at 1e-10 (7.4e-11 at worst seen).

## Required passes

1. `check_wp0('Only',{'mydsge'})` (fresh session, `setpath_redesign`
   pointing to this worktree): **9 of 9 checks passed**.
   `mydsge perfectforesightree  1  max|dREE| A 3.6e-14 B 1.1e-13, max|dz| 6.2e-15, regidx same 1, bitwise 0`.
   All other lines are bitwise, as before.
2. `check_wp0_simscen(1,<worktree>)`: **FAILS the 1e-10 States
   criterion**, as explained above. The ELB regime sequences and
   `ELBCheck` are identical. IRF, WelfareCE, WelfarePiE and Variance are
   bitwise equal. The other fields:

   | field | max abs diff |
   |---|---|
   | States | 3.6e-09 |
   | SDecomp | 2.69e-09 |
   | WelfareStatesCE | 4.34e-12 |

   `wp1_simscen_compare` reruns the same driver through a wrapper with
   fixed options:
   - `pinv` mode (`'RcondTol',inf,'SkipTerminal',0`) reproduces the
     fixture **bitwise** (States, SDecomp, WelfareStatesCE all 0).
   - `noskip` mode (LU only) differs from the new default by 6.3e-12 in
     States, and from the fixture by 3.6e-9.

   So the 3.6e-9 is the old code's rounding error, not the new code's.
3. `wp1_check_pfree` (800 random cases on mydsge and the three
   sim-scenarios models, the 66 captured calls, near-singular cases and
   vpa references): **PASS, 20 checks**. Wherever new − old > 1e-10, the
   check passes only because the vpa check attributes the difference to
   the old code (see the check's header). Main lines:
   - mydsge new vs old: 8.4e-13.
   - sim-scenarios new vs old: 6.5e-10, 2.0e-8 and 7.2e-9 (old's error;
     new is ≤ 7e-11 vs vpa).
   - `pinv` path vs old: bitwise 800/800.
   - Cache, regidx(1:k) change: bitwise 800/800.
   - Cache, new shocks: bitwise 800/800.
   - Captured ELB loop chained through the cache: bitwise; 4055 of 6336
     periods reused.
   - Near-singular (duplicated row): pinv fallback used in both singular
     periods. Max diff vs old: 1.1e-13 (mydsge) and 3.7e-10 (opt; the LU
     periods carry old's error).

## Timing

`test/redesign/wp1_timing.m`: single-threaded, serial, median of 9 runs,
in ms. The "cache" column chains the cache through the calls. "ELB a–b"
is a regime-2 spell inside the horizon. The sim-scenarios models are opt
(n=84) and rulern (n=38).

| case | old | new | new + cache | speed-up |
|---|---|---|---|---|
| mydsge (n=13) T=40, ELB 10–20 | 7.4 | 1.2 | – | 6.2× |
| mydsge T=40, ELB + shocks | 4.9 | 0.65 | – | 7.5× |
| mydsge T=96, ELB 24–48 | 14.3 | 1.4 | – | 10.5× |
| mydsge T=96, ELB + shocks | 11.6 | 1.5 | – | 8.0× |
| sim-scen opt T=40, ELB 10–20 | 31.8 | 3.9 | – | 8.2× |
| sim-scen opt T=40, ELB + shocks | 27.6 | 4.2 | – | 6.6× |
| sim-scen opt T=96, ELB 24–48 | 70.5 | 11.2 | – | 6.3× |
| sim-scen opt T=96, ELB + shocks | 69.2 | 10.1 | – | 6.9× |
| sim-scen rulern T=40, ELB 10–20 | 10.1 | 1.4 | – | 7.5× |
| sim-scen rulern T=96, ELB 24–48 | 24.4 | 3.1 | – | 7.8× |
| sim-scen rulern T=96, ELB + shocks | 24.9 | 3.7 | – | 6.8× |
| sim-scen opt ELB loop of the WP0 run (20 calls, T=96) | 1607 | 127 | 125 | 12.8× |
| sim-scen rulenorn ELB loop (39 calls) | 1029 | 88 | 92 | 11.7× |
| sim-scen rulern ELB loop (7 calls) | 179 | 11.4 | 12.5 | 15.7× |
| opt, 10 calls, only regidx(1:12) changes (ELB 40–60 fixed) | 705 | 118 | 29 | 24× |
| rulern, same pattern | 267 | 39 | 13 | 20× |
| opt, 100 shock draws, same regidx (T=96) | 7864 | 1369 | 263 | 30× |
| rulern, 100 shock draws, same regidx | 3115 | 449 | 127 | 25× |

The cache does not help `ModelSim`'s current ELB loop. Each iteration sets
`RegIdx(kELBFail) = 2` at the first failing period, which in this run is
always the period right after the current spell. So the periods after
`kd` are terminal-regime periods that the skip already handles. The cache
pays off when early periods change while later structure stays, as in
OccBin-style or all-at-once updates. It also pays off for many shock draws on one regime
sequence (simulated expectations, WP5).

## Files

- `perfectforesightree.m`: the new code.
- `test/redesign/wp1_check_pfree.m`: the random/vpa/cache check (about
  2 min with 6 workers).
- `test/redesign/wp1_capture_simscen.m`: saves the inputs of every
  `perfectforesightree` call of the WP0 sim-scenarios run to the
  gitignored `test/redesign/work/wp1_simscen_calls.mat`. It runs
  `perfectforesightree_old`, so the run is the main-code run (RegIdx
  identical and States bitwise equal to the fixture). Run it once before
  `wp1_check_pfree` and `wp1_timing`.
- `test/redesign/wp1_simscen_compare.m`: the sim-scenarios run with the
  new code in `pinv` or `noskip` mode, compared with the fixture.
- `test/redesign/wp1_timing.m`: the table above.

## For the main session to decide

- `check_wp0_simscen`'s 1e-10 for States/SDecomp cannot hold for any
  LU-based code. Either accept about 1e-8 there, provided RegIdx is
  identical, or treat `wp1_simscen_compare('pinv')` (bitwise) together
  with the vpa evidence as the pass for WP1. I did not edit
  `check_wp0_simscen`.
- Later WPs that call `perfectforesightree` (WP5 `pfsim`) can be checked
  bitwise against the fixture with `'RcondTol',inf,'SkipTerminal',0`.
