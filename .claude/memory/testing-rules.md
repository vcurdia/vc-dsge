---
name: testing-rules
description: How to run vc-dsge tests/fixtures — small prior samples in parallel; bitwise checks single-threaded on the same machine
metadata:
  type: feedback
---

- **Prior samples for testing: keep them small.** Use `NDraws` 100–1000
  (`initializeprior('NDraws',100)` / `makepriorsample('NDraws',1000)`), not
  the 10000 default, and build them in a parallel pool. The projects'
  `setpath` sets `Pool.AutoCreate = false`, so without an explicit pool the
  sample is serial and a large model (61 states) takes 10+ minutes.
  **Why:** Vasco, 2026-12-17, after a WP0 setup sat 12 min in a serial
  prior sample. **How to apply:** any test, fixture or scratch setup.
  `makepriorsample` also resets `Prior.LPDFCorrection`, so run it on a
  `copy(model)` when the model's posterior values must not change.
- **Bitwise comparisons need one thread on the same machine.** MKL results
  depend on the thread count (61-state model: 1e-15 in G1, 1e-9 in
  postlpdf). Call `maxNumCompThreads(1)` first; `parfor` workers are already
  single-threaded. Different machines (HPC vs workstation) differ at
  ~1e-15 regardless. Not an RNG issue. Found in redesign WP0, see
  [[redesign-plan]] and `test/redesign/fixtures/MANIFEST.md`.
- **Background agents need a hand-made worktree.** The Agent tool's
  `isolation: worktree` creates the worktree inside the main checkout
  (`~/matlab/vc-dsge/.claude/worktrees/`), which breaks the rule to never
  touch the main checkouts. **How to apply:** `git worktree add
  ~/matlab/vc-dsge-<task> <branch>` and give the agent that path. Found
  2026-12-17 (WP1).
