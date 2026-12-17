# test/redesign

Test material for branch `redesign-projections-regimes`. The design is in
`doc/redesign-projections-regimes.md` and the status in
`doc/redesign-progress.md`.

- `setpath_redesign.m`: call it after a project's `setpath` to swap the main
  vc-dsge/vc-tools checkouts for the redesign worktrees.
- `fixtures/`: WP0 reference outputs generated from `main`. Each fixture
  records the vc-dsge/vc-tools/project commit hashes it came from. Keep the
  committed files small (a few MB); large outputs stay uncommitted and are
  listed in `fixtures/MANIFEST.md`.
