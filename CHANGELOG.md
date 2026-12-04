# Changelog

## Source Code Changes

### 2026-12-03 - Enforce benchmark ownership and full reference inputs

- Benchmark callers exclusively reserve a fresh directory before GPU work, fixing
  the race in which separate successful path prechecks could share an output.
- Default comparison now requires a reviewed, hash-checked two-mode manifest and
  complete replay inputs, including settings omitted from historical snapshots.
  Explicit legacy MAT comparisons remain available and disclose that limitation.
- Two quick runs and the current replay match exactly; simulation sources,
  tolerances and existing reference bytes are unchanged. After explicit review,
  register the quick reference and both full-input contracts as additive files;
  default comparisons pass for both modes. [Completion evidence](docs/cq01-cq04-reference-review.md).

### 2026-11-20 - Validated production runs and retained GPU samples

- Add `astro_run` with one editable input interface and one-time derived values;
  main and benchmarks call it. Numerical defaults and field/RHS mathematics stay
  unchanged; input and named-file validation fail before integration.
- Advance production output to schema 2.0 with requested/effective inputs,
  source/Git/runtime and CPU/GPU RNG records. Existing destinations, reference
  aliases and active inputs are protected; publication cannot replace a late
  writer. There is no overwrite option; callers choose fresh paths or `''`.
- Retain rolling GPU state and sampled chunk buffers for exercised paths while
  preserving clocks, fixed-edge behavior and random draws. Dipole mode 1 keeps
  its legacy storage and pre-existing failure; quick still lacks an accepted
  trajectory. Accepted artifacts and comparison tolerances are preserved.
- Validation and compatibility: [interface/storage report](docs/cq-interface-storage.md).


### 2026-11-19 - Protect benchmark references and enforce complete comparisons

- Ordinary quick/current benchmarks now allocate fresh candidate directories,
  reject existing or accepted destinations, and fail on missing fixed inputs.
- Separated references by mode using byte-identical copies; retained all original
  accepted artifacts and recorded SHA-256 hashes. Quick has no accepted output
  and reports a missing reference rather than generating one.
- Fixed false passes caused by checking only final states and stored summaries:
  comparisons now enforce complete trajectories, timestamp values and sampling,
  recorded input compatibility, finite arrays, and recomputed spin invariants.
- Added CPU-only positive/corruption/path/preservation regression checks while
  retaining the existing spin tolerances and production physics.

### 2026-09-10 - Make field-like torque controls independent

- Separated species-resolved SOT and STT reference amplitudes from the
  damping-like and field-like enable flags.
- Fixed `SOT_FLT` and `STT_FLT` so each field-like term is independently gated
  and can be enabled without its damping-like counterpart.
- Added deterministic all-four-flag-combination and Gilbert-to-LL equivalence
  checks while preserving the zero-FLT production defaults.
- Prevention: calculate torque coefficients in one tested helper instead of
  deriving field-like amplitudes from already-gated damping-like arrays.

### 2026-06-28 - Define production result schema

- Added `astro_build_production_result.m` to build a versioned production
  `astro_result` schema with configuration, atom distribution, initial state,
  trajectory, timestamps, and provenance.
- Updated `main.m` to accept caller-selected `astro_output_file` paths and to
  save only the explicit production schema instead of the complete MATLAB
  workspace.
- Extended smoke checks with production schema assertions and documented the
  non-destructive production output command in `README.md` and `AGENTS.md`.

### 2026-06-26 - Add deterministic boundary and field-term checks

- Added `tests/run_field_tests.m` to cover non-periodic and periodic boundary
  neighbor behavior on small fixed atom matrices.
- Extracted `astro_exchange_neighbor_coefficients.m` from the integration
  setup so exchange-link coefficients can be tested without entering the GPU
  RK4 path.
- Added `astro_evaluate_field_terms.m` and updated `field_calc.m` to use it
  for deterministic exchange, anisotropy, DMI, and external field terms while
  leaving thermal and dipole additions in the existing production script.

### 2026-06-25 - Extract deterministic spin initialization

- Added `astro_validate_atom_distribution.m` to validate deterministic RE/TM
  atom matrices for shape, allowed values, and optional composition.
- Added `astro_initial_spin_state.m` to construct deterministic initial spin
  arrays from explicit inputs while preserving the existing RE/Gd, TM/FeCo,
  and domain-wall sign conventions.
- Updated `systemgeneration.m` and `benchmark/run_baseline_benchmark.m` to use
  the shared initializer while keeping random, fixed-input, and restart policy
  in their existing callers.
- Extended smoke checks with exact-output tests against the previous
  deterministic initialization formula.

### 2026-06-25 - Share production default configuration

- Added `astro_default_config.m` as the single source for ASTRO production
  physics, lattice, solver, torque, and time defaults.
- Updated `main.m` and `benchmark/run_baseline_benchmark.m` to consume the
  shared defaults, with benchmark overrides limited to lattice size, fixed
  atom distribution, and candidate output paths.
- Extended smoke checks to assert benchmark results still match the shared
  default configuration.

### 2026-06-25 - Reject unsupported solver modes

- Added an `ASTRO:UnsupportedSolver` guard in `main.m` and
  `integrate_llg.m` so only `rk4=1` reaches integration.
- Added smoke-test checks that `rk4=0` and `rk4=2` fail with the documented
  unsupported-solver message.
- Documented the RK4-only solver policy in `README.md`, `AGENTS.md`, and
  `benchmark/README.md`.

### 2026-06-25 - Add deterministic invariant smoke checks

- Added `tests/run_smoke_tests.m`, a MATLAB batch smoke entry point that runs
  the quick benchmark into a temporary candidate directory and exits nonzero
  if deterministic atom counts, trajectory dimensions, finite spin values,
  spin normalization, or saved-time invariants fail.
- Documented the smoke command in `README.md` and `AGENTS.md`.

### 2026-06-23 - Align saved spin states with saved times

- Updated the RK4 trajectory assembly in `integrate_llg.m` so the saved
  states include the initial state at `t=0`, include the final state at
  `runtime`, and skip duplicated carried states at chunk boundaries.
- Updated `main.m` and `benchmark/run_baseline_benchmark.m` to build the
  saved-time vector directly from `runtime`, `tstep`, and `savetstep`, making
  `numel(t)` match the saved spin trajectory depth.

### 2026-06-23 - Add non-destructive benchmark output mode

- Added optional `benchmark_output_root` handling to
  `benchmark/run_baseline_benchmark.m` so candidate benchmark result files,
  figures, and metadata can be written outside `benchmark/baseline/`.
- Documented the candidate output workflow in `benchmark/README.md`.

## Error Logs

### 2026-06-25 - Unsupported solver modes reached broken integration branches

- Symptom: selecting `rk4=0` or `rk4=2` could enter unvalidated Heun or
  predictor-corrector integration branches and fail later with misleading
  undefined-variable or obsolete-signature errors.
- Root cause: the production path only validated non-RK4 mode for
  spin-torque-driven runs, while unsupported solver branches remained
  reachable.
- Fix: added a shared `ASTRO:UnsupportedSolver` rejection before integration
  setup and covered `rk4=0` and `rk4=2` with deterministic smoke checks.
- Prevention: keep unsupported solver selections covered by negative tests
  until those solvers receive explicit validation and regression coverage.
