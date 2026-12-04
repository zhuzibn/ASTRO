# ASTRO Project Instructions

## Project Purpose

ASTRO is a MATLAB atomistic spin-dynamics model for a 2D ferrimagnetic
Gd-FeCo lattice. The current production path runs on an NVIDIA GPU through
MATLAB GPU arrays and integrates the Landau-Lifshitz-Gilbert equation.

Read `audit.md` for the current architecture, risks, and audit evidence.

## Important Entry Points

- `main.m`: thin default caller; custom inputs go through `astro_run` and `astro_default_config`.
- `astro_validate_config.m`: canonical input whitelist and one-time derived coefficients.
- `astro_run.m`: function-local orchestration, named input loads, source/RNG records and protected persistence.
- `constantfile.m`: physical constants.
- `systemgeneration.m`: atom distribution and initial spin state.
- `distrib.m`: random or fixed RE/TM site distribution.
- `astro_validate_atom_distribution.m`: pure validation for deterministic
  RE/TM site matrices.
- `astro_initial_spin_state.m`: pure deterministic initial spin construction.
- `integrate_llg.m`: GPU allocation, exchange setup, time integration, and
  saved trajectory assembly.
- `field_calc.m`: exchange, anisotropy, DMI, thermal, dipole, and external
  effective fields.
- `dipole_calc.m`: dipole modes 0-3.
- `atomgpurk4.m`: LLG derivative used by the active RK4 path.
- `astro_torque_coefficients.m`: independently gated, species-resolved SOT
  and STT field-equivalent coefficients.
- `atomgpu.m`: Heun kernel.
- `atomgpupc4.m`: predictor-corrector kernel.
- `astro_default_config.m`: shared production simulation defaults.
- `benchmark/run_baseline_benchmark.m`: deterministic regression runner.
- `benchmark/compare_to_baseline.m`: benchmark result comparison.

`plot_dat_proc/` is ignored and contains non-portable historical
post-processing. Do not treat it as maintained production code without
explicit approval.

## Environment

- Run commands from the repository root.
- MATLAB with Parallel Computing Toolbox GPU support is required.
- A compatible NVIDIA GPU is required for the current solver path.
- `rk4=1` is the only supported production solver mode. `rk4=0` and
  `rk4=2` must fail with `ASTRO:UnsupportedSolver`; do not repair or use the
  Heun or predictor-corrector paths without explicit validation scope.
- Dipole implementation (modes 1–3) is explicitly deferred future work. Current
  CQ-03 adoption covers `dipolemode=0`; preserve legacy dipole branches unless
  the user separately requests their implementation. Existing execution evidence
  does not certify dipole physics.
- Do not assume GNU Octave compatibility.
- Do not add dependencies or use the network without approval.

## Commands

Main simulation:

```bash
matlab -batch "run('main.m')"
```

This uses the default random policy and writes schema-2 `astro_result` to
`final.mat`. Existing files fail before integration; there is no overwrite option.
Choose a fresh path in an existing parent directory before running:

```bash
matlab -batch "astro_output_file=fullfile(tempdir,'astro-production-result.mat'); run('main.m')"
```

Quick deterministic candidate benchmark (fresh output directory):

```bash
matlab -batch "run('benchmark/run_baseline_benchmark.m')"
```

Current-size deterministic candidate benchmark:

```bash
matlab -batch "benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m')"
```

Compare a future benchmark result:

```bash
matlab -batch "addpath('benchmark'); passed=compare_to_baseline('path/to/future_result.mat'); assert(passed)"
```

The candidate mode selects a reviewed entry in
`benchmark/baseline/acceptance_manifest.json`. Missing registration or artifacts
are errors. Use an explicit second MAT-file argument for deliberate repeats or
legacy checks, or a reference-set directory for isolated manifest verification.
These overrides never promote or register references; legacy checks must disclose
that complete inputs are unavailable.

CPU-only benchmark comparison and output-protection checks:

```bash
matlab -batch "run('tests/run_benchmark_tests.m'); run('tests/run_reference_contract_tests.m')"
```

Deterministic invariant smoke checks:

```bash
matlab -batch "run('tests/run_smoke_tests.m')"
```

Deterministic boundary and field-term checks:

```bash
matlab -batch "run('tests/run_field_tests.m')"
```

Deterministic LLGS torque and flag checks:

```bash
matlab -batch "run('tests/run_torque_tests.m')"
```

No build command, unit-test framework, lint command, or CI workflow is
currently defined.

## Production API and ownership

- `astro_run(cfg,output_file)` validates every editable field before integration.
  Omitted output requests caller-relative `final.mat`; `''` is in memory.
- Bind factory/constants, scripts and helpers to the executing tree. Restore
  caller cwd/path/CPU and GPU RNG states and reuse the current GPU without reset.
- Derive gamma, magnetization, polarization components, torques and counts only
  in `astro_validate_config`. Keep `tz` independent of `d`, nominal DMI distinct
  from the flag-gated effective value, and every numeric default unchanged.
- Load named distribution/restart variables and validate full arrays, dimensions
  and unit spins before GPU work. Preserve the historical random draw before
  replacing an explicitly supplied site matrix. Distribution save-only runs
  publish a fresh file and stop with `ASTRO:DistributionSaved`.
- Use `astro_output_path`/`astro_save_payload` for production/distribution saves.
  Resolve real ancestors, protect baseline storage and active inputs, refuse
  existing destinations and publish exclusively after a second guard check.
- Schema 2 source paths/hashes and Git probes refer to the executing root; do
  not inherit ancestor Git identity. Capture CPU/GPU RNG states and input hashes.
- Benchmark candidates call `astro_run` in memory. Keep benchmark version 1.0
  and its exact comparison-field inventory; add production provenance separately.
- Run `tests/run_interface_tests.m` for configuration/output/schema changes.
  Old captures and retention checks belong in `tests/check_prechange_captures.m`.
  These do not establish stochastic ensemble or material/crystal validity.

## Numerical and Domain Conventions

- `atomtype_ == 1` means RE/Gd.
- `atomtype_ == 0` means TM/FeCo.
- Arrays are indexed `(W, L, time)`.
- First matrix dimension is physical width `W`.
- Second matrix dimension is physical length `L`.
- Plot physical length on x and physical width on y.
- Reverse displayed width order to preserve the positive physical y
  direction used by the model.
- `bc == 1` is non-periodic; `bc == 0` is periodic.
- Current code uses `d = 0.4e-9 m` and `compositionn = 0.1`.
- Do not replace current parameters with values from the presentation unless
  the task explicitly requests a physics change.
- Spin normalization is an important invariant after each integration update.
- GPU results may require tolerances across MATLAB, CUDA, driver, and GPU
  versions; do not require bitwise identity without evidence.

## Benchmark and Baseline Rules

- Treat `benchmark/baseline/` as accepted regression data.
- Read `benchmark/README.md` and baseline metadata before changing benchmark
  behavior.
- Ordinary runs allocate fresh `benchmark/candidates/<mode>/<unique-run>/`
  directories; caller-selected `benchmark_output_root` must also be fresh and
  outside `benchmark/baseline/`. Claim the final directory exclusively with
  `benchmark_claim_directory` before GPU work or output writes; a precheck alone
  grants no ownership. Do not bypass destination protection.
- Quick and current fixed inputs and accepted outputs live under separate
  `benchmark/baseline/<mode>/` directories. Missing inputs/references must fail;
  ordinary runs must not regenerate or promote them.
- Preserve the original shared-layout artifacts as a legacy archive. Their
  mode-specific copies and SHA-256 hashes are recorded in
  `benchmark/baseline/preservation_manifest.json`.
- Register accepted reference contracts only after explicit review of concrete
  artifacts. Keep the acceptance manifest read-only during ordinary runs, require
  both modes and verify all declared hashes. Supplemental historical contracts
  describe verified replay inputs, not recovered original missing metadata.
- Complete-input comparison validates requested/derived configuration, actual
  sites and initial spins, units/solver, fixed-input digest and initial RNG state.
  Preserve schema 1.0 and the legacy comparison inventory/tolerances.
- Comparison must gate every saved trajectory sample and timestamp, validate
  recorded input compatibility, and recompute invariants from raw arrays.
- Do not update baseline artifacts as a side effect of unrelated work.
- Do not change comparison tolerances without recorded cross-platform
  evidence and explicit approval.
- The baseline protects current behavior; it is not proof of physical
  correctness.
- No energy observable currently exists. Do not invent one in benchmark
  documentation or results.
- Keep fixed atom distributions versioned and preserve the meaning
  `1=RE/Gd`, `0=TM/FeCo`.

## Files Requiring Approval

Do not modify these without explicit task scope:

- Accepted artifacts and preservation hashes under `benchmark/baseline/`,
  including the mode directories and original shared-layout archive
- `docs/atomistic_model-2D.pptx`
- `LICENSE`

Do not rewrite Git history, delete result data, or overwrite root `final.mat`
unless the user approves the operation.

## Code Style

- Preserve existing line endings. Root MATLAB source currently uses CRLF.
- Use small patch-based edits and avoid formatting-only churn.
- Match existing MATLAB naming and script style unless a scoped refactor
  explicitly changes it.
- Keep units in comments for physical parameters.
- State whether a value is per atom, per link, field, moment, length, or time
  when adding parameters.
- Avoid new workspace dependencies. Prefer explicit function inputs and
  outputs for new isolated code.
- Do not silently change physics formulas, signs, axis orientation, boundary
  semantics, solver selection, time indexing, random distributions, or
  normalization.
- Preserve explicit rejection of unsupported solver modes unless a task
  explicitly validates and restores those solver paths.

## Documentation

- Update root `CHANGELOG.md` for source features, bug fixes, or resolved
  non-trivial errors, following the global instructions.
- Do not update the changelog for audit-only, explanation-only, or
  documentation-only work.
- Update `audit.md` or project instructions only when repository facts change.
- Mark uncertain commands or behavior as tentative rather than guessing.
- Production output stores one top-level `astro_result` variable with schema
  version `2.0`; keep nominal/effective configuration, units, sampling, source/Git,
  input identities and CPU/GPU RNG state explicit. Do not restore complete-workspace saves without explicit
  compatibility scope.

## Repository Modification Workflow

1. Audit:
   - Check `git status --short --branch`.
   - Stop and ask if the working tree is dirty.
   - Read `AGENTS.md`, `audit.md`, relevant source, benchmark docs, and recent
     history.
   - Identify the exact behavior, inputs, outputs, and regression risks.
2. Baseline:
   - Choose quick or current benchmark deliberately.
   - Record the exact command, MATLAB/GPU environment, runtime, and artifacts.
   - Avoid overwriting the accepted baseline unless that is the task.
3. Plan:
   - Split work into one behavioral aspect per step.
   - State files, risk, expected benefit, verification, branch, and commit
     recommendation for each step.
4. Branch:
   - Use `codex-<short-id>-<verb>-<topic>`.
   - Create a branch before edits unless the user explicitly requests direct
     edits.
5. Implement:
   - Make the smallest change that satisfies the requested behavior.
   - Do not refactor adjacent code or alter disabled physics paths unless in
     scope.
6. Verify:
   - Run the narrowest relevant deterministic benchmark or check.
   - Check spin shape, finite values, normalization, atom distribution, and
     saved timestamps when relevant.
   - Run `git diff --stat` and `git diff --check`.
   - Investigate unexpected large or formatting-only diffs.
7. Report:
   - List branch, changed files, commands, test result, benchmark result,
     commit readiness, suggested commit command, and next step.
   - Do not commit or push unless explicitly requested.

## Known High-Risk Areas

- Heun and predictor-corrector branches are not covered by the baseline and
  appear inconsistent with current variable initialization/function
  signatures.
- Saved-state timestamps and chunk-boundary duplication need explicit
  validation before changes.
- Thermal noise is generated during every RK4 field evaluation when enabled.
- Dipole mode 2 is marked potentially wrong in source comments.
- Production default changes belong in `astro_default_config.m`; review both
  `main.m` and the benchmark consumer when changing how defaults are applied.
- Post-processing uses hard-coded paths and a missing external `arrow3`
  dependency.
