# ASTRO Reproducible Baseline Benchmark

Production and benchmarks share `astro_run`: the runner supplies fixed sites,
seed 104729 and the selected lattice, then adapts its in-memory result to the
existing benchmark version 1.0 fields. `parameter_snapshot` keeps the exact
accepted inventory. New candidates add `production_provenance` separately,
including requested/effective configuration, units/solver, source/Git/runtime,
input identity and CPU/GPU RNG records;
accepted files and comparison tolerances are unchanged. Schema 2 applies to
production result files, not a rewrite of accepted benchmarks.

## Purpose

This benchmark freezes the current ASTRO simulation behavior before
refactoring. It uses the shared production defaults from
`astro_default_config.m` while replacing the non-reproducible
`rng('shuffle')` atom distribution with a saved fixed matrix.

This is a regression reference, not a proof or full validation of the
underlying physics.

## Run

Run commands from the repository root.

Quick `3 x 5` candidate (default):

```bash
matlab -batch "run('benchmark/run_baseline_benchmark.m')"
```

Current-size `20 x 30` candidate:

```bash
matlab -batch "benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m')"
```

Both modes retain the production physics and time settings. Quick mode
changes only `natomW` and `natomL`.

Ordinary runs allocate a fresh directory under
`benchmark/candidates/<quick|current>/<unique-run>/` (ignored by Git).
The runner prints the result path and leaves it in MATLAB variable `output_file`.
To choose another fresh candidate directory, set `benchmark_output_root`:

```bash
matlab -batch "benchmark_output_root=tempname; run('benchmark/run_baseline_benchmark.m')"
```

Existing destinations and paths inside `benchmark/baseline/` are rejected
before integration, including canonical path aliases. Select a new directory
for each run. After validating the fixed input, `benchmark_claim_directory`
reserves that directory with an exclusive filesystem creation before GPU access.
A losing caller cannot write metadata, figures or the MAT result inside it.
A failed owner leaves its directory for diagnosis; use another fresh path.
This protects cooperating benchmark callers, not hostile ancestor replacement.
Clear an explicitly set `benchmark_output_root` to resume automatic
allocation. Runs only read the mode's accepted fixed input; missing inputs fail
instead of being regenerated.

## Outputs

| Mode | Fixed input | Accepted trajectory |
|---|---|---|
| current | `baseline/current/input/baseline_atomtype.mat` | `baseline/current/output/baseline_result.mat` |
| quick | `baseline/quick/input/baseline_atomtype.mat` | `baseline/quick/output/baseline_result.mat` |

Historical current reference figures and `baseline_metadata.md` live in
`baseline/current/`. These remain byte-identical copies of the original artifacts,
including historical metadata paths. Original `baseline/input/`, `baseline/output/`,
`baseline/figures/`, and `baseline/baseline_metadata.md` remain an unchanged
archive. `baseline/preservation_manifest.json` records original/copy paths and
SHA-256 hashes. Ordinary runs never promote candidates or write references.

On 2026-12-03 the user explicitly accepted the reviewed quick trajectory,
matching figures/metadata, and full-input contracts for both modes. The
[acceptance manifest](baseline/acceptance_manifest.json) records the approval
and artifact hashes; [the completion report](../docs/cq01-cq04-reference-review.md)
records validation and all 11 additive files. Both modes now support default
comparison. Existing artifact bytes and preservation hashes remain unchanged.

`current/input_contract.mat` and `current/replay_metadata.md` describe a newly
verified replay of the unchanged historical trajectory. They do not reconstruct
its omitted original metadata. `quick/input_contract.mat` accompanies the newly
accepted quick trajectory. Future quick/current outputs remain candidates until
separately reviewed; ordinary runs never replace these references.

The runner does not depend on or overwrite root-level `final.mat`.

For either an automatically allocated root or `benchmark_output_root`, the
generated outputs are:

- `<benchmark_output_root>/output/benchmark_result.mat`
- `<benchmark_output_root>/benchmark_metadata.md`
- `<benchmark_output_root>/figures/atomtype_matrix.png`
- `<benchmark_output_root>/figures/initial_mz.png`
- `<benchmark_output_root>/figures/final_mz.png`
- `<benchmark_output_root>/figures/average_spin_vs_time.png`
- `<benchmark_output_root>/figures/spin_norm_histogram.png`

## Compare

From MATLAB:

```matlab
addpath('benchmark')
passed = compare_to_baseline('path/to/future_result.mat');
assert(passed)
```

The candidate's `benchmark_mode` selects a reference through the read-only
`benchmark_read_reference` loader. Its version-1 acceptance manifest must declare
exactly current and quick, explicit accepted status and an acceptance record.
All declared input/result/contract/metadata paths must remain inside reference
storage and pass SHA-256 checks, including the other mode's inventory. Missing
manifest/artifacts raise `ASTRO:MissingBaseline`; corrupt records or digests fail.
Ordinary comparisons never create or accept references.

For an explicit candidate-repeat comparison or isolated test:

```matlab
assert(compare_to_baseline('path/to/repeat.mat', 'path/to/reference_candidate.mat'))
```

When both MAT files carry production provenance, comparison also checks complete
requested/effective configurations, actual site and initial arrays, units/solver,
fixed-input identity and initial CPU/GPU RNG policy/state. Invalid or inconsistent
full-input records fail. If either file is historical, the explicit MAT-file
comparison announces its limitation and checks the unchanged legacy inventory.
It does not accept or promote either file. An explicit reference-set directory
as the second argument exercises the manifest checks in an isolated fixture; it
does not register that directory as the repository's reference set.

To generate and compare a current candidate against the accepted full-input contract:

```bash
matlab -batch "benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m'); assert(compare_to_baseline(output_file))"
```

Manifest comparisons require a complete-input candidate and a matching reviewed
contract. The current contract supplements its old MAT with newly verified replay
inputs; it never claims those omitted inputs/RNG records were saved historically.
Derived configuration must agree with the requested values and with legacy
snapshots. Exact input equality includes inactive settings, independently of
trajectory tolerances. Full RNG-state equality can expose runtime portability
differences even when thermal noise is disabled.

Every comparison requires matching schema/mode, recorded parameter snapshots, enabled
terms, lattice and time settings, solver, boundary, composition, seed, exact atom
distribution, and initial spin arrays. Both results must contain finite real
arrays with compatible shapes, unit spin norms at every saved sample, and initial
and final arrays consistent with the trajectory. Averages and final norm
statistics are recomputed from raw arrays and checked against stored summaries.
Every saved spin component and timestamp contributes to pass/fail. Existing
spin tolerances remain:

```matlab
tol_avg_spin = 1e-8;
tol_spin_array = 1e-6;
tol_spin_norm = 1e-8;
```

These tolerances are conservative starting points for GPU runs. Record
observed platform differences before changing them.

Timestamps must match `(0:savetstep:round(runtime/tstep))*tstep`, start at zero,
increase strictly, and include the final time with the expected sample count.
Both sampling-grid checks and reference clock comparison use `eps(runtime)` in
seconds, following the existing smoke-test final-time tolerance (about
`4.04e-28 s` at `runtime=2e-12 s`). Numerical spin tolerances do not apply to time.
Malformed or nonfinite results raise `ASTRO:InvalidBenchmarkResult`.
Valid but incompatible inputs or excessive numerical differences return `false`;
batch automation must use `assert(passed)` to obtain a nonzero exit status.

Run the CPU-only comparator, corruption, missing-reference/input, destination,
and preservation checks:

```bash
matlab -batch "run('tests/run_benchmark_tests.m'); run('tests/run_reference_contract_tests.m')"
```

The optional competing-caller check uses two CPU workers (Parallel Computing
Toolbox required), with no GPU work:

```bash
matlab -batch "run('tests/run_benchmark_claim_tests.m')"
```

## Fixed Distribution

`atomtype_ == 1` denotes RE/Gd and `atomtype_ == 0` denotes TM/FeCo. The
primary baseline uses `compositionn = 0.1`, matching the audited current code.
The presentation describes Co0.7Gd0.3, but the current code does not implement
that composition or distinguish Fe from Co sites. The benchmark deliberately
preserves current code behavior instead of changing it to match the
presentation.

The MAT-files store the generated matrix, dimensions, composition, seed, and
description. Future runs load the saved matrix; the seed is provenance rather
than the reproducibility mechanism.

Fixed benchmark distributions are validated with
`astro_validate_atom_distribution.m`, then initialized with
`astro_initial_spin_state.m`. The benchmark runner still chooses which fixed
input file to load; the helper only validates the matrix and constructs the
deterministic starting spin arrays.

## Plot Orientation

Spin matrices are indexed `(W, L, time)`. Figures map physical length `L` to
the x-axis and physical width `W` to the y-axis. The displayed matrix is
explicitly reversed with `flipud` so increasing physical W follows the
established plotting convention rather than MATLAB row display order.

The benchmark figures are self-contained and do not use
`plot_dat_proc/threedplott.m` or its missing `arrow3` dependency.

## Known Limitations

- GPU numerical results are not guaranteed to reproduce bit-for-bit across
  MATLAB, CUDA, driver, or GPU versions.
- Current ASTRO output has no explicit energy observable.
- The benchmark preserves current `compositionn = 0.1`; the presentation's
  Co0.7Gd0.3 description differs from the audited code.
- Regression checks enforce the existing saved-time contract; they do not
  independently prove physical accuracy of the integrator.
- Historical schema 1.0 records selected parameters rather than the complete
  production configuration. Compatibility checks cover every recorded input;
  they cannot reconstruct omitted optional settings from historical runs.
- Accepted quick/current references cover these deterministic short cases only;
  they do not validate experimental optional paths or stochastic ensembles.
- Width must be reversed when displaying matrix data in the physical
  orientation.
- The current solver path requires a compatible NVIDIA GPU and MATLAB GPU
  support. `rk4=1` is the only supported solver mode; `rk4=0` and `rk4=2`
  are explicitly rejected before integration. The benchmark does not change
  physics to provide a CPU fallback.
- Separate Gd and TM averages are included only as diagnostic quantities, not
  validated physics observables.
