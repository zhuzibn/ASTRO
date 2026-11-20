# Benchmark protection and complete comparison

Implemented 2026-11-19 on `codex-b7e4-harden-benchmarks`, based on
`79289f88aaf258c6612a3515ad55677ac4e24b79`. Validation exercised the working-tree
changes described here; no commit or push was made.

## Scope and adopted behavior

This is software-only work for the existing Class 3 simplified atomistic
fixed-length LLGS model. RE/Gd and TM/FeCo mapping, initialization, field and
torque formulas, production defaults, RK4 integration, sampling, and production
output remain unchanged. Array order is still `(W,L,time)`.

Ordinary benchmarks allocate fresh
`benchmark/candidates/<quick|current>/<unique-run>/` directories. An explicit
`benchmark_output_root` must also be fresh. The path guard resolves existing
filesystem ancestors, including Windows junctions and symbolic links, before
rejecting destinations under `benchmark/baseline/`. Existing destinations fail
before integration. Missing fixed inputs fail rather than regenerating data.

The current reference and quick fixed input were copied into mode-specific
directories. All nine original accepted files remain at their original paths,
and all nine copies are byte-identical. The mapping and SHA-256 hashes are in
[`preservation_manifest.json`](../benchmark/baseline/preservation_manifest.json).
Historical metadata was copied without rewriting its original paths or source
identity. No quick trajectory previously existed; none was promoted during this
task. Default quick comparison raises `ASTRO:MissingBaseline`.

The comparator selects its reference by candidate mode. An optional explicit
reference filename supports isolated tests and candidate-repeat comparison;
it does not change acceptance status. Comparisons require equal recorded
configuration, enabled terms, dimensions, time settings, boundary, solver,
composition, seed, atom distribution, and initial states. Both files must have
valid shapes, finite real data, consistent initial/final arrays, unit spin
norms throughout the trajectory, and summaries consistent with raw arrays.
Every saved spin sample and timestamp now affects the result.

The three existing tolerances are unchanged: averages `1e-8`, spin components
`1e-6`, and norm statistics `1e-8`. The norm threshold also checks every raw
sample. Timestamps must follow the existing integration grid and match the
reference within `eps(runtime)` seconds, following the existing smoke-test
time tolerance. At the default runtime this is `4.038968e-28 s`.

Malformed data raises `ASTRO:InvalidBenchmarkResult`; missing references raise
`ASTRO:MissingBaseline`. Valid but incompatible inputs or excessive differences
return false. Batch callers must assert the returned result.

## Changed files and verification sequence

| Area | Files | Resulting behavior |
|---|---|---|
| Output protection | `benchmark/run_baseline_benchmark.m`, `benchmark/benchmark_candidate_paths.m`, `.gitignore` | Fresh mode-specific candidates; guarded destinations; read-only fixed inputs |
| References | `benchmark/baseline/current/`, `benchmark/baseline/quick/`, preservation manifest | Byte-identical copies, retained original archive, explicit missing quick trajectory |
| Comparison | `benchmark/compare_to_baseline.m` | Input, raw-array, complete-trajectory, and clock gates |
| Tests | `tests/run_benchmark_tests.m`, `tests/run_smoke_tests.m` | CPU corruption/path checks; smoke reads the mode-specific fixed input |
| Documentation | root/benchmark READMEs, AGENTS, audit, CHANGELOG, this report, plan | Current behavior, source ownership, commands, limitations, completion evidence |

The implementation sequence was preservation -> candidate destinations ->
comparison -> corruption/integration verification. Physics-development stages
and new scientific illustrations were inapplicable. The existing flow from
initialization through fields, RHS, and integration remains unchanged.

## Environment

- MATLAB `24.2.0.2740171 (R2024b) Update 1`, launched through the existing WSL
  `matlab` wrapper into Windows MATLAB.
- Windows 11, NVIDIA GeForce RTX 3060 Laptop GPU, compute capability 8.6.
- MATLAB-reported graphics driver `610.60`; CUDA toolkit `12.2000`.
- No dependencies installed and no network access used.

## Checks and results

Before changing the comparator, the following two false passes were reproduced
on temporary copies of the accepted current result:

- Adding `0.1` to `mmx(1,1,2)` left final arrays and summaries unchanged and
  incorrectly returned true, despite a full-trajectory error of `0.1`.
- Adding `1e-15 s` to the second timestamp also incorrectly returned true.

The prechange numerical reference command was:

```bash
matlab -batch "benchmark_mode='current'; benchmark_output_root=fullfile(tempdir,'astro-benchmark-hardening-before-current'); run('benchmark/run_baseline_benchmark.m'); addpath('benchmark'); assert(compare_to_baseline(output_file));"
```

It passed with zero trajectory difference; solver runtime was `83.381943 s`.
Its artifact is under Windows `tempdir/astro-benchmark-hardening-before-current/`.

The new ordinary current benchmark and comparison ran as:

```bash
matlab -batch "addpath('benchmark'); assert(compare_to_baseline('benchmark/baseline/current/output/baseline_result.mat')); benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m'); assert(compare_to_baseline(output_file));"
```

It passed with a `20 x 30 x 101` trajectory, zero full-trajectory difference,
and zero timestamp difference. Solver runtime was `80.114458 s`. Result:
`benchmark/candidates/current/tp6b79e090_4f5b_45ac_8c7e_8bd697f4c1ef/output/benchmark_result.mat`.
Runtimes are observations, not a performance comparison.

CPU comparison and path tests:

```bash
matlab -batch "run('tests/run_benchmark_tests.m')"
```

Passed on the final implementation. Coverage includes:

- Valid current and synthetic quick self-comparisons and a small normalized
  perturbation below tolerance.
- Normalized intermediate-only corruption (`9.877900e-3` maximum difference),
  leaving final arrays and summaries untouched: rejected.
- Two individually valid time grids differing by more than the comparison
  tolerance: rejected, exercising the cross-result clock gate independently.
- Eighteen malformed-data cases applied independently to candidate and
  reference: wrong/shifted/reordered/truncated/nonfinite clocks, nonfinite
  trajectories, bad shapes or norms, missing fields, unsupported schema,
  malformed parameter snapshots, stale summaries, inconsistent initial/final
  arrays, and empty trajectories: all rejected with the expected identifier.
- Six internally valid input mismatches (parameters, enabled terms, boundary,
  time settings, atom mapping, initial state), and both directions of cross-mode
  comparison: rejected.
- Missing quick/explicit references, missing fixed input in an isolated runner
  fixture, existing file/directory destinations, accepted paths, `..` aliases,
  and a Windows directory junction into accepted data: rejected.
- SHA-256 checks for all nine originals and nine mode-specific copies: passed.

An intermediate path-test run failed on the Windows junction fixture: Java
`getCanonicalPath()` alone did not resolve the junction. Resolving an existing
ancestor with `toRealPath()` fixed the issue, and the final suite passed. No
candidate was written through the alias. Final test artifacts are under Windows
`tempdir/tpae4a232e_4c45_426b_8575_4880bd9d3823/`; the final test/Code Analyzer
transcript is `tempdir/astro-benchmark-hardening-final-checks.log`.

Code Analyzer reported no messages for the new path helper or comparator.
The runner has one pre-existing unused-assignment advisory; the test's four
script-input assignments are consumed by `run` and produce static-analysis
unused-assignment advisories. No syntax errors were reported.

Quick smoke and ordinary repeat command:

```bash
matlab -batch "run('tests/run_smoke_tests.m'); quick_repeat_reference=output_file; clear benchmark_output_root; run('benchmark/run_baseline_benchmark.m'); assert(compare_to_baseline(output_file,quick_repeat_reference));"
```

Passed. The smoke candidate had `3 x 5 x 101` saved states, maximum spin-norm
error `2.220446e-16`, and solver runtime `80.721499 s`. Its result is under
Windows `tempdir/tp56dffa37_536f_49fc_932c_0277a73fe972/output/benchmark_result.mat`.
The ordinary quick repeat took `72.233904 s` and passed with zero trajectory,
timestamp, average, and norm-statistic differences. Its result is
`benchmark/candidates/quick/tp17a91478_1285_4ddf_9446_4c365d335aa6/output/benchmark_result.mat`.
This is repeat consistency, not acceptance of a new reference.

`git diff --check` passed. The final diff was reviewed for scope and preserved
line endings; the production MATLAB source files are unchanged. Original and
mode-specific artifact hashes were verified again after the GPU runs.

## Evidence and limitations

Repository evidence consulted: AGENTS, README, audit, benchmark guide and
metadata, benchmark runner/comparator, smoke checks, default configuration,
production result builder, and recent Git history. The workspace CQ-01/CQ-04
adoption matrix was consulted read-only; it is outside this repository's edit
scope and has not been refreshed.

The equations repository's AGENTS and README, `spintronic_methods.tex`, and
`sections/llg_equation.tex` (`eq:llg-gilbert`, `eq:ll-with-flt`) were consulted to
confirm the unchanged model convention. No new physical construction, material
parameter, equation, or scientific claim was introduced, so no paper search or
new scientific-source artifact was needed. Regression agreement is not an
independent validation of the physics.

Historical schema 1.0 does not capture every optional production setting;
compatibility enforcement covers the recorded inputs and cannot recover omitted
provenance. Quick numerical acceptance remains a separate reviewed action.
No solver/field/torque changes were made, so the unrelated field and torque
suites were not rerun. Production `final.mat` was not written.

## Review and commit

After reviewing the diff, one suggested commit is:

```bash
git add .gitignore AGENTS.md CHANGELOG.md README.md audit.md benchmark tests/run_benchmark_tests.m tests/run_smoke_tests.m docs/benchmark_hardening.md plan.md
git commit -m "Protect benchmark references and enforce full trajectory comparisons"
```

Candidate directories are ignored. No commit or push is performed by this task.
The changes are ready for review and a separately authorized commit.
