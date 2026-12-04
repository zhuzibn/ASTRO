# ASTRO
ASTRO (atom spintronic dynamics) is an atomistic model developed by COSMAL group for the simulation of spin dynamics in 2D ferrimagnet GdFeCo. This model can be modified to support simulating ferromagnet, antiferromagnet in 2D or 3D structure.

## Citation

If you used this environment for your experiments or found it helpful, consider citing the following papers:
1D FiM: [Phys. Rev. Appl. 13, 034040 (2020)]
2D FiM: [Phys. Rev. B 106, 184419 (2022)]
3D FiM: [Appl. Phys. Lett. 124, 012405 (2024)]
AFM: [Phys. Rev. B 109, 134433 (2024)]

## Verification

Production simulation defaults are defined in `astro_default_config.m` and
validated and resolved by `astro_run`, called by both `main.m` and the benchmark runner. Benchmark runs override
the fixed atom distribution, RNG seed and output path; quick mode also overrides
the lattice size.

Ordinary benchmark runs write to fresh, ignored
`benchmark/candidates/<quick|current>/<unique-run>/` directories. Accepted
references are separated by mode. Each candidate exclusively claims its run
directory before GPU work, so competing callers cannot share it. Current retains
its historical accepted trajectory; quick and the complete-input contracts for
both modes were explicitly accepted on 2026-12-03. Default comparison verifies
the [accepted manifest](benchmark/baseline/acceptance_manifest.json), complete
inputs and all saved samples. [Acceptance evidence](docs/cq01-cq04-reference-review.md)
distinguishes the current replay contract from omitted historical metadata.
Original accepted artifacts remain unchanged. See [benchmark/README.md](benchmark/README.md) for paths, explicit
output selection, comparison tolerances, and missing-reference behavior.

Run the CPU-only benchmark comparator and output-protection checks:

```bash
matlab -batch "run('tests/run_benchmark_tests.m'); run('tests/run_reference_contract_tests.m')"
```

These checks reject intermediate-state corruption, incorrect timestamps,
incompatible recorded inputs, invalid arrays, and protected output destinations.
Comparison enforces every saved spin sample and timestamp. To run and compare
the accepted current-size case with its full-input contract:

```bash
matlab -batch "benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m'); assert(compare_to_baseline(output_file))"
```

Deterministic atom-distribution validation and initial spin construction are
implemented in `astro_validate_atom_distribution.m` and
`astro_initial_spin_state.m`. `astro_run` owns validated random/fixed inputs and named distribution/restart
loads, while the pure initializer preserves the current RE/Gd and TM/FeCo
sign conventions exactly.

Run the deterministic invariant smoke checks from the repository root:

```bash
matlab -batch "run('tests/run_smoke_tests.m')"
```

The smoke command runs the quick benchmark into a temporary candidate
directory and exits nonzero if the fixed atom distribution, trajectory shape,
finite spin values, spin normalization, or saved-time contract regresses.
It also checks that unsupported solver selections `rk4=0` and `rk4=2` fail
with the documented `ASTRO:UnsupportedSolver` error before integration, and
that deterministic initialization matches the previous fixed-input formula
exactly.

Run deterministic boundary and field-term checks from the repository root:

```bash
matlab -batch "run('tests/run_field_tests.m')"
```

The field command checks `bc=1` non-periodic and `bc=0` periodic neighbor
behavior on small fixed atom matrices. It also verifies exchange,
anisotropy, DMI, and external-field terms separately against hand-derived
expected values while leaving thermal and dipole terms out of scope.

Run the deterministic LLGS torque checks:

```bash
matlab -batch "run('tests/run_torque_tests.m')"
```

The torque command checks the explicit LL kernel against the implicit Gilbert
equation and exercises all four damping-like/field-like flag combinations for
both SOT and STT. The two flags gate their terms independently; a field-like
amplitude is its signed ratio times the corresponding ungated reference
amplitude.

## Custom parameters

Use MATLAB with Java enabled, Parallel Computing Toolbox and a supported NVIDIA GPU (checks
use R2024b Update 1). Load the editable inputs, change them and call the same
function used by production and benchmarks:

```matlab
cfg = astro_default_config();
cfg.natomW = 4;                  % width slots
cfg.natomL = 8;                  % length slots
cfg.alp = 0.03;                  % dimensionless damping
cfg.jcSOT = 2e9;                 % A/m^2
cfg.gpusave = 8*cfg.tstep;        % s per chunk; tstep is 2e-16 s
cfg.gpurun_number = 3;           % three chunks
cfg.savetstep = 2;               % retain every second update
cfg.rng_seed = 7;                % reproducible CPU and GPU initialization
result = astro_run(cfg, '');     % in-memory result; no file created
```

This example was executed in the 2026-11-20 interface follow-up. Its short-run
values illustrate the interface; they are not a validated GdFeCo parameter set. The complete editable list and units are in
[`astro_default_config.m`](astro_default_config.m). Unknown/missing fields and
unsupported solver modes fail before integration. Constants remain in
`constantfile.m`; gamma, magnetization, polarization components, torque amplitudes
and run counts are derived once by `astro_validate_config`. Do not add these
computed fields to `cfg`. `tz` is an independent film thickness input; changing
spacing `d` does not change `tz`. `Dsim` is the nominal energy; `DMIenable` gates
its effective value.

Keep `rk4=1`. Dimensions are integers at least two, composition lies in `[0,1]`,
and time steps are positive. `gpusave/tstep` must be an integer of at least two,
and `savetstep` must divide it. Polarizations are real unit row vectors.
Optional `atom_distribution` is a full double W-by-L matrix with 1=RE/Gd,
0=TM/FeCo and the requested site count. Optional `initial_state` is a full double
W-by-L-by-3 array of Cartesian unit spins. They conflict with their respective
file-loading options. The validator also checks flags, macrocell divisibility,
fixed-edge vectors/ranges, finite derived coefficients and file dependencies.

`rng_seed=[]` retains the legacy CPU shuffle policy for ordinary runs; explicit
seeds set CPU twister and the current GPU generator. The runner restores caller
cwd, path and CPU/GPU RNG states. Thermal and fixed-edge paths remain
experimental. The user deferred all dipole implementation on 2026-12-03; keep
`dipolemode=0` for the current adopted scope. Legacy modes 1–3 remain unchanged:
mode 1 still has its missing-field failure, and prior execution checks do not
establish dipole validity. Future dipole work requires separate scope.

## Production output

`main` calls defaults and requests `final.mat`, or the existing
`astro_output_file` override. It discards workspace parameter overrides. Use the
API above to customize inputs. Existing output files now fail before integration;
there is no overwrite option. Choose a fresh file in an existing parent directory:

```matlab
cfg = astro_default_config();
output_file = [tempname, '.mat'];
result = astro_run(cfg, output_file);
loaded = load(output_file, 'astro_result');
```

An omitted output argument requests `final.mat` in the caller directory; `''`
returns only in memory. Paths resolve relative to the caller. Baseline storage,
its preservation manifest and active input files are protected, including real
junctions and existing hard links. Serialization publishes exclusively, so a
late writer cannot be replaced. Distribution saving uses the same protection,
then stops with `ASTRO:DistributionSaved` as an explicit save-only workflow.
Distribution inputs require `atomtype_`; restart inputs require `mmxstart`,
`mmystart`, `mmzstart`, `natomWcheck` and `natomLcheck`. Extra MAT variables cannot
supply solver settings. Neither format is a complete solver/RNG checkpoint.

Production MAT files contain only `astro_result`, now schema **2.0**. Existing
`configuration`, `atom_distribution`, `initial_state`, `trajectory`, `timestamps`
and `provenance` sections remain. `requested_configuration` and
`effective_configuration` separate nominal inputs from consumed values. Units,
solver/sampling policy and raw norm checks are explicit. Provenance records UTC,
resolved source paths/SHA-256, actual Git root/status or probe failures,
MATLAB/toolboxes/device, input hashes and CPU/GPU RNG states before and after.
Old accepted benchmark files retain their original schema and bytes; candidates
keep the comparison fields and add current production provenance separately.

Run API/ownership/provenance checks with:

```matlab
run('tests/run_interface_tests.m');
```

CQ-03 is implemented for the current non-dipole (`dipolemode=0`) result contract:
explicit schema/provenance, validated save/load, and two working GPU states plus
one chunk of requested samples. All dipole implementation is deferred; mode 1's
legacy dense path is unchanged. See the [scope/evidence review](docs/cq03-nondipole-scope.md)
and [original interface/storage report](docs/cq-interface-storage.md) for the
model boundary, measurements and verification limitations.
