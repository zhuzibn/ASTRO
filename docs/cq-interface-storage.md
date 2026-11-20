# Validated production API and retained GPU storage — 2026-11-20

The user approved revision 1 with “proceed”, including the callable interface,
schema 2.0, refusal of existing outputs and selective storage. This continues
the known dirty `codex-b7e4-harden-benchmarks` checkout at
`79289f88aaf258c6612a3515ad55677ac4e24b79`; prior benchmark hardening and all
accepted artifacts are preserved. No commit, push, dependency or network work.

All selected post-retention gates passed. The sections below distinguish
pre-change, pre-retention and final execution evidence.

## Preserved model and evidence boundary

This remains Class 3: a simplified two-dimensional GdFeCo-labeled array graph,
one fixed-length unit spin per site, explicit LLGS. Label 1 denotes RE/Gd and
0 denotes TM/FeCo. Arrays remain `(W,L,time)`, with the existing display-axis
convention, four directed neighbor links, open cuts (`bc=1`) or periodic wraps
(`bc=0`). Default geometry is 20-by-30 slots, `d=0.4 nm`, RE fraction 0.1.
No lattice construction, species assignment or interaction topology changed.

| Preserved parameter group | Consumed values/conventions |
|---|---|
| Energies | `Ksim=0.4e-3*ele J`; `Jgdgd=-1.26e-21`, `Jfefe=-2.835e-21`, `Jfegd=1.09e-21 J/link`; nominal `Dsim=128e-6*ele J` |
| Moments and gyromagnetic inputs | `musRE=7.63*mub`, `musTM=2.217*mub J/T`; `gRE=2`, `gTM=2.2`; gamma remains `g*mub/(hbar*ele)` |
| Length/damping | `d=tz=0.4e-9 m` at defaults; `ms=mus/d^3 A/m`; `alp=0.02` |
| Drive | `jcSOT=1e9`, `jcSTT=1.5e9 A/m^2`; `thetaSH=0.2`, `etaSTT=0.8`; `chi=chiSTT=0`; polarizations +y/+z; zero external field |
| Default modes | RK4, open boundaries, DMI, domain-wall initialization and SOT DLT enabled; thermal/dipole/fixed edges/load/save/restart/STT/FLT disabled |
| Timing | `tstep=2e-16 s`, `gpusave=1e-12 s`, two chunks, stride 100; runtime 2 ps and 101 retained states |
| Remaining inputs | The factory retains all fixed-edge vectors/counts, macrocell dimensions, 100 K temperature and restart filename exactly |

The deterministic fields keep `-sum(J*neighbor)/mu`, uniaxial
`2*Ksim*sz/mu`, Zeeman field and the existing signed DMI L/W operator. Energy J
divided by moment J/T yields tesla. The positive-J antiparallel exchange
convention, anisotropy `-Ksim*sz^2`, species torque coefficients, damping cross
terms and legacy eV-s `hbar` conversion are unchanged. Four coupled stages
recompute fields; only the combined update is normalized. No energy observable
was introduced. Thermal/SOT/STT remain outside conservative energy.

`constantfile.m`, `astro_initial_spin_state.m`,
`astro_validate_atom_distribution.m`, `astro_exchange_neighbor_coefficients.m`,
`astro_evaluate_field_terms.m`, `astro_torque_coefficients.m`, `field_calc.m`,
`dipole_calc.m` and `atomgpurk4.m` remain byte-identical to the pre-change capture.

Exact material/structure/neighbor-shell/DMI attribution, crystallographic basis,
pair normalization and disorder interpretation remain **REFERENCE MISSING**.
The searched local paper catalog and reviewed EE237 week6-sw-model summary
(slides 19–23) did not establish them. Shared equation sources
`spintronic_methods.tex`, `symbols.tex`, `sections/llg_equation.tex`
(`eq:llg-gilbert`, `eq:ll-with-flt`) provide convention context, not material
evidence. No source PDF, publication parameter, equation or presentation changed.

## Adopted software decisions

`astro_default_config` now returns editable nominal inputs. `astro_validate_config`
rejects unknown/missing fields, bad types/shapes/ranges/dependencies and nonfinite
derived fields/torques. It computes gamma, magnetization, polarization components,
torque amplitudes and run counts once. `tz` remains an independent explicit input;
editing spacing does not silently edit thickness. Nominal DMI stays in the request
and its flag gates the effective energy. Every previously consumed default was
compared exactly with the recorded old factory output.

`astro_run(cfg,output_file)` binds execution to its own tree and restores caller
cwd/path and CPU/GPU RNG states. `''` is memory only; omitted output requests
caller-relative `final.mat`. `main` is a default caller with its existing output
override. Benchmarks call the same API, preserving benchmark version 1.0 and the
exact accepted `parameter_snapshot` inventory. New production configuration,
units, solver and provenance records are separate benchmark metadata.

Only hidden-state replacements were added: optional fixed `atom_distribution`,
explicit `initial_state`, `rng_seed` and `distribution_file`. Named MAT loads
validate site counts, dimensions, finite full arrays and unit spins before GPU
work; extra MAT variables cannot supply parameters. The historical `randperm`
draw remains before explicit fixed-site replacement. Default CPU shuffle/file
policy stays; explicit seeds select CPU twister and seed the current GPU generator.
Recorded complete generator states, rather than a seed alone, identify execution.

Existing outputs always fail. Real ancestors resolve aliases before checking
baseline storage, preservation manifest and active inputs; hard-linked inputs
cannot be replaced. A second check precedes exclusive hard-link publication of a
serialized temporary file. There is no overwrite fallback. Distribution saving
uses the same fresh-file contract and stops with `ASTRO:DistributionSaved`.
Paths require an existing parent. Spin restart files are not solver/RNG checkpoints.

Production schema **2.0** retains prior section names and adds separate requested/
effective configuration, units, solver/sample policy and raw invariants. Metadata
contains UTC, resolved root source paths/SHA-256, actual Git root/status or failed
probe information, MATLAB/toolboxes/device, active input hashes and CPU/GPU RNG
before/after. Ancestor Git identity is not mislabeled as the source checkout.
Accepted schema-1 benchmark files remain untouched.

## Storage and optional-path boundary

The retained path uses two GPU working state planes and a GPU buffer for one
chunk's requested samples. It gathers that buffer once per component per chunk.
The first chunk includes t=0; later chunks omit the shared initial boundary;
every requested sample and final time remain. Stage arithmetic, field calls,
random draw order, per-step counters and the asymmetric historical fixed-edge
ranges are preserved. There is no diagnostic-only change to dynamics.

Pre-change short captures exercised modes 0, 2 and 3, thermal noise, fixed edges,
periodic boundaries and stride 1. **Dipole mode 1 failed before changes** because
`hdipolex_` was undefined. Its legacy dense-storage branch remains intact rather
than claiming a verified migration. That branch is a scoped CQ-03 limitation;
other optional-path replays establish execution equivalence, not physical or
stochastic-ensemble validity. Unsupported Heun/PC4 remain rejected.

## Evidence and commands

Fresh artifacts/harnesses are under
`D:/Git_control/spin_dynamics/.sisyphus/cq-followup-20261120-v1/`.
The `atomistic_v2/before/` directory preserves root MATLAB bytes;
`approved-plan.md`, `resolved-defaults.mat`, `dense-short.mat` and
`before-current/` retain the agreed scope and old controls. Windows MATLAB
R2024b Update 1, PCT 24.2, RTX 3060 Laptop GPU, driver 610.60, toolkit 12.2 were
used. GPU suites run sequentially; CPU-only checks were identified separately.

Completed pre-retention gates:

- Original current-size benchmark: every accepted trajectory sample, timestamp,
  input and norm statistic matches exactly; integration took 178.128073 s.
- Exact editable/resolved-default split and independent torque checks pass.
- CPU comparator/path/preservation, deterministic field and torque checks pass
  (`astro-cpu-contracts.log`); intentional corrupted fixtures reject.
- The complete interface suite passes 87 invalid configurations plus input-file,
  existing/late-output, real-junction/hard-link, schema round-trip, dirty-source,
  non-checkout snapshot, caller-shadow/RNG and main/API tests. Artifacts:
  `benchmark/candidates/interface-56c04a94-d075-4d63-babb-56df65f81d48/`.
- All seven executable pre-change short controls and their dense subsets match
  with maximum component error zero and exact CPU/GPU generator states. No
  executed mode-1 pass is claimed.

Post-retention seven-case replay and the minimum two-update/multi-chunk control
pass with maximum component error zero. Dense subsets, chunk endpoints and
CPU/GPU generator states are exact. The repeated interface suite, additional
invalid loaded-spin/dimension cases and the documented README example pass;
final interface artifacts are
`benchmark/candidates/interface-07a92eca-c6f0-48d4-8e9d-57ed712c5ec3/`.

Actual allocated array elements at defaults measure **72,014,400 bytes** of old
dense GPU history versus **28,800 bytes** of rolling state plus **734,400 bytes**
of retained GPU samples (763,200 bytes combined). Retained host output stays
1,454,400 bytes. This is array storage, not process/device peak memory or a
speedup claim; stages, coefficients and allocator overhead are excluded.
A 24-update/three-chunk/stride-2 control gathers exactly nine component batches
and 1,248 elements both before and after. No unretained spin history is gathered.
Measurements are `allocation-measurements.mat` and `transfer-measurements.mat`
under the project task folder. Quick smoke passes with 101 frames and maximum
norm error `2.220446e-16` (98.617846 s); its candidate is
`C:/Users/zzf-m/AppData/Local/Temp/tp440af0f8_abfc_4be8_85ce_feb844bb513c/`.
This is an invariant smoke check, not acceptance of a quick baseline.
The accepted current-mode comparison passes with zero differences for every
saved component, timestamp, recorded input and norm statistic; integration took
97.810819 s. The candidate is `atomistic_v2/after-current/output/benchmark_result.mat`
under the task root. Before/after timings are observations from separate runs,
not a controlled speedup measurement. All selected final gates completed with
exit status 0 in `astro-final.log`. The exact harness is:

```bash
matlab -wait -logfile 'D:/Git_control/spin_dynamics/.sisyphus/cq-followup-20261120-v1/astro-final.log' -batch "run('D:/Git_control/spin_dynamics/.sisyphus/cq-followup-20261120-v1/finish_astro_checks.m')"
```

It calls `check_prechange_captures`, `run_interface_tests`,
`measure_astro_allocations.m`, `measure_astro_transfers.m`, `run_smoke_tests`,
then current-mode `run_baseline_benchmark` and asserts `compare_to_baseline`.
Current tolerances remain 1e-6 per component, 1e-8 for means/raw norms and
`eps(runtime)` for timestamps. Quick smoke/repeat candidates do not establish
the missing accepted quick trajectory. Neither historical provenance omissions
nor missing references were repaired by altering accepted files.

Read-only independent reviews checked interface ownership/source isolation,
benchmark compatibility, the exact unchanged RK block, storage/indexing and
optional-path call order. They do not substitute for the executed gates above.
