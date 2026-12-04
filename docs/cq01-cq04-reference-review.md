# ASTRO CQ-01/CQ-04 repair and reference review — 2026-12-03

The benchmark ownership repair and complete-input comparison are implemented.
Two quick GPU runs agree exactly, and the post-change current run agrees with
both the pre-change run and the historical accepted trajectory. Existing
simulation sources and accepted reference bytes are unchanged.

**Completed and accepted on 2026-12-03.** After reviewing the concrete 11-file
proposal, the user explicitly replied “approve”, separately from implementation
plan approval. The files are registered in protected baseline storage and the
[accepted manifest](../benchmark/baseline/acceptance_manifest.json) records that
approval. Default comparisons pass for quick and current with complete inputs
and zero numerical differences. CQ-01 and CQ-04 are implemented within this
supported deterministic scope; the [plan](../plan.md) is closed.

Branch: `codex-1203-astro-cq01-cq04`, based on
`2cd52c05d7c30218b08726695c021b658a50e7fa`. No commit or push was performed.
This task edits only ASTRO benchmark software/tests/documentation and its
workspace-matrix evidence. It makes no edits to the other four audited projects
or CrI3. Concurrent ODE acceptance updates in the shared matrix and workspace
CHANGELOG were observed and preserved.

## Behavior and evidence boundary

- [Exclusive claim](../benchmark/benchmark_claim_directory.m): resolve and check
  the output path, create missing parents, then claim the final run directory
  with exclusive filesystem creation. The runner does this after fixed-input
  validation and before GPU work or output writes. A competing caller cannot
  become owner or rewrite the winner's files. Failed runs retain their directory.
- [Reference reader](../benchmark/benchmark_read_reference.m): read only a
  versioned, explicitly accepted manifest with exactly quick/current; check
  every input/result/contract/metadata hash and storage boundary, including the
  other mode's inventory. Missing/unaccepted/corrupt sets fail without repair.
- [Complete inputs](../benchmark/benchmark_result_inputs.m): validate the full
  requested configuration and derive its effective values using the unchanged
  validator; cross-check legacy snapshots, flags, actual sites and initial
  spins. Compare units/solver, fixed-input SHA-256 and initial CPU/GPU RNG
  policy/state exactly. Inactive settings are included.
- [Comparator](../benchmark/compare_to_baseline.m): retain every legacy field,
  full trajectory/clock and raw-invariant gate. Explicit modern MAT pairs use
  full inputs; a pair containing a historical MAT announces its limited legacy
  comparison. Explicit reference-directory verification does not register or
  promote it. There is no automatic acceptance command.

The guarantee covers cooperating benchmark callers on the tested filesystem;
it does not cover hostile replacement of ancestors. The existing production
publisher remains unchanged. A complete-input mismatch is a regression failure,
not permission to relax tolerances. RNG-state equality may expose runtime
portability differences even with disabled thermal noise.

## Accepted additions and existing identities

The original review package remains an unchanged, ignored **proposal archive**:
[`benchmark/candidates/cq-20261203-reference-proposal/`](../benchmark/candidates/cq-20261203-reference-proposal/).
Its [proposed manifest](../benchmark/candidates/cq-20261203-reference-proposal/acceptance_manifest.json)
has `status=proposed` and is deliberately rejected by the reference reader.
Human-readable full inputs are available for
[current](../benchmark/candidates/cq-20261203-reference-proposal/current-review-inputs.json)
and [quick](../benchmark/candidates/cq-20261203-reference-proposal/quick-review-inputs.json).
They include actual site/initial arrays, all 57 requested fields and all 80
effective fields.

Registration added **11 files** inside the already protected
`benchmark/baseline/`: quick trajectory, five quick figures, quick metadata,
quick and current input-contract MAT files, current replay metadata, and an
acceptance manifest. Only the manifest's status/acceptance-record fields changed
from the reviewed proposal. All ten other additions retain their reviewed bytes;
all 20 files previously in baseline storage remain unchanged. The review JSON
files and disposable verification directory are not accepted artifacts.

The current entry continues to point at the old accepted MAT. Its separate
contract describes a newly verified replay, not recovered original missing
metadata. Historical source commit `638325cfc905ee57ce98f17ae57e6d43cf44a9f1`,
`benchmark/run_baseline_benchmark.m`, control/material/torque/time blocks,
records `tz=d=0.4e-9 m`, `chi=chiSTT=0`, CPU seed 104729 and the unchanged
active physics/time inputs. Inactive macrocell/edge/file settings and the new
GPU RNG record are replay inputs only. The original current metadata records
MATLAB R2024b Update 1 and an RTX 3060 Laptop GPU; it remains untouched.

| Existing artifact | SHA-256 |
|---|---|
| Current accepted trajectory | `69366c60e8deea7e330bb484e04732420f7bef547282baa2b4e4bee9a66d6c9c` |
| Current fixed input | `ac50f35db329f181419326358c79cd84e1565348d892aeeb85b68be9994ce1dd` |
| Quick fixed input | `a4d630bbdaaf9e01cd8d5f549ec628cf578b02c000f8268939cbc10df6250952` |

| Accepted path relative to `benchmark/baseline/` | SHA-256 |
|---|---|
| `acceptance_manifest.json` | `8e85d2dee0a14cf6ea981a7d811ad72b6725d996b6a08f8a5c02b922d9a930f3` |
| `current/input_contract.mat` | `848bdd1085abc0f45d7e582ec5e1f79c0e37ee09c240cf53c1267314fdca41ef` |
| `current/replay_metadata.md` | `a0de56f0727baccf027ccc8db92c862a901396c97fa102a8c4328fb76d8ec05c` |
| `quick/baseline_metadata.md` | `76f75376bcce038f33e7bb725b482163781a1f9b0604e41994df98461e943be4` |
| `quick/figures/atomtype_matrix.png` | `799302aff04fb95f302adc7f34eeab99c4abd5e3b0e8b375abc9bdcb7a1bf70e` |
| `quick/figures/average_spin_vs_time.png` | `8a25d199e69c0006f711b68d984fdc567bf9fcfadcea16e65fde3ae5c11e3819` |
| `quick/figures/final_mz.png` | `1b4b5db8268461dc01d5ae4114bd4148f4faf6933174a1e5a818f869706931af` |
| `quick/figures/initial_mz.png` | `07e3b7a163c564eac4b5f666afe3355da231b7d834ce4d1bc272acfb53982ac0` |
| `quick/figures/spin_norm_histogram.png` | `d4c92ebd860318ad7c2f7baf87b3b446b552c8c9ab68d288a7d687c5686427aa` |
| `quick/input_contract.mat` | `c41e1fdd1837185220ff9b10fc6e102c4f82fb8509d66e1c048b0de8a2124000` |
| `quick/output/baseline_result.mat` | `d499af2369dabc16577a4c4b3dc328c1379d622ff3d8cfd2c39e1bab19e0fa5c` |

The accepted manifest has `status=accepted` and the user's dated approval record.
The unchanged proposal manifest retains digest
`191986e2915c7741bd7e88813bb574c1db51d7506a8d2b426b4a1f87c870f4e7`.
All ten data/metadata/figure additions have the same digests in both locations.

## Validation

Environment: Windows MATLAB `25.2.0.2998904 (R2025b)`, Parallel Computing
Toolbox 25.2, NVIDIA GeForce RTX 5070 Ti Laptop GPU, compute capability 12.0,
driver 591.76, MATLAB CUDA toolkit 12.2. The existing WSL launcher sets
`MW_CUDA_FORWARD_COMPATIBILITY=1`; MATLAB warned that GPU libraries needed
recompilation. No dependency was installed and no numerical tolerance changed.

The candidates' Windows Git probes returned exit 128 because the repository's
Windows owner SID belongs to the earlier computer. Their original probe failures
remain in provenance. WSL Git independently verified HEAD/branch and all 25
root simulation hashes, which are also stored in each candidate. A later
interface check uses a process-local `safe.directory` entry for this exact
repository; no persistent Git configuration is edited.

| Check | Result |
|---|---|
| CPU benchmark tests | Pass: middle-sample corruption, clocks, raw norms, inputs, missing references/inputs, existing/protected/aliased outputs, stale claim, 18 artifact hashes |
| CPU full-input/reference tests | Pass: synthetic current/quick fixtures, complete modern repeat, omitted historical parameters, requested/effective inconsistency, units/solver/RNG/input identity, absent modes/files, corrupt hashes, unaccepted manifest and path escape |
| Two MATLAB worker claims | Pass: both prechecked the same missing path; exactly one claimed it; the loser returned `ASTRO:BenchmarkOutputExists`; only the winner wrote its sentinel |
| Pre-change current vs historical current | Pass: all compared differences zero; integration 48.381739 s |
| Quick run 2 vs quick run 1 | Pass: complete inputs and all numerical differences zero; integration 40.674497 / 46.785557 s |
| Post-change current vs historical current | Pass: legacy fields and all numerical differences zero; integration 49.103258 s |
| Post-change current vs pre-change current | Pass: full inputs and all numerical differences zero |
| Production interface rerun | Pass: 87 invalid configurations, derived inputs, named files/aliases, schema round trip, source/RNG isolation and shadow/snapshot/main checks; exact-repository process-local Git trust enabled |
| Proposed reference package | Pass: post-change current and both quick runs against an identical disposable manifest set; real `proposed` manifest correctly rejected |
| Registered default comparisons | Pass: pre/post current and both quick candidates against the canonical accepted manifest; complete inputs match and all numerical differences are zero |
| Post-registration protection | Pass: both benchmark and production guards reject all 31 baseline files; hashes unchanged; an absent manifest in an empty fixture fails without creating one |
| Preservation | All 25 root MATLAB files, all 18 old original/copy artifacts and the old preservation manifest are byte-identical |

The GPU checks include all 101 saved frames (`3 x 5` quick, `20 x 30` current),
actual timestamps, initial/final states, final averages and norm statistics.
Tolerances remain component `1e-6`, mean/norm `1e-8`, clock `eps(2e-12)`
(`4.038968e-28 s`); input equality is exact. Timings are observations, not a
performance comparison or speedup claim.

### Commands and retained logs

Commands run from `D:/Git_control/spin_dynamics/atomistic_v2`, launched through
`matlab -wait -batch` from WSL. CPU scripts:

```matlab
run('tests/run_benchmark_tests.m')
run('tests/run_reference_contract_tests.m')
run('tests/run_benchmark_claim_tests.m') % two Processes workers; no GPU needed
run('tests/run_interface_tests.m')
```

The interface test initially stopped at its existing line-54 Git-provenance
assertion. The diagnostic established the owner-SID mismatch above; no production
code or assertion was modified. The rerun is recorded in
[`review_validation.m`](../benchmark/candidates/cq-20261203-claim-race/review_validation.m).
The script appends an exact-repository `safe.directory` entry through
`GIT_CONFIG_COUNT/KEY_n/VALUE_n` in that MATLAB process only.

The pre-change run used the original comparator before implementation:

```bash
matlab -wait -batch "cd('D:/Git_control/spin_dynamics/atomistic_v2'); benchmark_mode='current'; benchmark_output_root=fullfile(pwd,'benchmark','candidates','cq-20261203-before-current'); run('benchmark/run_baseline_benchmark.m'); assert(compare_to_baseline(output_file)); fprintf('PRECHANGE_CURRENT_RESULT=%s\n',output_file);"
```
The post-change generation loop was:

```matlab
cq_modes={'quick','quick','current'};
cq_dirs={'cq-20261203-quick-1','cq-20261203-quick-2','cq-20261203-after-current'};
cq_files=cell(1,3);
for cq_index=1:3
    benchmark_mode=cq_modes{cq_index};
    benchmark_output_root=fullfile(pwd,'benchmark','candidates',cq_dirs{cq_index});
    run('benchmark/run_baseline_benchmark.m');
    cq_files{cq_index}=output_file;
    benchmark_result_inputs(load(output_file));
end
assert(compare_to_baseline(cq_files{2},cq_files{1}));
assert(compare_to_baseline(cq_files{3},fullfile(pwd,'benchmark','baseline','current','output','baseline_result.mat')));
assert(compare_to_baseline(cq_files{3},fullfile(pwd,'benchmark','candidates','cq-20261203-before-current','output','benchmark_result.mat')));
```

Those directories now exist; reruns must choose fresh names. Each candidate's
metadata records its exact generation expression. Package preparation is in
[`prepare_proposal.m`](../benchmark/candidates/cq-20261203-claim-race/prepare_proposal.m).
It creates contracts from actual candidate inputs/provenance and validates a
byte-identical disposable reference copy with an explicitly labelled test-only
acceptance record. The real proposal remains unaccepted and is tested to reject.
Preparation wrote nothing under the real `benchmark/baseline/`. Registration
occurred only after the separate user approval recorded above.

Retained ignored logs:
[`cpu-stage2.log`](../benchmark/candidates/cq-20261203-claim-race/cpu-stage2.log),
[`claim-race.log`](../benchmark/candidates/cq-20261203-claim-race/claim-race.log),
[`cpu-stage3.log`](../benchmark/candidates/cq-20261203-claim-race/cpu-stage3.log),
[`gpu-stage4.log`](../benchmark/candidates/cq-20261203-claim-race/gpu-stage4.log),
[`final-validation.log`](../benchmark/candidates/cq-20261203-claim-race/final-validation.log),
[`git-diagnostic.log`](../benchmark/candidates/cq-20261203-claim-race/git-diagnostic.log),
and [`review-validation.log`](../benchmark/candidates/cq-20261203-claim-race/review-validation.log).
Some compound/quoted WSL launch attempts failed before MATLAB startup with
`UtilBindVsockAnyPort: socket failed 1`. Plain approved MATLAB launches worked;
failed launches are not counted as tests. The failed interface assertion is
retained in `final-validation.log` and is not reported as a passing run.

## Preserved scientific specification and consulted sources

Class 3 simplified two-dimensional, two-species, fixed-length LLGS model.
`1=RE/Gd`, `0=TM/FeCo`; this is not a new crystallographic GdFeCo model.
The approved model specification below and the
[prior implementation report](cq-interface-storage.md) remain applicable:
exchange, anisotropy, DMI, species-resolved SOT; open array boundaries in these
benchmarks, coupled RK4, normalization after the combined update, 5-degree
species-opposed/domain-wall initialization. Thermal, dipole, fixed edges,
field-like SOT and both STT terms are disabled. No structure, field, torque,
integration, parameter, normalization or sampling formula changed.

The baseline retains `d=tz=0.4e-9 m`, composition 0.1, `alp=0.02`,
`tstep=2e-16 s`, two `1e-12 s` chunks and stride 100. The run seed is 104729;
quick's fixed-distribution generation seed is 104730. The stored matrices,
not regeneration from those seeds, determine the actual sites.

Read-only methods context: `/mnt/d/Git_control/spintronic_methods/AGENTS.md`,
`README.md`, `spintronic_methods.tex`, `symbols.tex`, `sections/hamiltonian.tex`
and `sections/llg_equation.tex`; labels `eq:atomistic-hamiltonian`,
`eq:atomistic-effective-field`, `eq:llg-gilbert`, `eq:ll-with-flt`. These locate
conventions; they do not source ASTRO's physical material/topology choices.
No methods repository file was modified or compiled.

Local knowledge-base lookup consulted `papers.jsonl` and `paper-catalog.md`,
then the full processed
[ferrimagnet synthesis](/mnt/d/Git_control/paper-knowledge-base/topics/spin-orbit-switching-of-ferrimagnets.md)
and [EE237 Week 15a summary](/mnt/d/Git_control/presentation-knowledge/notes/ee237/week15a-afm/summary.md).
Their LLB/3D or antiferromagnetic models do not establish this simplified
lattice's exact parameters. No individual source PDF, OneDrive paper artifact,
online publication, or C2DB entry was accessed. No knowledge-base record changed.

Exact material/crystal/DMI provenance remains **REFERENCE MISSING**:

| Physical detail | Preserved implementation | Evidence boundary |
|---|---|---|
| Layer/lattice/basis/stacking/coordinates | Existing simplified array; no builder change | Exact material structure is unreferenced; new construction remains out of scope |
| Species/disorder | Fixed matrices, 1=RE/Gd and 0=TM/FeCo | Input hashes establish software identity, not physical alloy attribution |
| Neighbor shells/distances/multiplicities/exchange assignment | Unchanged initialization/field helpers | Material shell mapping remains unreferenced; no topology reassignment |

The atomistic energy/moment convention (J divided by J/T gives T), gamma in
rad/(s T), eV-s `hbar` conversion and Gilbert damping cross terms are unchanged.
Conservative fields, nonconservative torques, integration and orchestration keep
their existing boundaries; persistence logic does not enter the RHS. No new
illustration is needed because geometry and topology are untouched. No new
scientific choice needs those unresolved data in this benchmark-only repair. Regression agreement is not physical validation;
there is no energy observable, stochastic-ensemble claim, restored Heun/PC4
support, or repair of the pre-existing dipole-mode-1 failure.

## Acceptance and closure

The user approved implementation revision 1, then separately approved the
reviewed 11-file reference package with “approve” on 2026-12-03. Registration
checked the review digests and all absent destinations first, created new files
exclusively, and published the accepted manifest last. It did not overwrite any
existing baseline or alter the old preservation manifest. Default comparisons
and CPU negative tests then passed without new integrations.

Post-registration commands (from the ASTRO root through `matlab -wait -batch`):

```matlab
addpath('benchmark');
for accepted_run={'cq-20261203-before-current','cq-20261203-after-current','cq-20261203-quick-1','cq-20261203-quick-2'}
    assert(compare_to_baseline(fullfile(pwd,'benchmark','candidates',accepted_run{1},'output','benchmark_result.mat')));
end
run('tests/run_benchmark_tests.m');
run('tests/run_reference_contract_tests.m');
run('benchmark/candidates/cq-20261203-claim-race/acceptance_protection.m');
```

Retained logs:
[default comparisons and CPU checks](../benchmark/candidates/cq-20261203-claim-race/acceptance-validation.log),
[all-reference protection and missing manifest](../benchmark/candidates/cq-20261203-claim-race/acceptance-protection.log).
The protection check hashes every baseline file before/after refused writes;
missing-manifest tests use a fresh empty directory, never altered accepted data.

All six planned stages are complete: preservation/reproduction, exclusive claims,
full-input contract tests, candidate generation, explicit reference acceptance,
and registration/default-mode/protection checks. The current contract remains
supplemental replay evidence; physical-source and optional-path limitations above
are unchanged. No required CQ-01/CQ-04 work remains.

Documentation impact: README, benchmark README, AGENTS, CHANGELOG, audit, closed
plan, this report and the workspace adoption matrix are updated. The workspace
CHANGELOG adds one ASTRO completion entry; its separate ODE entry is preserved.
Final review passed: 157 local link/anchor checks (CrI3 links excluded), new-file
whitespace, both repositories' `git diff --check` and `git diff --cached --check`,
empty staged lists, and all old/new artifact and source hashes. All 11 additions
are unignored and available for a later explicitly requested commit. No root
MATLAB line ending changed.

Commit readiness: implementation, acceptance and checks are complete. If explicitly
requested, a suitable message is
`git commit -m "Complete ASTRO regression contracts and exclusive benchmark outputs"`.
No commit/push is performed by this task.
