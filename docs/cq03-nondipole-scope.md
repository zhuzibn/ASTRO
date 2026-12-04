# ASTRO CQ-03: non-dipole result contract — 2026-12-03

**Implemented for the current `dipolemode=0` scope.** The user instructed:
“ignore dipole implementation, this feature will be implemented in future”.
All dipole implementation (modes 1–3) is therefore deferred future work, outside
this CQ-03 adoption claim. No dipole branch was repaired, disabled or optimized.
This is a scope/evidence update, not a new numerical implementation.

The existing schema-2 production contract already meets the applicable CQ-03
requirements. The earlier Partial rating was tied to mode 1's failing dense
storage branch. That limitation remains real, but no longer blocks adoption for
the explicitly selected non-dipole scope. Existing physical-source limitations,
experimental thermal/fixed-edge paths and unsupported Heun/PC4 solvers remain.

## Verified contract

| CQ-03 requirement | Evidence |
|---|---|
| Explicit versioned result | `astro_build_production_result.m` creates schema 2.0; production saves only the top-level `astro_result` variable |
| Actual inputs and ordering | Requested/effective configuration, units, RE/TM site mapping, initial spins and `(W,L,time)` trajectories are recorded |
| Sampling and invariants | Actual clocks match the configured grid, including initial/final states; raw arrays are finite and normalized |
| Source/runtime/randomness | Source hashes, Git probes/status, creation time, MATLAB/toolboxes/OS/GPU information and CPU/GPU RNG before/after states are recorded |
| Save/load | The successful interface suite in this conversation tested exact save/load equality, source identity, caller isolation, named loads and RNG restoration; this follow-up freshly reloaded and checked its saved non-dipole result |
| Selective storage | The non-dipole path retains two GPU working states and a sampled chunk buffer; it gathers retained samples per component/chunk and omits duplicate chunk boundaries |

[The original interface/storage report](cq-interface-storage.md) owns the
historical implementation and allocation measurements: 72,014,400 bytes of
dense default history versus 763,200 bytes of rolling state plus retained
samples. These are array-element measurements, excluding other allocations and
peak memory; they were not remeasured here. No speedup is claimed. Spin restart
files remain state snapshots, not complete solver/RNG checkpoints.

[The CQ-01/CQ-04 completion report](cq01-cq04-reference-review.md) records the
accepted quick/current reference contracts and this conversation's successful
87-invalid-configuration interface suite. Their existing acceptance is preserved.
No new baseline or sampling policy is introduced by this CQ-03 scope decision.

## Fresh verification and preservation

Loaded without a new integration:
[`interface-22b5ba1f-9c52-420a-98b2-5a93ff5a40e0/result.mat`](../benchmark/candidates/interface-22b5ba1f-9c52-420a-98b2-5a93ff5a40e0/result.mat),
SHA-256 `494549cd464345b4667d9fbf8446b0206ee9a3a1e26b33c926044f2b4e662749`.
This is a production schema-2 artifact from the earlier successful interface
suite, not an accepted numerical baseline.

The fresh MATLAB R2025b read check passed: `dipolemode=0`, shape `4 x 8 x 13`,
exact validated requested/effective inputs, exact site/initial arrays, exact
configured clocks and duplicate timestamp record, finite raw arrays, norm error
within `1e-8`, declared units/solver, source/Git/runtime/RNG fields and all
25 source-file digests. It did not write or regenerate that artifact.
The [retained log](../benchmark/candidates/cq03-20261203-preflight/result-contract.log)
ends with `CQ03_NON_DIPOLE_RESULT_CONTRACT_PASS`.

The check was launched with `matlab -wait -logfile
D:/Git_control/spin_dynamics/atomistic_v2/benchmark/candidates/cq03-20261203-preflight/result-contract.log
-batch` after changing to the ASTRO root. Its assertions loaded `astro_result`,
compared the configuration with `astro_validate_config`, checked the clock against
`(0:savetstep:totstep)*tstep`, checked raw shapes/initial states/norms, and verified
all `provenance.source` entries with `astro_sha256`. It also required the expected
runtime/RNG fields and successful recorded checkout/status probes. It inspected
stored Git evidence; it did not substitute a new Git probe for the recorded one.

A pre-edit fingerprint capture at
[`before.json`](../benchmark/candidates/cq03-20261203-preflight/before.json)
confirms all 25 simulation MATLAB files and all 31 accepted/reference files are
unchanged. The existing uncommitted CQ-01/CQ-04 software, tests and acceptance
files remain intact. No new code/test implementation or dependency was added;
no branch switch, commit or push occurred.

Before the user deferred dipole work, a tiny in-memory mode-1 diagnostic
reproduced `MATLAB:UndefinedFunction` for `hdipolex_`; its
[log](../benchmark/candidates/cq03-20261203-preflight/mode1-failure.log) is retained.
No implementation followed it, and no additional dipole simulation ran after
the deferral. It is failure evidence, not dipole validation.

## Model and consulted sources

The unchanged implementation is Class 3: a simplified two-species array with
fixed-length LLGS, `1=RE/Gd`, `0=TM/FeCo`. No structure, Hamiltonian, field,
RHS, solver, parameter, RNG, sampling or output-schema formula changed.
Material/crystal/DMI attribution remains `REFERENCE MISSING`; this scope update
makes no new material or physical-validity claim.

Read-only context consulted under `/mnt/d/Git_control/spintronic_methods/`:
`AGENTS.md`, `README.md`, `spintronic_methods.tex`, `symbols.tex`,
`sections/hamiltonian.tex` (`eq:atomistic-hamiltonian`,
`eq:atomistic-effective-field`) and `sections/llg_equation.tex`
(`eq:llg-gilbert`, `eq:ll-with-flt`). No methods file was edited or compiled.

The local paper catalog/index located the Evans 2014 atomistic-methods record
(DOI `10.1088/0953-8984/26/10/103202`) and the ASTRO-related PRB 106, 184419 record.
Their OneDrive-linked summaries/PDFs were not accessed; catalog metadata was not
used as equation evidence. The reviewed presentation notes
[EE237 Week 4 summary](/mnt/d/Git_control/presentation-knowledge/notes/ee237/week4-exchange-interaction-publish/summary.md)
and [Week 5 summary](/mnt/d/Git_control/presentation-knowledge/notes/ee237/week5-anisotropy-demag-zeeman-publish/summary.md)
were read in full, with the reviewed Week 4 extraction at slide 15 checked for
the dipole-field notation caveat during investigation. The user then deferred
all dipole work; no formula was implemented from those notes. No online source,
source PDF, C2DB record or knowledge-base edit was needed.

## Documentation outcome

README, durable agent scope, the idle plan and audit note now distinguish the
implemented non-dipole contract from deferred dipole development. The workspace
adoption matrix marks CQ-03 **Implemented for non-dipole outputs; dipole deferred**.
Historical reports retain their dated limitations. No CHANGELOG entry is added
for this documentation/evidence-only follow-up, following the local convention.
