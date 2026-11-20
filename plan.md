# CQ interface and retained storage: completed

Revision 1 was approved on 2026-11-20 and implemented on the existing dirty task
branch. `astro_run` supplies validated nominal/effective inputs, schema-2 source/
RNG provenance and protected fresh publication. Main and benchmarks share the
API. Exercised paths retain rolling GPU state and sampled chunk buffers.

[The completion report](docs/cq-interface-storage.md) preserves the adopted model,
source locators, decisions, exact commands/results, compatibility and limitations.
All resolved defaults and seven executable old captures match exactly; the
accepted current trajectory, clocks and inputs also match exactly. Interface,
minimum-chunk/dense sampling, field/torque, comparator and smoke checks pass.
No equations, defaults or accepted artifacts changed; no commits or pushes.

## Separate unresolved work

- Quick has no accepted trajectory. Acceptance requires separate authorization;
  candidate smoke/repeat checks cannot establish it.
- Dipole mode 1 keeps its pre-existing missing-field failure and legacy dense
  storage because no executable old capture was available. Other thermal,
  dipole and fixed-edge checks establish execution equivalence, not physical
  or stochastic-ensemble validity.
- Exact material/crystal/shell/DMI attribution remains REFERENCE MISSING.
  Unsupported Heun/PC4, broader physics validation and post-processing portability
  remain separate work. Historical accepted metadata omissions remain historical.
