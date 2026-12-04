# ASTRO development plan

No active implementation task.

Completed 2026-12-03: CQ-01/CQ-04 repair and separately approved reference
registration. Both default regression modes pass; benchmark output ownership is
exclusive; simulation sources and all prior baseline files are unchanged.
See the [completion report](docs/cq01-cq04-reference-review.md) for approvals,
model/source boundaries, accepted hashes, exact checks and retained limitations.

Earlier interface/storage work remains documented in
[its completion report](docs/cq-interface-storage.md). Material/crystal attribution,
unsupported solver modes and the pre-existing dipole-mode-1 failure remain
outside these completed tasks; no new implementation is authorized here.

Completed 2026-12-03: [CQ-03 non-dipole contract review](docs/cq03-nondipole-scope.md).
The existing `dipolemode=0` result/storage contract is adopted. Per the user's
explicit instruction, all dipole implementation (modes 1–3) is deferred to future
work; the legacy branches remain unchanged. No dipole implementation plan is
active or approved, and no code modification is needed for this scope update.
