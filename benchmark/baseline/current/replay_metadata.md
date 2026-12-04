# ASTRO Candidate Metadata

- Benchmark date/time: `2026-12-03 16:41:08 +0800`
- Git commit: `unavailable`
- Git branch: `unavailable`
- MATLAB version: `25.2.0.2998904 (R2025b)`
- GPU available: `1`
- GPU: `NVIDIA GeForce RTX 5070 Ti Laptop GPU`
- GPU compute capability: `12.0`
- GPU driver: `591.76`
- CUDA toolkit version reported by MATLAB: `12.2000`
- Operating system: `Microsoft Windows 11 家庭版 中文版`
- Benchmark mode: `current`
- Exact MATLAB expression: `benchmark_output_root='D:\Git_control\spin_dynamics\atomistic_v2\benchmark\candidates\cq-20261203-after-current'; benchmark_mode='current'; run('benchmark/run_baseline_benchmark.m')`
- Lattice size: `20 x 30` (W x L)
- Lattice constant: `0.4e-9 m`
- Time settings: `tstep=2e-16 s`, `gpusave=1e-12 s`, `gpurun_number=2`, `runtime=2e-12 s`, `savetstep=100`
- Composition: `compositionn=0.1` (10% RE/Gd)
- Fixed atom distribution: `D:\Git_control\spin_dynamics\atomistic_v2\benchmark\baseline\current\input\baseline_atomtype.mat`
- Enabled: exchange, anisotropy, DMI, SOT damping-like torque
- Disabled/zero: thermal, dipole, SOT field-like, both STT terms, fixed edges, external field
- Result file: `D:\Git_control\spin_dynamics\atomistic_v2\benchmark\candidates\cq-20261203-after-current\output\benchmark_result.mat`
- Figure directory: `D:\Git_control\spin_dynamics\atomistic_v2\benchmark\candidates\cq-20261203-after-current\figures`
- Benchmark actually ran: `1`
- Solver runtime: `49.103258 seconds`
- Warnings: none recorded
- Missing quantities: energy is not computed by current ASTRO output.

## Deviations From `main.m`

- The runner calls `astro_run` with explicit fixed inputs; `main` remains a default caller.
- The API preserves the random draw before fixed-site replacement and uses the same initializer.
- The API executes the shared integrator and unchanged field/torque mathematics.
- It saves an explicit benchmark MAT-file instead of the root-level `final.mat`; no `final.mat` is required or overwritten.
- Quick mode changes only lattice size from `20 x 30` to `3 x 5`; all listed physics and time settings remain unchanged.

## Interpretation

This is a regression candidate for current code behavior. It is not a proof or full validation of the physics.
