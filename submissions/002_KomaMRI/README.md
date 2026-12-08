# KomaMRI

`002_KomaMRI`

- Group: zMRI Lab (Prof. Zaiss)
- Version: 0.15.0
- Solver: CPU Bloch, 12 threads
- Project page: https://github.com/JuliaHealth/KomaMRI.jl
- Hardware: Intel Core i7-12700

## Paper

https://doi.org/10.1002/mrm.29635

## Runtime

Relative to MR-zero is `runtime_s / mrzero_runtime_s`.

| Case | Sequence | Runtime (s) | MR-zero (s) | Relative to MR-zero |
|---|---|---:|---:|---:|
| 0 | FID | 18.618 | 1.4 | 13.2986 |
| 1 | RF-spoiled GRE | 74.616 | 4 | 18.654 |
| 2 | TSE, 4 shots × 16 echoes | 66.134 | 0.9 | 73.4822 |
| 3 | EPI, T2' = inf | 18.157 | 1.1 | 16.5064 |
| 4 | EPI, published T2' |  | 1.1 |  |

## Setup notes

100 spins per voxel on challenge-brain-5mm, density cutoff 1e-6. T2 only; T2' is not simulated, so case 4 is not a separate run.
