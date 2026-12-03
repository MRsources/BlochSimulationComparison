# MR-zero

`001_MR-zero`

- Group: zMRI Lab (Prof. Zaiss)
- Version: 1.2.0
- Project page: https://github.com/MRsources/MRzero-Core
- Hardware: Intel Core i7-12700K

## Paper

https://doi.org/10.48550/arXiv.2002.04265

## Runtime

Relative to MR-zero is `runtime_s / mrzero_runtime_s`.

| Case | Sequence | Runtime (s) | MR-zero (s) | Relative to MR-zero |
|---|---|---:|---:|---:|
| 0 | FID | 3.3 | 3.3 | 1 |
| 1 | RF-spoiled GRE | 9.4 | 9.4 | 1 |
| 2 | TSE, 4 shots × 16 echoes | 2.8 | 2.8 | 1 |
| 3 | EPI, T2' = inf | 1.1 | 1.1 | 1 |
| 4 | EPI, published T2' | 1.2 | 1.2 | 1 |
