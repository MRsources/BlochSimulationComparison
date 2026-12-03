# Sequences

Five Pulseq 1.5.0 files, with no extensions beyond LABEL. Cases 3 and 4 share `case3_epi.seq`. Every participant simulates these files unchanged. The scripts that wrote them are in [sequence_generators/](sequence_generators/), named for the sequence rather than for a case.


| Case | File              | Sequence                            | Phantom            | Samples | What it probes                                         |
| ---- | ----------------- | ----------------------------------- | ------------------ | ------- | ------------------------------------------------------ |
| 0    | `case0_fid.seq`   | FID, CPMG echo at 80 ms             | 5 mm slab          | 5549    | Sign, conjugation, scale, and the refocused decay      |
| 1    | `case1_gre.seq`   | GRE / FLASH, two echoes             | `T2' = inf`        | 8192    | Steady state, spoiling, gradient handling              |
| 2    | `case2_tse.seq`   | TSE, 4 shots × 16 echoes            | `T2' = inf`        | 4096    | Refocusing, stimulated echoes, coherence pathways      |
| 3    | `case3_epi.seq`   | EPI, single shot, 43.5 ms train     | `T2' = inf`        | 4096    | Gradient raster and timing, off-resonance accumulation |
| 4    | `case3_epi.seq`   | EPI (identical `.seq` to case 3)    | `T2'` as published | 4096    | Intra-voxel dephasing / T2* modelling                  |
| 5    | `epi_fatsat.seq`  | EPI, CHESS fat-sat then the shot    | `T2' = inf`        | 4096    | Fat suppression at −440 Hz, then the EPI train         |




Which phantom each sequence is paired with is in the [Cases](../README.md#cases) section of the repository README. Cases 3 and 4 run `case3_epi.seq`. The only variable between them is the phantom's `T2'`. Case 5 runs `epi_fatsat.seq` on the phantom with T2 and no T2': `write_epi_fatsat` puts an 8 ms, 110° CHESS pulse at −440 Hz and a spoiler in front of the EPI shot. The ADC is still 4096 samples. The phantom files are described in [../phantoms/brainweb/README.md](../phantoms/brainweb/README.md).

Published scanner constants. Gamma is the shielded-proton NIST value to four digits, the same number as the BIfTI phantom `system.gyro`.

- B0 = 3.0 T, gamma = 42.5764 MHz/T, Larmor = 127.7292 MHz
- FOV 256 mm, matrix 64 × 64, slice thickness 5 mm
- max gradient 28 mT/m, max slew 130 T/m/s
- RF dead time 100 µs, RF ringdown 100 µs, ADC dead time 10 µs

`B0` is also written into each `.seq` file's `[DEFINITIONS]` block. Do not infer a different gamma.