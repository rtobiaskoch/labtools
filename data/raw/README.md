# Raw Data

This directory contains original, unmodified data files.

## Expected Files

Source for every instrument file is the QuantStudio 3 (Flycycler); the platemaps are written by the lab.
Checksums are for the files named in `modules/quantstudio/config/params_*.yaml`
(`shasum -a 256 <file>`). The other exports in the two isolate folders (Amplification Data, Multicomponent,
Raw Data, Replicate Group Result, Results) are kept for reference and are not read by the pipeline.

| File | Description | Source | Checksum (SHA256) |
|------|-------------|--------|-------------------|
| `ss-y2026-w26-p1_results.xls` | Surveillance plate, 2026 week 26, plate 1: classic results workbook (duplex WNV/SLEV, standard curves) | QuantStudio 3 (Flycycler) | `25e82bf2b56ee22e33479c5a22acafa8ec27dda09800f9a4664aa2c29455ebd0` |
| `platemap.csv` | 8x12 platemap for the surveillance plate (`params_surv-w26.yaml`) | Lab | `a071a58e62d4983b0b09d3b8a29ee6ac16386deaa96ae1463e9994569e78c586` |
| `wnv-s_iso_R1/wnv-s_iso_R1_Standard Curve Result_20261118_183714.xls` | WNV isolate time course R1: Design & Analysis "Standard Curve Result" (has Quantity and curve) | QuantStudio 3 (Flycycler) | `c8c07115a57cc94fa39d615ec0fab578bf61e453e114e78bc4307dbb89e104e4` |
| `wnv-s_iso_R1/iso_R1.csv` | 8x12 platemap for run R1 (`params_iso-r1.yaml`) | Lab | `21cb0bcbab13887c415c4fdbecc019f16914646360c0851b5d12209c03d838fc` |
| `wnv-iso_R2/wnv-iso_R2_Standard Curve Result_20261118_183654.xls` | WNV isolate time course R2: Design & Analysis "Standard Curve Result" (QuantStudio reports no curve) | QuantStudio 3 (Flycycler) | `73ec24bcf3bc57cfd2f5b0fa851dcc05e959f6a7eb7aae0f2f4db53b91d114b2` |
| `wnv-iso_R2/iso_r2_platemap.csv` | 8x12 platemap for run R2 (`params_iso-r2.yaml`) | Lab | `8604fafe351204f5a834c9846784550dae4cfcb689ca76427bb4b7cdc3c587b8` |

## Rules
- Files in this directory are NEVER modified after receipt
- Add new files and update this table
- Large files are gitignored; transfer between computers by copying the files and checking the checksums above (not via git)
