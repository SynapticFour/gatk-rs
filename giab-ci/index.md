# GIAB genome-wide equivalence dashboard

- **Run dir:** `/home/runner/work/gatk-rs/gatk-rs/parity/giab/runs/ci`
- **Generated (UTC):** 2026-12-30T15:39:09Z
- **Scope:** HOLDOUT: chr1:150-170 Mb, chr17:40-60 Mb and chr22:16 Mb-end, never used for parity tuning.

## Samples

| Sample | Mode | Gate | Max\|ΔF1\| | Java wall | Java RSS | Rust wall | Rust RSS |
|--------|------|:----:|----------:|----------:|---------:|----------:|---------:|
| HG001 | holdout | PASS | 0.0000 | — | — | — | — |

## Notes

- Primary equivalence metric is **Rust−Java F1 delta** via `gatk-rs-equiv` (hap.py / RTG), not absolute F1.
- Wall / RSS from `/usr/bin/time -v` (Linux) or `/usr/bin/time -l` (macOS).
- “Genome-wide” follows `GIAB_MODE` — see `SCOPE.txt` in the run directory.

