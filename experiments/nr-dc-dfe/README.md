# 5G NR residual-DC / combined impairment and DFE experiment

Synthetic experiment extending the November 27, 2026 DC/FFT/PSD report. No hardware capture, BLER certification, acquisition algorithm or PPA results. The reviewed work is prepared for a dedicated branch; see REVIEW.md for the exact base commit and qualifications. The model is a single-chain, NR-like 30-kHz-SCS 16-QAM OFDM stimulus, not a full 38.211 PDSCH/DMRS waveform. Source conventions are mirrored in Python; Julia was unavailable in the execution environment, so the Julia tests and upstream compatibility probes are supplied but not executed. See `report.html` for full derivations and interactive results.

## Reproduce

For byte-identical reproduction use Python 3.13.5 (actual versions in results/metadata.json):

```sh
python -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v test_simulate test_fixed_dc
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python simulate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python stress.py
python verify_campaign.py
python tracking_experiment.py
python julia/generate_vectors.py
python build_report.py
# Optional browser qualification: install Playwright and Chromium first.
python test_report.py
```

`simulate.py --quick --out /tmp/dc-quick` uses one seed and three CFO values for smoke testing. The main sweep has 3,600 rows (2,160 for 20 MHz and 1,440 for 100 MHz), 108 loaded-estimator cases, and 297 supplemental sensitivity rows. Each main row has a paired zero-offset run, with same waveform/noise/PN and same quantizer. `campaign.csv` is raw per-seed data. `tone_power` = projected quiet mean square (normalized FS amplitude=1). `tone_dbfs` = 10log10(tone_power); `paired_quiet_dbfs` includes coherent and incoherent differences. Values clipped below 1e-30 power for logs; −300 dBFS is a numerical floor, not physical performance. Main report aggregates tone power linearly and EVM via RMS across three seeds. Per-tone traces are single-seed diagnostic views. 100 MHz uses unity decimation, so four duplicated orders are excluded.

## Julia extension

`julia/DCOffset.jl` is a dependency-free include file. `julia/integration.patch` adds include/export lines, without altering existing models. From the audited checkout:

```sh
cp /path/to/nr-dc-dfe/julia/DCOffset.jl src/
patch -p1 < /path/to/nr-dc-dfe/julia/integration.patch
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia /path/to/nr-dc-dfe/julia/test_dc.jl
julia --project=. /path/to/nr-dc-dfe/julia/test_upstream.jl
julia --project=. -e 'using RFImpairmentsModels; @assert addDCOffset(ComplexF32[1],initDCOffset(0.25,-0.5)) == ComplexF32[1.25-0.5im]'
```

Alternatively use `include("julia/DCOffset.jl")` in an isolated module. `initDCOffset(i,q)` or `initDCOffset(d)` uses units of the signal (normalized samples, volts, or codes); addition alone does not clip, quantize or estimate DC. Allocating, preallocated and exact in-place forms provided. Float32/64 complex sample types preserved; floating real input allocates complex output. Distinct overlapping views rejected. The upstream bug probes deliberately assert the observed behavior, not the corrected behavior. Run legacy probes only on the audited base snapshot. The integrated branch fixes the two PA defects; run `Pkg.test()` from the repository root for post-fix checks. Julia runtime unavailable locally; integrated package tests and deterministic Python oracle vectors are prepared for CI.

## Evidence and provenance

Source files were read independently from public raw GitHub and GitHub connector returned these **Git blob SHA-1s**, not a repository commit ID. Use `git hash-object src/<name>` to check the snapshot before running the probes; if not equal, do not assume this audit applies.

| File | Git blob SHA-1 |
|---|---|
| RFImpairmentsModels.jl | dbed6e009ae69d25f8026a0c4a50d62ae607387c |
| CarrierFrequencyOffset.jl | 5ae82e7fa01d135b3dcd37500a22e01042fc6c48 |
| IQMismatch.jl | 3cb20637df4420bc126f5f60aad66a83dc035f6b |
| PhaseNoise.jl | b720309e7bb3d6f13f210da22d0c149c00b6d891 |
| NonLinearPA.jl | 41fc61faeeef24d997f6ce7dc027d5cd4078fc6d |

Package source: https://github.com/githubhy/RFImpairmentsModels.jl/tree/main/src (v0.3.0, audited Nov 29 2026). Pinning uses blob SHA rather than mutable `main`; the exact whole-tree base revision is `7bf0b66f073897837640d530ff79f969233d3031`. Python reimplementation uses same deterministic equations, not Julia PRNG trajectories. Rapp empirical-power branch selected, no implicit corrections to upstream linear PA or theoretical power bug.

NR bandwidth: [TS 38.101-1 V16.21.0, §5.3.2, Table 5.3.2-1](https://www.etsi.org/deliver/etsi_ts/138100_138199/13810101/16.21.00_60/ts_13810101v162100p.pdf). NR-like FFT/CP numerology consistent with 30 kHz SCS, first long CP, six short CPs, seven symbols only; no claim of complete standard conformance.

## Reviewed additions

See [REVIEW.md](REVIEW.md), `fixed_dc.py`, `tracking_experiment.py`, `test_fixed_dc.py`, and `julia/test_package.jl`. All original per-seed rows are preserved. The report adds causal integer tracking and explicit distinction from full DFE RTL.
