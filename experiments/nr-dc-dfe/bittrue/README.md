# NR DFE integer reference — 2026-11-29

## Reproduce

This is an additive standalone extension, not a modification or merge of PR #1. It includes exact upstream Python source blobs from commit `1995aea40f39bdca94e2ff0848aaa0d5cebd24e2`, MIT license preserved. The source review is [REVIEW.md](https://github.com/githubhy/RFImpairmentsModels.jl/blob/1995aea40f39bdca94e2ff0848aaa0d5cebd24e2/experiments/nr-dc-dfe/REVIEW.md). See `report.html` for detailed derivations, comparisons, limitations and interactive diagrams. No live repository write was performed.

Tested Python 3.13.5, numpy 2.3.5, scipy 1.17.0. From this directory:

```sh
python -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python make_rom.py
python -m unittest -v test_bittrue
python campaign.py          # 2700 batch + 270 online-equivalent + 108 loaded cases
python sensitivity.py       # 297 cases
python vectors.py           # 7 cycle-level vector suites, exact-rational crosscheck
python gain_study.py        # 8 gain profiles, 24 scaling profiles
python audit.py
python build_report.py
# Optional: pip install playwright && playwright install chromium
python test_report.py
```

`campaign.py --quick` is smoke testing only; it overwrites batch/tracking/loaded results and will fail full coverage audit. Re-run the full campaign to restore them. `SHA256SUMS` covers delivered files except itself and transient Python caches. Verify from this directory: `sha256sum -c SHA256SUMS`. Regeneration of logs with run time, elapsed time metadata and regenerated HTML need not be byte-identical. ROM generation and numeric replay use pinned versions. `upstream/stress.py` is a verbatim source copy for provenance (run directly from its directory if desired; the extension uses `sensitivity.py`).

## Files

- `bittrue.py`: integer-only streaming D-G-I-C-R reference, explicit widths, phase, banked gated tracker, scale controls, FIR phase and scheduled output; separate all-order integer batch-calibration/replay adapter. Floating coefficient/stimulus synthesis is explicitly offline.
- `oracle.py`: independent exact rational scoreboard for accepted samples, states, stage narrowing, FIR, reset/valid and output timing; shares only quantized ROM values, not arithmetic implementations.
- `campaign.py`, `sensitivity.py`: pinned source stimulus and float comparison. The fast causal replay is validated against the streaming model on two full packets.
- `vectors.py` / `vectors/`: packed two's-complement `$readmemh` inputs, expected outputs, coefficients, manifest and debug CSVs, one row per clock. `config.json` per case gives widths/field order, all fields MSB→LSB, high pad bits zero. Invalid expected payload is zero. Reset flushes pending output and all state; valid=0 freezes input-indexed state but does not freeze latency schedule. Input FCW is signed; phase accumulator unsigned wraps. IQ matrix coefficients row-major. NCO `nco_rom.mem` packs cosine then sine (18 bits each). FIR `fir193.mem` is 18-bit signed per tap. Decimation bypass is a wire with the configured R-stage shift, represented as a virtual exact unity multiplication in reference debug accumulator (not an 18-bit stored coefficient).
- `results/`: raw per-scenario measurements, separate gain/scaling evidence, regression/audit/browser logs.
- `report.html`: offline standalone, no remote dependencies. See filters and timing explorer.

## Contract and gates

Sample ingress is signed B=10/12/14. Stage fractional precision is B+3; stage width B+4+guard (guard 0–2). All narrowing is signed nearest-even rounding followed by saturating to the destination width. Configurable per-stage right shifts are actual attenuation, not a binary-point reinterpretation. No wrap except phase; input data out of range rejected. ADC RNE clips offline; DFE cannot undo clipping. Saturation counters count post-round component clamp events on datapath outputs (not coefficient or calibration-estimate clipping). Gain bank IDs 0–3; positive signed Q16 gain. Analog gain ID and digitized gain coefficient supplied by external control. Gain change triggers a programmable accepted-sample blanking interval; all FIR outputs whose footprint includes blanking marked suspect. Cold or stale bank needs quiet retraining; suspect is not a guarantee of valid calibration. No feedback from downstream.

One accepted sample per clock, no backpressure, output due at input clock +16 independent of bubbles; output every Mth accepted sample starting n=0. 193-tap causal FIR group delay 96 input samples = 24 output samples at M=4. Causal comparison removes group delay only for metric alignment, not in the hardware-facing vector stream. 100 MHz M=1 bypass. Timing is a proposed abstract interface, not synthesized logic or STA. If missing samples correspond to actual elapsed RF time rather than interface bubbles, the current hold-phase contract is inappropriate without phase advancement control. Reset synchronous and takes priority; no flush-tail samples unless explicitly supplied. All arithmetic within int64 bounds for supported formats except batch T estimator numerator uses Python arbitrary precision. The batch adapter is noncausal calibration/replay and is not a streaming RTL implementation; no guarantee of independent loaded EVM. Full 2700 fixed scenarios plus 900 unique unquantized upstream baselines are represented by batch rows; only the fixed rows are counted as arithmetic comparisons. No spec conformance or hardware acceptance is asserted.

Separate acceptance gates: Python numerical/clock-contract regression (executed); Julia runtime and cross-language tests (not executed); RTL implementation/equivalence and synthesis/STA/PPA (not executed); RF hardware measured residual DC, EVM/BLER/AGC and product limits (not executed). For RTL implementation, implement declared integer widths and pipeline, use these vectors and stage debug signals, then verify formal widths/rounding, random control stress, post-synthesis timing, CDC/AGC interface and physical budgets. No source-order flexibility or tone estimator hardware is claimed for the canonical stream; other orders are batch study only. The test budget is engineering comparison tolerance, not 3GPP EVM or hardware limits.
