# November 30 requalification and repository handoff

## Scope and provenance

The 94 files in the parent `bittrue/` directory outside this qualification directory are the unmodified November 29 delivered reference (including `SHA256SUMS` itself). The historical README and HTML statement that no repository write had occurred applies to that original delivery, not to this additive persistence. The parent experiment remains untouched at its reviewed contents. Base PR #1 head before this extension: `1995aea40f39bdca94e2ff0848aaa0d5cebd24e2`; base Git tree `2310c453d52b77b22d53ce07adf9a4596481157b`. MIT license preserved. Original archive SHA-256: `3ada6f994e7973e2964e7e86520d79446006c97f3fef0805b5b7d42f5d55e174`.

See [original interactive report](../report.html) and [qualification supplement](qualification.html). The supplement records actual November 30 requalification evidence and exact arithmetic optimization candidates. It is not an HDL implementation or product sign-off.

## Executed evidence

| Gate | Result | Evidence |
|---|---|---|
| Original delivered files | 93 SHA-256 checks pass (manifest does not hash itself); 94 local files including manifest | `original_manifest_check.log`; parent `SHA256SUMS` |
| Python | 16/16 original tests pass again, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 | `retest.log` |
| Numerical campaign | 2700 + 270 + 108 + 297 = 3375 scenario comparisons pass; 4367 vector cycles, 2208 valid outputs; 8 + 24 gain/scaling profiles | `retest_audit.log`, parent raw results |
| Fresh clean replay | Re-ran ROM generation, all numerical campaigns, vectors, gain/scaling, audit, report build, and Chromium desktop/mobile interactions in scratch copy. 62 compared CSV, ROM, vector JSON and HTML assets byte-identical; exit 0 | `replay.log`, `replay.exit`, `replay.sh` |
| Additional randomized control stress | 36 configurations, 23616 clocks, 20844 accepted samples, 12420 outputs, 5277 gain changes, 108 resets, 2088 interspersed valid bubbles, 42 saturation events; output and debug trace exact against independent oracle | `test_randomized.py`, `randomized.log` |
| NCO quarter-wave storage | All 65536 addresses exactly equal full ROM; one 16385×18 ROM, 87.499% less logical storage than full 65536×36 | `test_architecture.py`, `nco_quarter.mem`, `architecture.log` |
| Symmetric FIR folding | 1160 directed + 1400 random component accumulators equal; 97 products instead of 193 per component per output | `test_architecture.py`, `architecture.log` |

The randomized test covers all supported widths, guard counts, both decimation ratios and bank policies, all four bank IDs, varied shifts, gain rails, signed FCW endpoints, reset and valid bubbles. `bubbles` counts interspersed non-reset invalid clocks, excluding the 16 final drain clocks per configuration. It is deterministic, finite, and not exhaustive over all controls or states. Quarter-wave optimization is bit-exact after the original RNE phase address selection; cosine uses a quarter-cycle address offset. Two coefficient reads per accepted sample are required, so physical ROM may need two ports or duplicate copies. Pre-adds in the symmetric FIR require W+1 signed bits, products W+19 and 97-term conservative accumulator W+26; no early rounding or clipping. Final rounding and saturation remain unchanged. Logical operation count does not imply achievable area, frequency or power.

## Reproduce supplemental tests

From `experiments/nr-dc-dfe/bittrue/`, install parent requirements and optional Playwright Chromium as described in the parent README. Use:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
python -m unittest -v test_bittrue
python audit.py
python qualification_20261130/test_randomized.py
python qualification_20261130/test_architecture.py
bash qualification_20261130/replay.sh
(cd qualification_20261130 && sha256sum -c SHA256SUMS)
```

`replay.sh` compares only deterministic numeric/ROM/vector/HTML artifacts; timing logs, screenshots, and run metadata with elapsed times are excluded. Original HTML replay was byte-identical on this execution. `test_architecture.py` writes the deterministic quarter-wave ROM. All original assets are intentionally preserved, not overwritten by replay.

## Open acceptance gates and handoff

| Gate | Status | Acceptance criteria / owner |
|---|---|---|
| Julia package runtime | OPEN | Julia not installed locally. At base commit GitHub Actions workflow-run and check-run reads returned no runs/checks. Existing `.github/workflows/Test.yml` triggers on push / pull_request; require successful integrated `Pkg.test()` with cross-language fixtures, separately assess supported Julia versions/OS. Do not equate source review with a run. |
| RTL implementation / equivalence | OPEN | No Icarus, Verilator, Yosys or commercial RTL tools available. Implement D-G-I-C-R fixed widths, reset, data/control timing and metadata; compare all memory vectors and intermediate traces, add randomized HDL testbench and formal overflow/rounding assertions; confirm one accepted sample/clock. The 16-cycle schedule is abstract, not measured. |
| PPA / synthesis / STA | OPEN | Synthesize baseline and candidate ROM/FIR variants using target technology, memory and timing constraints. Confirm sustained throughput, clock timing, critical paths, CDC, resource and power budgets. Include extra guard bits and scaling policy. |
| Hardware and system | OPEN | Calibrated captures at 20/100 MHz, ±48 ppm, actual AGC transitions and temperature; measure residual DC/PSD/EVM, verify clipping and bank aging/retraining, gain and CFO estimation, real NR DMRS/PDSCH BLER and conformance as separate scope. |

No merge, hardware measurement, standards conformance, or production acceptance is authorized by this requalification. No untested HDL is presented as complete. All model changes and architecture candidates remain Python-side. Record actual CI/RTL/synthesis/hardware outcomes before changing these gates. The existing draft PR is the handoff and preserves the original package baseline.
