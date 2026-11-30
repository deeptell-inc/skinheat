# skinheat v0.2.0 — code and data for "Exact exponential heat rectification from the Liouvillian skin effect"

H. Wakaura and T. Tanimae (QIRI, Tokyo). Companion deposit for the article. Concept DOI 10.5281/zenodo.23801926 (resolves to the latest version).

## Changes since v0.1.0
- New matrix-product-state series for the interacting chain: kappa = 0.05, L = 12, 16, 20, V = 0 and 2, bond dimensions 128, 192 and 256, all runs propagated to t = 100 without a stopping criterion, plus a time-step check (`results/beyond_nn_runs/*_t100.json`, 63 runs).
- `scripts/analyze_t100.py` (estimator fixed before the runs finished) and `scripts/analyze_t100_posthoc.py` (diagnostics by response, written afterwards); their output is `results/beyond_nn.json["slope_t100", "t100_posthoc"]`.
- Fig. 3 is generated from this series only. The statement that accompanied v0.1.0, that the interaction does not renormalise the skin length, is not supported by it and is withdrawn: at V = 2 the forward response is 28-36% lower, the reverse response is unchanged within the calibration error, and over L = 12-20 the logarithmic ratio grows with a slope 14-21% below the free value.
- Fig. 4(a) shows the exact entropy relation. `scripts/check_manuscript_numbers.py` recomputes every number quoted in the article (it needs the manuscript source, which is not part of the deposit).
- The earlier runs of lower precision (other entries of `results/beyond_nn.json` and the remaining run files) are kept for the record; the article does not use them.

## Contents of `skinheat-v0.2.0.tar.gz`
| Path | What it is |
|---|---|
| `skinheat/` | Python package: quadratic-Lindbladian (Gaussian) solver (`model.py`, `ness.py`), non-Hermitian Landauer transmissions (`transmission.py`), skin-effect diagnostics (`skin.py`), superfermion matrix-product-state Lindblad solver on TeNPy (`lindblad_mps.py`) |
| `scripts/` | Drivers that produced every result file: `run_deltaT_rectification.py` (Fig. 1), `run_beyond_nn.py` (Fig. 2), `run_beyond_nn_tebd.py` (MPS runs), `analyze_t100.py` and `analyze_t100_posthoc.py` (Fig. 3), `run_thermal_bulk.py` (Fig. 4a,b), `run_disorder.py` (Fig. 4c,d), `check_manuscript_numbers.py` |
| `tests/` | pytest suite (exact law, brute-force Fock-space check, Lyapunov vs Landauer, MPS vs exact, thermal bath, disorder) |
| `results/*.json` | Data underlying every figure |
| `results/beyond_nn_runs/*.json` | Time series of every MPS run (file name encodes L, V, configuration, kappa, chi, dt) and the launch scripts |
| `paper/make_figures.py`, `paper/figures/` | Regenerates Figs. 1-4 from `results/*.json` alone; the figures of the article |

## Reproduce
```
pip install -e .            # numpy, scipy, matplotlib; MPS runs additionally need physics-tenpy
python -m pytest tests -q -m "not slow"
python paper/make_figures.py
python scripts/analyze_t100.py && python scripts/analyze_t100_posthoc.py
```
Exact (Gaussian) results regenerate in minutes. One MPS run of the t = 100 series takes from several hours to more than a day (`results/beyond_nn_runs/launch_t100.sh`).

## License
Code: MIT (`LICENSE`). Data and figures: CC BY 4.0.
