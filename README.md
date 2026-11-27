# rigorous-ecs

[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24525480.svg)](https://doi.org/10.5281/zenodo.24525480)
[![Paper DOI](https://img.shields.io/badge/paper-10.5281%2Fzenodo.24333832-blue)](https://doi.org/10.5281/zenodo.24333832)
[![Code: MIT](https://img.shields.io/badge/code-MIT-green)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data%20%26%20docs-CC%20BY%204.0-lightgrey)](https://creativecommons.org/licenses/by/4.0/)

Code and results for the paper *Computer-assisted proofs of nontrivial steady states of Waleffe flow at Re = 250 and Re = 224* (P. Salmond, 2026).

## Results

All in Waleffe flow in the periodic box 4π × 2 × π. Proof method: Newton–Kantorovich bounds in interval arithmetic (Arb).

| Result | Runs | Details |
|---|---|---|
| A steady state that is not the laminar flow exists at **Re = 250** | two (2026-11-16, 2026-11-17) | [`docs/RESULTS_IX2_targetA.md`](docs/RESULTS_IX2_targetA.md) |
| The same at **Re = 224**, so the laminar flow is not globally attracting there: **Re_G ≤ 224** | one (2026-11-25) | [`docs/RESULTS_A2_targetRe224.md`](docs/RESULTS_A2_targetRe224.md) |
| The Re = 224 state is unstable: its linearisation has a real positive eigenvalue | same run | [`docs/INSTABILITY_PLAN.md`](docs/INSTABILITY_PLAN.md) |
| Energy-stability threshold of the box: **Re_E ∈ [7.6944399878, 7.6944399879]** | one | [`docs/ENERGY_STABILITY_A1.md`](docs/ENERGY_STABILITY_A1.md) |

Together: **7.6944 ≤ Re_G ≤ 224**.

**Status:** computer-verified. No human mathematician has checked the analytic estimates yet, and there is no independent implementation, so these are not yet theorems. Nothing is proved about the number of unstable directions.

## Reproduce

Quick check of the solver (any machine, minutes):

```bash
pip install -r requirements.txt
python scripts/run_gates.py      # solver gates G1–G5, logs to logs/
```

Full proof runs (fresh Ubuntu 24.04 VM, about 100 GB RAM, 8–14 h each):

```bash
bash run.sh                                                 # Re = 250
CAP_TARGET=targetRe224 CAP_BANDS="48,35,24" bash run.sh     # Re = 224
bash run.sh status                                          # follow a run
```

`run.sh` installs the exact wheels the proofs ran on from `vendor/wheels/` (checksums in `SHA256SUMS`). We used Scaleway 128 GB instances: 32 vCPU (MEMORY3-X32C-128G) for the first Re = 250 run, 16 vCPU for the others. The logs report these as "132 GB" because MemTotal is read in KiB and divided by 10⁶.

## Layout

| Path | Contents |
|---|---|
| `src/ecs/` | Solvers: spectral Navier–Stokes, Newton–Krylov, continuation |
| `cap/` | Rigorous verifier: ball arithmetic, bounds, drivers |
| `energy/` | Rigorous energy-stability threshold |
| `scripts/` | Drivers that reproduce every number in the ledgers |
| `results/` | Result files, including each proof run's certificates (`*_run_<date>/`) |
| `logs/` | Verbatim run logs, failures kept |
| `docs/` | Proof plans, audit, prior-art ledger, registered predictions, results |
| `paper/` | LaTeX sources and PDFs of the paper versions |
| `tests/` | Gate and audit tests with registered pass criteria |
| `vendor/wheels/` | Pinned Python wheels for offline install |

## Citation

Please cite the paper, and the code if you use it:

- Paper, version 3: [doi:10.5281/zenodo.24582046](https://doi.org/10.5281/zenodo.24582046) (all versions: [doi:10.5281/zenodo.24333832](https://doi.org/10.5281/zenodo.24333832))
- Code: [doi:10.5281/zenodo.24525480](https://doi.org/10.5281/zenodo.24525480) (all versions; each release has its own DOI)

GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

## Licences

| What | Licence |
|---|---|
| Code (everything except the folders below) | [MIT](LICENSE) |
| `results/`, `logs/`, `docs/`, `paper/` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `vendor/wheels/` | Unmodified third-party packages under their own licences, included in each wheel: numpy, scipy, mpmath, threadpoolctl (BSD-3-Clause); python-flint (MIT, with bundled FLINT and GMP under LGPL-3.0-or-later) |
