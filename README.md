# rigorous-ecs

[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24525480.svg)](https://doi.org/10.5281/zenodo.24525480)
[![Paper DOI](https://img.shields.io/badge/paper-10.5281%2Fzenodo.24333832-blue)](https://doi.org/10.5281/zenodo.24333832)
[![Code: MIT](https://img.shields.io/badge/code-MIT-green)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data%20%26%20docs-CC%20BY%204.0-lightgrey)](https://creativecommons.org/licenses/by/4.0/)

Code and results for the paper *A computer-assisted proof of a nontrivial steady state of Waleffe flow at Re = 250* (P. Salmond, 2026).

## Result

Waleffe flow at **Re = 250** in the periodic box 4π × 2 × π has a steady solution that is not the laminar flow. So the laminar flow is not globally attracting: **Re_G ≤ 250** for this flow and box. Proof method: Newton–Kantorovich bounds in interval arithmetic (Arb).

Two independent runs closed the proof (2026-11-16 and 2026-11-17, different trial spaces and machines). Numbers and details: [`docs/RESULTS_IX2_targetA.md`](docs/RESULTS_IX2_targetA.md).

**Status:** computer-verified. The analytic estimates have not yet been checked by a human mathematician, so this is not yet a theorem.

## Reproduce

Quick check of the solver (any machine, minutes):

```bash
pip install -r requirements.txt
python scripts/run_gates.py      # solver gates G1–G5, logs to logs/
```

Full proof run (fresh Ubuntu 24.04 VM, about 100 GB RAM, 8–14 h). We used Scaleway 128 GB instances: 32 vCPU (MEMORY3-X32C-128G) for the first run, 16 vCPU for the second, which was enough. The logs report these as "132 GB" because MemTotal is read in KiB and divided by 10⁶.

```bash
bash run.sh          # set up, self-test, then run the proof; `bash run.sh status` to follow
```

`run.sh` installs the exact wheels the proof ran on from `vendor/wheels/` (checksums in `SHA256SUMS`).

## Layout

| Path | Contents |
|---|---|
| `src/ecs/` | Solvers: spectral Navier–Stokes, Newton–Krylov, continuation |
| `cap/` | Rigorous verifier: ball arithmetic, bounds, drivers |
| `scripts/` | Drivers that reproduce every number in the ledgers |
| `results/` | Result files, including both proof runs' certificates |
| `logs/` | Verbatim run logs, failures kept |
| `docs/` | Proof plan, prior-art ledger, registered predictions, results |
| `tests/` | Gate tests with registered pass criteria |
| `vendor/wheels/` | Pinned Python wheels for offline install |

## Citation

Please cite the paper, and the code if you use it:

- Paper: [doi:10.5281/zenodo.24333832](https://doi.org/10.5281/zenodo.24333832)
- Code, this version (v0.6.4): [doi:10.5281/zenodo.24525481](https://doi.org/10.5281/zenodo.24525481)

GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

## Licences

| What | Licence |
|---|---|
| Code (everything except the folders below) | [MIT](LICENSE) |
| `results/`, `logs/`, `docs/` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `vendor/wheels/` | Unmodified third-party packages under their own licences, included in each wheel: numpy, scipy, mpmath, threadpoolctl (BSD-3-Clause); python-flint (MIT, with bundled FLINT and GMP under LGPL-3.0-or-later) |
