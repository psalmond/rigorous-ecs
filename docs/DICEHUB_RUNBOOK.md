> **SUPERSEDED (2026-11-14) by `CLOUD_RUNBOOK.md`.** Kept for the record. The sizing and the job list below predate the target-A feasibility note and the second-generation verifier.

# Rented-machine (dicehub) runbook

## Recommended machine

| | minimum | recommended | why |
|---|---|---|---|
| CPU cores | 16 | **32–64** | multithreaded BLAS / FLINT for ~10⁴ dense rigorous products; parallel eigensolves |
| RAM | 64 GB | **128 GB** | Re = 600 blocks (~10⁴) with several dense copies; finer grids (32×96×48 preconditioner ≈ 6–12 GB); later rungs |
| Disk | 50 GB | 100 GB | states, matrices, logs |
| OS | Ubuntu 22.04 / 24.04 (x86-64) | | |
| GPU | not needed | | |

A 64 GB machine is enough for target A (Re* ≈ 250, block ≈ 5×10³) and for the Re = 600 floating-point work. Take 128 GB if the session should also cover target B in Arb and the first unstable-manifold experiments.

## Setup (once)

```bash
# 1. unpack the research bundle (or git clone the repo once it is on GitHub)
unzip rigorous-ecs_v0.4.0_2026-10-22.zip && cd rigorous-ecs
# 2. environment + smoke tests
bash scripts/dicehub_setup.sh
```

`dicehub_setup.sh` does four things:
1. Creates a virtualenv with the pinned packages.
2. Checks that BLAS is multithreaded.
3. Runs the solver gates (G1–G6 uniform, M1–M9 graded) as smoke tests.
4. Prints the core count and RAM.

Expected: ALL PASS, except M6, which is a known registered fail (criterion badly written, no code defect).

## Jobs, in order (each is a single command; logs go to `logs/`)

1. **WP1:** uniform-Fourier states.
   - Re-continue EQ1 to Re* (e.g. 250) with `scripts/continue_Re_mapped.py`.
   - Remap to a = 0 and Newton-polish with `scripts/polish_eq.py`, using the a = 0 grid.
2. **Feasibility** at the chosen states: `scripts/cap_feasibility.py` (minutes).
3. **WP2–WP4 rigorous bounds:** scripts to be written in the next session (`scripts/cap_*.py`). They will print a single PASS/FAIL line per bound, plus the final radius.

Use `scripts/launch.sh LOG cmd…` to start jobs and `scripts/stop.sh PID` to stop them. Never use `pkill`.

## Thread settings

```bash
export OMP_NUM_THREADS=$(nproc) OPENBLAS_NUM_THREADS=$(nproc) MKL_NUM_THREADS=$(nproc)
export FLINT_NUM_THREADS=$(nproc)
```
Run **one** heavy job at a time. Two multithreaded jobs on the same cores slow each other down badly (seen in the sandbox: 40×).
