# IX-1 results ledger (Waleffe flow, floating point)

Evidence grade only. Predictions are in `PREDICTIONS_STAGEIX.md` (registered before any run). Failures and incidents are kept verbatim in `logs/SESSION_NOTES.md`.

> **Correction notice.** Commit `f7ae279` says "first 3D equilibrium of unforced Waleffe flow (Re = 600, 16×32×16)". That state is **unconfirmed and probably a discretisation artifact** (section 3). The commit message is left unchanged to preserve history; this ledger is authoritative.

## 1. Solvers and gates

| Solver | Gates | Status |
|---|---|---|
| Uniform Fourier³ (`waleffe.py`) | G1–G6 | ALL PASS (run 2; run 1 G4 harness bug, kept) |
| Graded wall-normal map (`mapped.py`) | M1–M8; M9 (spectral) added after a gap was found | M1–M5, M7, M8 PASS. M6 FAIL as registered (round-off plateau, criterion poorly specified; no code defect). M9: see section 4 |
| Streak block preconditioner (`precond.py`) | exactness on a 2D base: M⁻¹Jv = v to 6e−12 | 647 → 19 GMRES iterations (192 s → 3 s; build 24 s) |
| Symmetric block eigensolver | vs time-stepper Arnoldi | agree to 1e−4 |

## 2. Route to the coarse state (16×32×16, Re = 600)

Self-sustaining-process homotopy (rolls → streaks → wavy streaks), then a branch switch at ε = 4e−4. The early stalls were all restarted-GMRES stagnation (diagnosed and fixed). After the fix, arclength in ε crossed 0 smoothly, and Newton at ε = 0 converged to |R|/|u| = 8e−16.

## 3. Verdict on the coarse state: unconfirmed, probable artifact

- **Unresolved spectrum.** y-spectrum flat at ~4e−4 up to the dealiasing cutoff; z tail ~3e−4.
- **Refinement fails.** Uniform 16×48×16: linear solves converge to 1e−8, but Newton is damped to ⅛–1/16. Graded (a = 0.6, 16×48×16): same.
- **Wrong response to Re.** Under continuation 600 → 505 the y-tail stays frozen at 3.7e−4. A physical critical layer should broaden.
- **Where the unresolved content sits:** |y| < 0.3 around the critical layer (U = 0 at y₀ ∈ [−0.13, 0.13]), width ≈ Re^(−1/3).

## 4. Graded grid: spectral check

Laminar Waleffe flow is linearly stable for all Re in the physical symmetry class.

- On the graded grid at a = 0.6, **Ny = 32** the discretisation gives a spurious instability (+0.0225 ± 1.01i, confirmed by both eigensolvers).
- For **Ny ≥ 64** it is stable and converged (−0.00833).
- Uniform and a = 0.3 grids are stable at every Ny tested.

This is under-resolution of the coarsened near-wall region, not a structural flaw. Gate M9 now enforces the check before every search.

## 5. Current run

Graded SSP route at 16×64×24, a = 0.6, Re = 600, with the streak preconditioner and the symmetric block eigensolver (`logs/sspm_a1g2Re600_16x64x24_a06.out`).

## Predictions

| # | Outcome | Evidence |
|---|---|---|
| W1 | pending | |
| W2 | pending | |
| W3 | pending | |
| W4 | pending | |
