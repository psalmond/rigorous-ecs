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

## 5. Resolved-grid route, α = 0.5, γ = 2, Re = 600 (32×64×24, a = 0.6)

M9 PASS: the laminar leading eigenvalue is −0.007083 = −(α² + γ²)/Re, the viscous mode.

2D streak branch (x-independent, forced by rolls of amplitude ε), leading eigenvalues of the α-harmonic in the symmetric sector:

| ε | complex pair | next real eigenvalues |
|---|---|---|
| 0.0022 | +0.0634 ± 0.455i | −0.00708 (×2), −0.01120 |
| 0.0026 | +0.0677 ± 0.400i | −0.00708 (×2), −0.01120 |
| 0.0030 | +0.0698 ± 0.352i | −0.00708 (×2), −0.01120 |
| 0.0034 | +0.0702 ± 0.309i | −0.00708 (×2), −0.01120, **−0.01133** |
| 0.0038 | +0.0694 ± 0.272i | **+0.00722**, −0.00708 (×2) |

The −0.00708 and −0.01120 entries are ε-independent viscous modes, −(α²+γ²)/Re and −(α²+γ²+π²/4)/Re. The critical eigenvalue at ε = 0.0034 is −0.01133, the 6th in the sector. The run logs printed only five eigenvalues; it was confirmed on recomputation (2026-10-21, after the wavenumber fix below). It goes −0.01133 → +0.00013 (ε_c) → +0.00722.

**Steady bifurcation:** located by secant on the critical eigenvalue at ε_c = 0.0036220, where λ = +1.4e−4. The critical mode has zero x-mean. The half-period shift maps φ → −φ, so the bifurcation is a Z2 pitchfork.

**Keller switching onto the 3D branch.** The first attempt stalled: the streak preconditioner is exact at the 2D base, so it is singular along φ there. Bordering alone fails because the Schur complement vanishes by kx block structure. The fix is a rank-one Sherman–Morrison deflation; details are in `logs/SESSION_NOTES.md`, session 25b. Reruns r2 and r3 are in `logs/`, diagnoses in SESSION_NOTES.

**Bug found and fixed (2026-10-21): wavenumber truncation.** `(fftfreq(N)*N).astype(int)` truncates ±6.999… to ±6 when N = 24 or 48, so the kz = ±7 modes were mislabelled. This made the preconditioner's kz → −kz permutation wrong, and with it every kx ≠ 0 block: |M⁻¹Jv − v| was O(1), and 81 at m = 1. After the fix every harmonic is exact to ≤ 2.4e−11. Newton residuals, converged states and the block eigenvalues are unaffected: the solver core uses float wavenumbers, and the eigenvalues were recomputed and found identical. Affected: GMRES iteration counts (the earlier slowness), the eigenvector fields (φ), grid transplant (`from_uniform`), and printed spectra.

## Predictions

| # | Outcome | Evidence |
|---|---|---|
| W1 | pending | |
| W2 | pending | |
| W3 | pending | |
| W4 | pending | |
