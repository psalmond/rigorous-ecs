> **UPDATE 2026-11-14.** Two statements below are superseded (see `CAP_PLAN_IX2_v4_addendum.md`, `CLOUD_RUNBOOK.md`).
> 1. "Not a near-zero eigenvalue": the second singular value of L⁻¹ is 3.9e3 against 1.92e5, so the large norm is one direction, the fold eigenvalue amplified by non-normality.
> 2. "NK needs δ ≲ 5e-12, refine to 48×80×64": the fixed-point test is now 4·C_L·C_B·η < 1 with η ≈ Re·δ, and the state was polished in the proof basis to δ ≤ 2.26e-11. The solver-grid refinement and the streak-preconditioned column solves are not used.

# Target A (EQ1 branch, Re = 250): feasibility after the first rigorous runs — 2026-10-22

## Measured: float, not rigorous

**‖L⁻¹‖_{H*→H} ≈ 1.920×10⁵.** Dense Galerkin in an H-orthonormal invariant basis; power iteration on A⁻ᵀA⁻¹ (`scripts/float_Linv_dense.py`):

| band | basis | ‖L⁻¹‖ |
|---|---|---|
| (6,14,6) | 1,225 | 1.8867e5 |
| (9,22,11) | — | 1.91974e5 |
| (12,30,15) | 11,819 | 1.91978e5 (converged to 5 digits) |

- **It is not a near-zero eigenvalue.** The smallest |σ| of the linearisation is 0.0127 on band (6,14,6). The size comes from **non-normal (lift-up-type) amplification**, about 10³ beyond the eigenvalue estimate. This is intrinsic to the state, not an artefact of the method.
- **For comparison, on laminar flow:** ‖L⁻¹‖ = 29.4 at Re = 10 and 420 at Re = 40.

## Consequence for Newton–Kantorovich

The condition is 4·C_L²·C_B·δ < 1, with C_B = 0.5026.

- **Expected C_L.** The verified C_L has run 1.5–1.8× the float value on the laminar gates, so C_L ≈ 3×10⁵.
- **Required δ ≲ 5×10⁻¹²** (≲ 1.3×10⁻¹¹ even if C_L were exact).
- **Current δ ≤ 4.75×10⁻⁹**, which is **about 800× too large**. The earlier remark that C_L < ~1e4 was needed assumed this δ, and it is not met.

## Where δ comes from (`delta_split`)

δ² = 2.26e-17. Splitting it by where the residual lives:

| part | share of δ² |
|---|---|
| in-band | 3e-22 (negligible) |
| out-of-band, spanwise only (z) | 99% |
| out-of-band, streamwise only (x) | 0.7% |

- **Cause.** δ is the exact residual of the band-limited ū. Products of the state's edge modes fall outside the band, and the spanwise edge shell is about 1e-8.
- **Decay per shell** at the band edge: z about 4.5×, x about 7×.

## Remedy: refine the state

- **Move to about 48×80×64 uniform** (bands 15, 26, 20).
- **Predicted δ ≈ 1–2×10⁻¹³.** This is an extrapolation of the shell decay and is not yet registered as a prediction. That would give 4C_L²C_Bδ ≈ 0.01.
- **Memory.** The streak preconditioner at that size is about 14 GB in complex64. That is a dicehub job (the sandbox cgroup is about 6 GB).

## Consequence for the column solves

- **Plain GMRES fails at Re = 250.** It made no solve in 28 min, even with a 339-function coarse space.
- **Use the solver's streak preconditioner instead.** The 2·dim V_N ≈ 9k certified columns need it, which means an interface between the cap coefficients and the WaleffeMapped uniform grid.
- **This is a dicehub job.**

## Revised dicehub sequence for target A

1. Refine the state to 48×80×64 (or 40×80×60) and Newton-polish it.
2. Recompute δ rigorously. **Gate:** δ ≤ 1e-12.
3. Recompute s₋ (the current certified 1.165 is for the 32×80×40 state; it changes slightly).
4. Run the column solves with the streak preconditioner, certify them, and compute C_L by the fast 2-norm route.
5. Run NK.
