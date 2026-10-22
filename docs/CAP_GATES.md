# CAP gates (rigorous pipeline checks)

Each gate runs the rigorous code on a case whose answer is known independently.

## S1: ball arithmetic vs independent numpy (2026-10-22) — PASS
- Ball FFT midpoints agree with plain numpy to 4e-19.
- The independent values lie inside the radii (relative radii about 1e-15).
- Radix-2 ball FFT encloses `flint.acb.dft` at n = 8, 32, 128.

## S4: full pipeline on laminar Waleffe flow, Re = 10, margin 2 (2026-10-22) — PASS
Script: `scripts/cap_gate_laminar.py 10 2`; log: `logs/cap_gate_laminar_Re10.log`.

**Acceptance criteria.** These were written in the script docstring before the run. They were *not* hashed into REGISTRATION.log, which is a process slip, recorded here.
1. δ ≈ 0.
2. s₋ bound ≥ the exact √2π/4 = 1.11072.
3. C_L is finite, with the shift correction exercised (Re·s₋ > k_min²).
4. C_L ≥ the float estimate of ‖L⁻¹‖.
5. NK closes.

| quantity | result |
|---|---|
| δ | ≤ 7.9e-15 |
| s₋ | ≤ 1.14926 (exact 1.11072; sampled 1.10938) |
| K_N | 4.796, dim V_N = 77, solve band 642 functions |
| column errors | ε ≤ 1.7e-7, η ≤ 3.3e-7 |
| **C_L** | **≤ 69.04** (1/c = 20.0; correction term 49.1) |
| float estimate of ‖L⁻¹‖_{H*→H} | 29.4 → C_L / estimate = 2.35 |
| NK | 4C_L²C_Bδ = 7.6e-11 < 1, r* ≤ 5.4e-13 |
| time | 99 s |

**Caveat.** The float estimate is a Galerkin approximation on a finite band, not a rigorous lower bound. The ratio 2.35 is a sanity check, not a proof property. A factor of about 2 is expected, because Frobenius norms stand in for 2-norms.

## Strain bound (s₋) for target A — in progress
- **Direct route:** ≤ 2.092 after a budget stop.
- **Frobenius route with the crude Hessian bound (Hg = 4.4e3):** ≤ 3.034.
- **New Hessian bound from g = ‖S‖²_F's own Fourier coefficients:** Hg = 598, about 7× tighter. The anisotropic matrix version has diag(H) = (4.5, 363, 231). On laminar flow the coefficient route equals the exact sup|g''| = 12.1761 to 1e-10.
- **Floor of the Frobenius route:** √(2/3 · sup‖S‖²_F) ≥ 1.146 for target A (sampled −λ_min = 1.031).
