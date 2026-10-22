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

## S4b: laminar, Re = 40, margin 2, y padding 30 (2026-10-22) — PASS

Run on the Arb Frobenius route only; the fast 2-norm route did not exist yet.

| quantity | result |
|---|---|
| dim V_N | 587, with a solve band of 6,406 functions |
| column errors | ε ≤ 1.0e-8, η ≤ 1.2e-8 |
| **C_L** | **≤ 761.9** (1/c = 80.0) |
| float ‖L⁻¹‖ | 419.7 → ratio 1.82 |
| NK | 4C_L²C_Bδ = 2.3e-9, r* ≤ 1.5e-12 |
| time | 56 min on 1 core |

- **First attempt failed.** With y padding 10, the column errors were ε ≈ 7e-2, because the solve band was too narrow in y.
- **Two OOM kills,** both logged in logs/INCIDENTS.log:
  - the basis was kept in dense arrays;
  - sparse radius rows were in fact dense.

## Fast 2-norm route (`CL_fast`)

- **No Arb matrices.** Everything is midpoint–radius float matrices on BLAS:
  - verified inverse R of G_P − μC, with ‖I − RA‖ < 1;
  - spectral radii bounded by similarity: ρ(T) ≤ ‖V⁻¹TV‖_∞ with V⁻¹ = (I+E)⁻¹Vinv.
- **Cost:** O(N³) BLAS, so it scales to the target-A size (N ≈ 4–9k).
- **Laminar Re = 10:** C_L 69.0 (Frobenius) → **45.1** (2-norm); float truth 29.4, ratio 1.53.

## Strain bound (s₋) for target A — DONE (2026-10-22)

- **Certified: s₋ ≤ 1.16498** (Frobenius route, converged after 329,504 box evaluations, 2,215 s). The sampled −λ_min is 1.03074.
- **How:**
  - Branch and bound on g = ‖S‖²_F, using |λ_min| ≤ √(2/3)‖S‖_F (S traceless because div ū = 0 exactly).
  - The second-order box term uses an **anisotropic Hessian bound computed from g's own Fourier coefficients**, H_ab = Σ|k_a||k_b||ĝ_k| with ĝ from an exact ball-FFT product. diag(H) = (4.5, 363, 231), against a crude isotropic 4.4e3.
- **Superseded attempts:** direct route ≤ 2.092 and crude Frobenius ≤ 3.034, both budget-stopped.
- **Effect:** s₋ enters the cost as (Re·s₋)^{3/2}. Going from 2.09 to 1.165 cuts dim V_N by about 2.4×.

## Scalable C_L verifier (`verified_CL_scalable`)

- **No field arrays stored.** x̃_j := Σ_k Ξ_kj b_k exactly. The Gram matrices are Ξᵀ G Ξ, with the basis Gram G built using rigorous float matrix products (Higham's γ_n bound, valid for any summation order).
- **Column residuals** use a Ball potential: the float sum, plus a γ bound on its error.
- **Laminar Re = 10 regression through the gate script:** C_L = 69.0406255033 (old) vs 69.0406255033 (scalable); same NK result. A standalone call with s₋ rounded to 1.149261 gives 69.0406242.
- `make_invariant` now caches its orbit structure (bitwise-identical output, tested). The Re = 40 basis drops from 1,700 s to seconds.
