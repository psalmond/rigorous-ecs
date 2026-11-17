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

---

# Second-generation verifier (2026-11-14, `cap/scale.py`, plan addendum v4)

Criteria registered in amendments 14 and 15 before the runs (S6 was run once while writing its test; recorded as unregistered).

## S6: orbit-by-orbit basis equals the original basis — PASS
`python tests/test_scale_basis.py`. Bands (3,4,2), (5,9,6), (6,5,4): potentials identical bit for bit, velocities identical, new Gram enclosures overlap the old ones and are never wider, exact invariance verified independently.

## S4 rerun: laminar Re = 10 and Re = 40 — PASS

| | Re = 10 | Re = 40 |
|---|---|---|
| solve band, N | 642 functions, N = 77 | 6,406 functions, N = 587 |
| column errors | ε ≤ 1.7e-7, η ≤ 3.3e-7 | ε ≤ 1.0e-8, η ≤ 1.2e-8 |
| ‖I − RA‖₂ | ≤ 2.8e-11 | ≤ 2.6e-9 |
| **C_L** | **≤ 45.079** (first generation 45.1) | **≤ 493.78** (first generation 762) |
| float ‖L⁻¹‖ | 29.4 (ratio 1.53) | 419.7 (ratio 1.18) |
| fixed-point test | 2.5e-11 < 1 | 5.6e-10 < 1 |
| time | 9 s (was 99 s) | 627 s on 2 cores (was 3,361 s) |

Logs: `logs/cap_gate_laminar_Re10_gen2.log`, `logs/cap_gate_laminar_Re40_gen2.log`.

## S5: perturbed laminar state, Re = 10, d = ‖ū − U_lam‖_H = 1e-4 — FAIL, then PASS
The pipeline proves "exactly one solution within r₊ of ū, lying within r*". The laminar flow is that solution, at distance d, so r* ≥ d is forced; r* < d would expose an unsound η.

| | first run | after tightening ‖L_μ⁻¹E‖ |
|---|---|---|
| δ | 2.363e-5 | same |
| float η (should equal d) | 1.0000e-4 | 1.0000e-4 |
| certified η | 5.42e-4 | 1.298e-4 |
| r*/d (registered: in [1, 3]) | **5.49: FAIL** | **1.30: PASS** |
| soundness (r* ≥ d, d < r₊) | holds | holds |

The first run used the Lax–Milgram bound δ/c for ‖L_μ⁻¹E‖, which is loose by 5× here. The rerun bounds it with a certified numerical solve. Logs: `logs/cap_gate_S5_Re10.log` (fail), `_run2.log`, `_run3.log`.

## S4c: stress gate for the duality bound, laminar Re = 40 with y padding 10 — PASS
This is the configuration where the first-generation code failed (inaccurate columns).

| quantity | result |
|---|---|
| column errors | ε ≤ 7.3e-2, η ≤ 1.6e-1 (ℓ² sums 0.135 and 0.372) |
| ‖I − RA‖₂ | ≤ 1.33e-7 (column-error part 1.31e-7: second order) |
| **C_L** | **≤ 496.87** (accurate columns: 493.78; float 419.7) |
| registered criterion | verified inverse passes and C_L ∈ [419.7, 1000]: **PASS** |

Log: `logs/cap_gate_S4c_Re40_ypad10.log`.

## Pipeline self-test — PASS
`python scripts/run_targetA.py --selftest`: the six stages of the target-A driver on the S5 problem, including the pilot forecast (predicted ‖I − RA‖ 3.3e-11, verified 3.1e-11), checkpoint/restart, and 1 or 2 worker processes. `bash run.sh` was run end to end in a scratch copy under Python 3.12 with the shipped wheels; on the 7 GB sandbox the real target stops, as it should, at the stage-2 memory check.

## Not covered by any gate
- LAPACK through scipy on an 80k × 80k matrix, and 32–48 forked workers. The run is self-checking (bad columns give large certificates and the pilot stops the run), but these paths have only been exercised at small size.
- The target-A columns themselves. Their accuracy is what the pilot stage measures (registered: CV-ε, CV-f).

## Extended-precision residual (v0.6.3) — tests PASS; gate S7 registered in amendment 18
`python tests/test_hires.py` (1 s), log `logs/test_hires.log`:

| test | result |
|---|---|
| T1 Kronecker convolution against a direct triple loop | max error 0 |
| T2 laminar state: enclosure of the zero residual | max \|mid\| + rad = 2.3e-77 |
| T3 random state: Arb and double-precision enclosures intersect on every coefficient | worst ratio 0.008; new radii at midpoint-rounding level |
| T4 non-divergence form by direct convolution in Arb lies in the enclosure | worst ratio 1.000 (the radii are tight) |

Target-A state, stage 1 (`python scripts/hires_targetA.py`, 35 s, log `logs/hires_targetA.log`): δ 2.2606e-11 → 2.2556e-11; H* norm of the interval radii 9.0e-13 → 1.6e-26; the two enclosures intersect on every coefficient (worst ratio 4.5e-4).

### S7: self-test at d = 1e-13 — PASS (registered in amendment 18 before the run)
`python scripts/run_targetA.py --selftest --selftest-d 1e-13`, log `logs/cap_gate_S7_d1e-13.log`. Here the true residual is comparable to the double-precision radius of E, as at target A.

| | Arb enclosure of E | double-precision enclosure |
|---|---|---|
| δ | 2.3632e-14 | 2.5465e-14 |
| ρ_E / c | 3.4e-25 | 1.65e-13 |
| \|q − q̃\| part of η | 2.4e-24 | 1.26e-13 |
| certified η (true value d = 9.91e-14) | 1.2976e-13 | 4.2153e-13 |
| r*/d | **1.31** | 4.25 |

Both bounds are sound (η ≥ d). The Arb route is as tight at d = 1e-13 as at d = 1e-4; the double route loses a factor 3.25.
