# Stage IX-2 result: the target-A proof run closed (2026-11-16)

**Status: computer-verified, not yet a theorem.** Every inequality of the plan (v3 + v4 addendum) was verified with rigorous error bounds in one run. A human has not yet checked the analytic estimates, the code, or the rounding assumptions.

## Statement verified

Waleffe flow (free-slip walls at y = ±1, body force (√2π²/(4Re)) sin(πy/2) x̂) at **Re = 250** in the periodic box **4π × 2 × π** has a steady solution u, in the symmetry class of the EQ1 branch, with

    ‖u − ū‖_H ≤ r* = 1.799e-6,   ū = the polished numerical state (`results/cap_targetA/psi1.npy`, sha256 b2381980…2ba91),

and no other steady solution within 6.486e-6 of ū in H. Since ‖ū − U_lam‖_H ≥ 14.7216, u is not the laminar flow. Consequence: the laminar flow is not globally attracting, so **Re_G ≤ 250** for this flow and box.

## Numbers

| Quantity | Certified value | Reference |
|---|---|---|
| δ = ‖F(ū)‖_{H*} | ≤ 2.2606e-11 | |
| s₋ | ≤ 1.164980 | |
| K_N, c, N = dim V_N | 19.0860, 8.019e-4 (1/c = 1247), 4,640 | |
| solve band, functions | (48,33,24), 79,613 | first band; fallback not needed |
| column errors | ε ≤ 0.362, η ≤ 0.594; ℓ² sums 2.51 and 5.15; relative ≤ 4.5e-4 and 7.8e-4 | pilot sample: 0.126 |
| ‖I − RA‖₂ | ≤ 5.15e-4 (rounding part 5.07e-4, column-error part 8.0e-6) | pilot forecast 5.6e-3 |
| **C_L ≥ ‖L⁻¹‖** | **≤ 2.4012e5** | float 1.92e5 (ratio 1.25) |
| C_B | ≤ 0.50266 | |
| **η ≥ ‖L⁻¹E‖_H** | **≤ 1.4082e-6** | float ≈ 5.5e-9 |
| **4·C_L·C_B·η** | **≤ 0.6799 < 1** | |
| r*, r₊ | ≤ 1.799e-6, ≥ 6.486e-6 | |
| older test 4·C_L²·C_B·δ | 2.62 (would not have closed) | |

Machine: Scaleway, 32 vCPU, 132 GB, Ubuntu 24.04, Python 3.12.3, numpy 2.5.3, scipy 1.18.1, python-flint 0.9.0. Wall time 8.07 h. Files: `results/targetA_run_2026-11-16/`.

## Second run, 2026-11-17 (bundle v0.6.3)

Same state (ψ̄ sha256 b2381980…), same K_N, μ and c. Different trial space, band (48,35,24) with 84,366 functions; different machine (Scaleway, 16 vCPU, 132 GB). The run bounds η twice: with E in double-precision balls (the route of the first run) and with E in 256-bit Arb (`cap/hires.py`, plan addendum section 6). Records: `results/targetA_run_2026-11-17/`.

| Quantity | Run 1 (48,33,24) | Run 2 (48,35,24) |
|---|---|---|
| δ | ≤ 2.2606e-11 | ≤ 2.2556e-11 (Arb); ≤ 2.2606e-11 (double) |
| column errors, relative | ≤ 4.5e-4, ≤ 7.8e-4 | ≤ 1.64e-4, ≤ 4.29e-4 |
| \|ε\|₂, \|ε′\|₂ | ≤ 2.51, ≤ 5.15 | ≤ 1.217, ≤ 2.807 |
| ‖I − RA‖₂ | ≤ 5.15e-4 | ≤ 5.08e-4 (column-error part 1.26e-6) |
| ‖R_XKR_Yᵀ‖, ‖R_XK‖, ‖KR_Yᵀ‖, ‖K‖ | 1.9315e5, 396.0, 3880, 9.03 | 1.9278e5, 395.9, 3880, 9.033 |
| C_L | ≤ 2.4012e5 (1.25 × float) | ≤ 2.3267e5 (1.21 × float) |
| ρ_E | 1.542e-12 | 4.927e-14 (Arb); 1.512e-12 (double) |
| ‖L_μ⁻¹E‖ | ≤ 7.396e-9 | ≤ 5.536e-9 (Arb); ≤ 7.359e-9 (double) |
| η, double-precision E | ≤ 1.4082e-6 | ≤ 1.3682e-6 |
| η, Arb E | not computed | **≤ 5.7225e-9** |
| 4·C_L·C_B·η, double-precision E | ≤ 0.6799 | ≤ 0.6401 |
| 4·C_L·C_B·η, Arb E | not computed | **≤ 2.677e-3** |
| r* ; r₊ | ≤ 1.799e-6 ; ≥ 6.486e-6 | **≤ 5.727e-9 ; ≥ 8.544e-6** |
| wall time; workers; parent peak memory | 8.07 h; 32 then 4; 84 GB | 13.42 h; 16; 92.3 GB |

What this shows.
- **The 2026-11-16 route is reproduced on a different trial space and machine.** Test value 0.640 against 0.680; C_L within 3%; the four matrix norms agree to 0.2%.
- **The two runs describe the same solution.** Run 2 puts it within 5.727e-9 of ū; run 1's ball (1.799e-6) contains that, and both uniqueness radii (6.486e-6, 8.544e-6) are larger than both balls.
- **With E in Arb the bound on η is essentially sharp.** η ≤ 5.7225e-9 is ‖z̃‖_H = 5.474e-9 plus 4.5%. The |q − q̃| part fell from 1.32e-6 to 6.4e-11, and ρ_E fell by a factor 31, so most of the old ρ_E was the radius of E as well. C_L (1.21 × float) is now the looser of the two factors.
- **What it does not show.** Both runs use the same code, the same state, the same library versions and the same cloud provider. This is a repeat, not an independent implementation. It rules out a one-off hardware fault and dependence on one trial space; it does not check the analysis or the code.

Scores of the registered forecast: amendment 20 (eight of nine pass; the time forecast failed: 13.4 h against "at most 10 h").

## Where the margin went

The test closes at 0.68, not at the 0.01–0.1 expected. The loss is in η, and it is rounding, not mathematics.

- 94% of the certified η is one term: ‖R_X K‖·|q − q̃|₂, with |q − q̃|₂ = 2.9e-9.
- That uncertainty is the **interval radius of E itself**. E is a difference of O(1) terms evaluated in double precision, so each coefficient carries a radius near 1e-15. Inside the state band the true E is 2e-17 in H*, but its enclosure has radius 6.5e-13. Paired with the adjoint columns and multiplied by the near-singular direction, this gives 1.3e-6.
- Without that term η would be about 9e-8 and the test about 0.04.
- Remedy if a wider margin is wanted: evaluate E once in extended precision (Arb). It needs the adjoint columns, which were left on the server, so it costs a repeat of stage 3 (45 minutes of cloud time) but not of the certification stage if its checkpoint is kept.
- **Update 2026-11-17 (v0.6.3):** the remedy is built (`cap/hires.py`, addendum section 6) and will be used in the second run. The server of the first run is gone, so the second run is a full run. Re-reading the log, the estimate "about 9e-8 and 0.04" above was too cautious: the same uncertainty |q − q̃| also enters through |ε|₂·‖K‖ (7.6e-8 of the remainder). The registered forecast is in amendment 18.

C_L is 25% above the float value mainly through the term ‖R_X‖·‖K − R‖·‖R_Y‖, which scales with ‖I − RA‖; it would also tighten with a better inverse.

## What made it close

- **Duality.** The column errors are large in absolute terms (ℓ² sums 2.5 and 5.2). They enter the verified inverse only at second order: 8.0e-6. The first-order bound would have failed by orders of magnitude.
- **η-form test.** The older quadratic test evaluates to 2.62.
- **Polish in the proof basis.** δ went from 4.75e-9 to 2.26e-11 before the run.

## What a reviewer must check

1. **Analysis:** `CAP_PLAN_IX2_v3.md` and `CAP_PLAN_IX2_v4_addendum.md`: coercive shift and finite-rank identity; the η identity; duality claims A–C; the rank-one norm bound; completeness of V_N; the s₋ chain (branch-and-bound for ū₀, then perturbation); the Sobolev constant C_B.
2. **Code against analysis:** `cap/hires.py` (from v0.6.3), `cap/ball.py`, `cap/fourier.py`, `cap/state.py`, `cap/strain.py`, `cap/sobolev.py`, `cap/linear.py` (residuals), `cap/scale.py` (basis, certificates, matrices), `cap/verify.py` (`rig_matmul`, `rho_upper`, `CL_fast2`, `eta_bound`, `fixed_point_test`).
3. **Rounding assumptions on the machine that ran it:** IEEE binary64 round-to-nearest; numpy elementwise operations within the per-operation bounds of `cap/ball.py` (the complex-multiply bound of 4u should be re-derived for kernels that use fused multiply-add); BLAS products within the γ_n bound; the radix-2 ball FFT.
4. **Regularity:** the solution is found in H (weak, divergence-free, symmetric). The step to a smooth classical solution is standard but must be written.
5. **Reproduction:** an independent rerun, ideally with a different margin or solve band, so that the result does not rest on one execution.

## Run incidents (kept)

- First attempt died after stage 3: the 3 GB column checkpoint did not fit on the disk, and a failed checkpoint write was fatal. 47 minutes lost. Fixed in v0.6.1 (RAM-disk fallback, non-fatal writes).
- `run.sh` failed as root on its package-install line. Fixed in v0.6.1.
- The certification stage ran with 4 workers instead of 32 because the per-worker memory estimate counted pages shared with the parent (12 GB instead of about 3 GB). About 5 hours of rental were wasted. Fixed in v0.6.2 (`cap.scale._worker_mem_gb`).
