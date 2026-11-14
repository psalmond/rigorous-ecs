# CAP plan v4 addendum (2026-11-14): what changed since v3, and what a reviewer must check

Plan v3 (`CAP_PLAN_IX2_v3.md`) stands: energy space H, coercive shift L_μ = L + μ ι Π_N, finite-rank correction, a posteriori column certificates. This addendum records five changes. Each is stated as a claim with its proof sketch and the code that implements it.

Notation as in v3. E = F(ū) ∈ H*, δ ≥ ‖E‖_{H*}, c = 1/Re − s₋/K_N² > 0, x_j = L_μ⁻¹ιφ_j, y_j = L_μ⁻*ιφ_j, C_ij = (φ_i, x_j), K = (G_Φ − μC)⁻¹, ε_j ≥ ‖x_j − x̃_j‖_H, η_j ≥ ‖y_j − ỹ_j‖_H.

## 1. Fixed-point test in terms of η = ‖L⁻¹E‖_H

**Claim.** If 4·C_L·C_B·η < 1 with η ≥ ‖L⁻¹E‖_H, then F(ū + w) = 0 has exactly one solution with ‖w‖_H ≤ r* = (1 − √(1 − 4C_LC_Bη))/(2C_LC_B), and no other with ‖w‖_H < r₊ = (1 + √(1 − 4C_LC_Bη))/(2C_LC_B).

**Why.** F(ū + w) = E + Lw + B(w,w). Fixed points of Φ(w) = −L⁻¹(E + B(w,w)): ‖Φ(w)‖ ≤ η + C_LC_B‖w‖², and ‖Φ(w₁) − Φ(w₂)‖ ≤ C_LC_B(‖w₁‖ + ‖w₂‖)‖w₁ − w₂‖. The ball of radius r is mapped into itself when η + C_LC_Br² ≤ r and Φ contracts when 2C_LC_Br < 1. Plan v3 used η ≤ C_Lδ, which gives 4C_L²C_Bδ < 1.

**Code.** `cap.verify.fixed_point_test`.

## 2. A rigorous bound on η

**Claim.** L⁻¹E = L_μ⁻¹E + μ X p, with p = K q and q_i = ⟨E, y_i⟩.

**Why.** w = L⁻¹E satisfies L_μw = E + μ ι Π_N w. Write Π_N w = Σ p_jφ_j. Then w = L_μ⁻¹E + μ Σ p_j x_j. Pairing with φ_i: G_Φ p = q + μ C p with q_i = (φ_i, L_μ⁻¹E) = ⟨E, y_i⟩.

**Bound.**
- q̃_i = ⟨E, ỹ_i⟩ + ⟨σ_i, z̃⟩ is computed; |q_i − q̃_i| ≤ rad + η_i·ρ_E (section 3, claim C).
- p̃ = R q̃ with R the approximate inverse of G_Φ − μC.
- X K q = X̃p̃ + X̃(Kq̃ − p̃) + X̃K(q − q̃) + (X − X̃)Kq, so
  ‖X K q‖_H ≤ ‖R_X p̃‖₂ + ‖R_X‖₂(rad + ‖K − R‖₂|q̃|₂) + ‖R_X K‖₂|q − q̃|₂ + |ε|₂·|Kq|₂, with R_XᵀR_X = G_X.
- ‖L_μ⁻¹E‖_H ≤ min(δ/c, ‖z̃‖_H + ‖E − L_μ z̃‖_{H*}/c) for any exact element z̃; z̃ is the Galerkin solution.
- η ≤ (that minimum) + μ‖X p‖_H.

**Code.** `cap.verify.eta_bound`, `cap.scale.shifted_solve_bound`, `cap.scale.functional_pairings`.

**Check on a case with a known answer.** Gate S5 (`CAP_GATES.md`): for a perturbed laminar state the true η equals the distance d to the laminar flow; the certified η is 1.30·d.

## 3. Column errors enter C and q only at second order (duality), as a rank-one bound

**Problem.** K = (G_Φ − μC)⁻¹ has one very large singular value at target A (the fold direction). A first-order bound |C_ij − (φ_i, x̃_j)| ≤ ‖ιφ_i‖_{H*}·ε_j would force column errors near 1e-8 relative to verify the inverse.

**Claim A (C).** With ρ_j = ιφ_j − L_μx̃_j (the residual functional of column j):

    (φ_i, x_j − x̃_j) = ⟨ρ_j, y_i⟩ = ⟨ρ_j, ỹ_i⟩ + ⟨ρ_j, y_i − ỹ_i⟩,   |⟨ρ_j, y_i − ỹ_i⟩| ≤ ‖ρ_j‖_{H*}·η_i.

**Why.** L_μ(x_j − x̃_j) = ρ_j and L_μ*y_i = ιφ_i, so (φ_i, x_j − x̃_j) = ⟨L_μ*y_i, x_j − x̃_j⟩ = ⟨ρ_j, y_i⟩. The term D_ij = ⟨ρ_j, ỹ_i⟩ is computed with rigorous radii; because x̃_j is a Galerkin solution and ỹ_i lies in the Galerkin space, it is at rounding level. The remainder is a product of two column errors.

**Claim B (norm of the remainder).** For every matrix D′ with |D′_ij| ≤ u_i v_j: ‖R D′‖₂ ≤ ‖ |R| u ‖₂·|v|₂.

**Why.** |R D′| ≤ |R| u vᵀ entrywise; entrywise domination by a nonnegative matrix dominates the 2-norm; the rank-one matrix has norm ‖|R|u‖₂|v|₂. Here u = η and v_j = ‖ρ_j‖_{H*} ≤ c·ε_j. Plan v3 put a first-order bound into a dense radius matrix and bounded it by √(‖·‖₁‖·‖_∞).

**Claim C (q).** With σ_i = ιφ_i − L_μ*ỹ_i and any exact element z̃:

    ⟨E, y_i − ỹ_i⟩ = ⟨σ_i, L_μ⁻¹E⟩ = ⟨σ_i, z̃⟩ + ⟨σ_i, L_μ⁻¹E − z̃⟩,   |⟨σ_i, L_μ⁻¹E − z̃⟩| ≤ ‖σ_i‖_{H*}·‖E − L_μz̃‖_{H*}/c ≤ η_i·ρ_E.

So q_i = ⟨E, ỹ_i⟩ + ⟨σ_i, z̃⟩ up to η_i·ρ_E, where ρ_E ≥ ‖E − L_μz̃‖_{H*}; the remainder is carried through with ‖R_X K‖ (the verified m₂).

**Effect on the gates.** ‖I − RA‖ at laminar Re = 10: 2.0e-7 (first-order rank-one bound) → 2.8e-11, of which the column-error part is 2.6e-18.

**Code.** `cap.scale._cert` (D and ⟨σ_i, z̃⟩ per column), `cap.scale.basis_pairing`, `cap.scale.bounds`, `cap.verify.CL_fast2`, `cap.verify.eta_bound`.

## 4. V_N must be complete

**Claim to check.** Π_N has to project onto all of H ∩ {|k| < K_N}. The basis of V_N is taken from the solve-band basis, so the band must contain every lattice point with |k| < K_N.

**Code.** `cap.scale.select_VN` refuses a band unless min(α(M+1), (π/2)(N+1), γ(L+1)) ≥ K_N. The completeness of the per-orbit basis itself is the v3 argument (`cap.basis`); `tests/test_scale_basis.py` shows the fast construction reproduces it bit for bit, and `cap.scale.check_invariance` re-verifies exact invariance of every potential independently of how it was built.

## 5. The base state is polished in the proof basis; s₋ by perturbation

- **Polish (float, untrusted).** Galerkin–Newton on the band (13,28,18) in the invariant basis (`cap.polish`). One step, in-band residual 4.75e-9 → 2e-17. The polished potential is made exactly pseudo-invariant; its quality is measured by the rigorous δ.
- **Rigorous δ.** 2.2606e-11 (was 4.7518e-9).
- **s₋.** For traceless symmetric S, −λ_min ≤ √(2/3)‖S‖_F. With ū₁ = ū₀ + d: sup‖S[ū₁]‖_F ≤ sup‖S[ū₀]‖_F + Σ_k‖S_k[d]‖_F. So s₋(ū₁) ≤ 1.164978 + 2.2e-6 = 1.164980, using the certified branch-and-bound value for ū₀ (`logs/cap_targetA_strain_aniso.log`). **Reviewer:** the s₋ certificate is therefore a two-step chain; `scripts/cap_targetA_strain.py` can rerun the first step.

**Code.** `cap.target.polished_state`.

## Organisation changes that do not alter the mathematics

`cap/scale.py`: orbit-by-orbit basis and sparse Gram blocks; parallel float assembly into one shared array; one in-place LU for A and Aᵀ; parallel certificates with checkpoints; grid values of ū cached. The laminar gates were rerun through this route (`CAP_GATES.md`).

## Trust chain summary

| Not trusted (floating point) | Trusted (rigorous enclosures) |
|---|---|
| Galerkin matrix, LU, columns Xi, Eta, z̃ | basis potentials (exact invariance checked) and Gram blocks |
| polish | δ, s₋, C_B, coercivity c |
| pilot predictions | column certificates ε_j, η_j |
| | N×N matrices, C_L (`CL_fast2`), η (`eta_bound`), fixed-point test, distance to the laminar flow |

Documented assumptions unchanged from v3: IEEE-754 binary64 round-to-nearest, no FMA contraction in numpy ufuncs, BLAS matrix products obey the standard γ_n bound, the radix-2 ball FFT of `cap/ball.py`.
