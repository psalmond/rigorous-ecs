# IX-2 plan v3: computer-assisted proof of a Waleffe-flow equilibrium

Status: **design, nothing proved.** Supersedes v2. v1 and v2 are kept for the record. Every lemma marked **[H]** needs a human mathematician's check.

## 0. Why v1 and v2 were wrong (2026-10-22)

v1 and v2 split H into a finite block F = {|k| < K} and a tail T, invert F densely, and control T by viscosity once K² > Re·s₋. That controls the **diagonal** tail block only. The **F–T coupling** goes through advection by ū and is O(‖ū‖·K). Viscosity at the boundary is only O(K²/Re). Every block, Schur-complement or inf-sup argument along those lines then needs K ≳ Re·‖ū‖ ~ 10³. That is the same obstruction the ℓ¹ approach hits, and it is why 3D NS computer-assisted proofs have stayed at low Re. The "finite block 10³–10⁴, dense inverse" sizing of v2 was therefore not a valid proof architecture.

## 1. Setting

- **Domain.** The torus 𝕋 = [0, Lx) × [0, 4) × [0, Lz), with Lx = 4π, Lz = π. It is the period-4 extension in y, so free-slip at y = ±1 becomes invariance under the wall reflection. 𝒢 = ⟨wall, s1, s2⟩ (order 8).
- **Space.** H = { w ∈ H¹(𝕋)³ : div w = 0, w is 𝒢-invariant }, with ‖w‖_H = ‖∇w‖_{L²(𝕋)}. A 𝒢-invariant constant field must vanish, so this is a norm.
- **Fourier modes.** k = (αm, πn/2, γl). k_min = the smallest |k| occurring in H.
- **The map.** F(u) ∈ H*, defined by ⟨F(u), v⟩ = ((u·∇)u, v) + Re⁻¹(∇u, ∇v) − (f, v), with f = (√2π²/(4Re)) sin(πy/2) e_x.
- **Base state.** ū = U_lam + curl ψ̄, with ψ̄ a 𝒢-pseudo-invariant trigonometric polynomial whose float coefficients are stored. So **ū is exactly divergence-free and 𝒢-invariant by construction**. All quantities derived from ū are evaluated in ball arithmetic, with wavenumbers as balls (π enclosed).
- **Linearisation.** L = DF(ū): ⟨Lw, v⟩ = Re⁻¹(∇w, ∇v) + ((ū·∇)w, v) + ((w·∇)ū, v). Also E = F(ū) and B(v, w) = (v·∇)w.

## 2. Fixed-point lemma (standard)

Suppose
- ‖L⁻¹‖_{H*→H} ≤ C_L,
- ‖E‖_{H*} ≤ δ,
- |((v·∇)w, z)| ≤ C_B ‖v‖‖w‖‖z‖,
- and 4C_L²C_Bδ < 1.

Then there is a unique w with ‖w‖ ≤ r* := (1 − √(1 − 4C_L²C_Bδ)) / (2C_L C_B), satisfying F(ū + w) = 0.

Proof: Φ(w) = −L⁻¹(E + B(w, w)) maps the ball to itself and contracts, because B(w₁,w₁) − B(w₂,w₂) = B(w₁−w₂, w₁) + B(w₂, w₁−w₂).

**Corollary.** If ‖ū − U_lam‖_H > r*, the equilibrium is not laminar, so the laminar flow is not globally attracting and **Re_G ≤ Re**.

**[H]:** regularity (weak H¹ solution ⇒ classical) and the free-slip correspondence.

## 3. The three scalar constants

**C_B (Sobolev).**
- For mean-zero φ on 𝕋: ‖φ‖_{L⁴} ≤ C₄ ‖∇φ‖_{L²}, with **C₄ = |𝕋|^{−1/4} Z^{1/4}**, where Z = Σ_{k≠0} |k|⁻⁴.
- Proof: Hausdorff–Young (ℓ^{4/3} → L⁴ on the torus with normalised measure), then Hölder against weights |k|.
- Z is the lattice sum up to radius R, exact in Arb, plus a tail bound ≤ 4π / (|cell|·(R − diam/2)).
- Vector fields use the same constant (componentwise argument). Hence **C_B = C₄²**.
- **[H]**: normalisations.

**δ.**
- ⟨E, v⟩ = (Π e, v), where e = (ū·∇)ū − Δū/Re − f is a trigonometric polynomial and Π is the L²-orthogonal Leray + 𝒢 projection.
- So δ = |𝕋|^{1/2} (Σ_k |k|⁻² |(Πe)^_k|²)^{1/2}.
- Computed exactly, up to ball-arithmetic rounding, from ψ̄ with a ball FFT on a de-aliased grid.

**s₋ (strain).**
- s₋ ≥ sup_x max(0, −λ_min(S(x))), where S = sym ∇ū is a trigonometric matrix polynomial.
- Rigorous route: grid evaluation in balls, plus a Lipschitz/Weyl remainder (|λ_min(S(x)) − λ_min(S(x₀))| ≤ ‖S(x) − S(x₀)‖₂ ≤ |x − x₀| Σ_k |k| ‖Ŝ_k‖_F), plus branch-and-bound on the cells near the maximum.
- Fallback: s₋ ≤ Σ_k ‖Ŝ_k‖_F.

## 4. Bounding ‖L⁻¹‖: coercive shift plus finite-rank correction (the key change)

**(a) Energy identity on the whole space.** Because div ū = 0 on the torus, ((ū·∇)w, w) = 0 for all w ∈ H, with **no truncation**. So ⟨Lw, w⟩ = Re⁻¹‖∇w‖² + (S w, w) ≥ Re⁻¹‖∇w‖² − s₋‖w‖².

**(b) Shift.** Let Π_N be the L² projection onto V_N = H ∩ {|k| < K_N}; Π_N commutes with Leray and 𝒢. Set L_μ = L + μ ι Π_N with μ ≥ s₋. Then

    ⟨L_μ w, w⟩ ≥ Re⁻¹‖∇w‖² − s₋‖(I − Π_N) w‖² ≥ c‖w‖²_H,   c := Re⁻¹ − s₋/K_N² > 0.

So, by Lax–Milgram, ‖L_μ⁻¹‖ ≤ 1/c, and the same holds for the adjoint. **No coupling estimate is needed.** The advection-dominated structure is handled exactly by skew-symmetry.

**(c) Finite-rank correction.** Let X = L_μ⁻¹ ι|_{V_N}, Y = L_μ^{−*} ι|_{V_N} and T = Π_N X : V_N → V_N, an N×N matrix. Then L = L_μ − μιΠ_N is invertible iff I − μT is, and

    L⁻¹ = L_μ⁻¹ + μ X (I − μT)⁻¹ Y*,   so   C_L ≤ 1/c + μ ‖R_X (I − μT)⁻¹ R_Yᵀ‖₂,

where R_X and R_Y are Cholesky factors of the H-Gram matrices of the columns of X and Y (in a V_N basis with its L² Gram matrix accounted for).

**(d) A-posteriori certification of each column (the only "large" computation).**
- For each basis function φ_j, compute x̃_j ≈ L_μ⁻¹ ιφ_j numerically, as an element of H (curl of a 𝒢-pseudo-invariant potential).
- Compute its residual ρ_j = ιφ_j − L_μ x̃_j ∈ H*. It is band-limited, so it is evaluated exactly in balls.
- Then ‖x_j − x̃_j‖_H ≤ ‖ρ_j‖_{H*}/c.
- The same for adjoint solves ỹ_j.
- These errors enter T, R_X and R_Y through standard norm-perturbation bounds.
- (I − μT)⁻¹ is verified on the N×N matrix with rigorous floating point (Rump-type bounds) or Arb.

**Size.** N = dim V_N, with K_N² = margin · Re · s₋. That is 2·10³–10⁴, per the v2 table. **Cost:** 2N certified solves (embarrassingly parallel) plus N×N dense work. Each solve is a GMRES solve with the streak preconditioner, about 20 iterations.

## 5. Expected margins (floating-point dry run, task 10)

- C_L is about Re·‖J⁻¹‖ (J = Newton map, H-norm), with ‖J⁻¹‖ ~ 10, plus the 1/c term.
- δ = ‖G(ū)‖_H / Re ~ 1e−13.
- C_B = O(1).
- So 4C_L²C_Bδ ~ 1e−5 ≪ 1.

## 6. Implementation stages (each with a gate test)

| stage | content | gate |
|---|---|---|
| S1 | Proof-grade full-Fourier module (𝕋, 𝒢-orbits, curl-potential representation, Π, H/H* norms) | matches the a = 0 solver operators to 1e−13 |
| S2 | Ball arithmetic (midpoint–radius numpy arrays, rounding bound 2u per op) and ball FFT | encloses the flint `acb.dft` results on random data; enclosure radii ≤ 1e−12 relative |
| S3 | δ, C₄ (Arb), rigorous s₋ | δ for exact laminar flow = 0 to rounding; C₄ against an independent brute-force lattice sum |
| S4 | certified solves, T, Gram matrices, verified (I − μT)⁻¹, C_L | full pipeline on **laminar flow at Re = 50** (known, stable): C_L finite and NK trivially satisfied; then target A at reduced N in the sandbox |
| S5 | NK assembly, nontriviality, Re_G corollary | — |
| S6 | independent review of the logic and code (separate reviewer); [H] lemma list | — |

Target A (an EQ1-branch state at Re* ≈ 250) at full N is the first dicehub job: about 2N ≈ 10⁴ certified solves, roughly 30–60 min on 64 cores.
