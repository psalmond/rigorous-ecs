# IX-2 plan v2: computer-assisted proof of a Waleffe-flow equilibrium (rung 1 of TARGET_IX3)

Status: **design, sized from measurements; nothing proved.** v1 (`CAP_PLAN_IX2.md`) is kept for the record. Numbers come from `scripts/cap_feasibility.py` (floating point, not rigorous); their logs are `logs/cap_feasibility_*.out` and the JSON is in `results/cap_feasibility/`.

## 0. Measured sizes (2026-10-22)

Box α = 0.5, γ = 2 (Lx = 4π, Lz = π). The tail radius is set by K² = margin · Re · s₋, with s₋ = max over the domain of (−λ_min(sym ∇u)). Unknowns ≈ 2 per Fourier mode with |k| < K (divergence-free), divided by 8 (symmetry group {wall, s1, s2}).

| state | Re | s₋ | K (margin 1 / 1.5) | finite-block unknowns (margin 1 / 1.5) | dense float64 matrix |
|---|---|---|---|---|---|
| near fold (EQ1 branch) | 223.3 | 1.027 | 15.1 / 18.5 | 2,318 / 4,233 | 0.04 / 0.14 GB |
| EQ2 | 600 | 0.668 | 20.0 / 24.5 | 5,342 / 9,814 | 0.2 / 0.8 GB |
| EQ1 | 600 | 0.934 | 23.7 / 29.0 | 8,841 / 16,274 | 0.6 / 2.1 GB |

**Representation.** Uniform Fourier in y (period-4 extension, as the proof needs) reproduces the graded-grid states to the source accuracy already at Ny = 64–96:
- EQ1: interpolation residual about 5e−9;
- EQ2: about 7e−8, limited by its Nz = 32 source; EQ2 needs Nz ≥ 40.

No graded grid is needed inside the proof.

**Conclusion.** v1 assumed s₋ ≈ 3; the measured value is 0.7–1.0. The finite block is about 10³–10⁴, so prediction W3 (≤ 2×10⁴) holds with room. The binding cost is **rigorous arithmetic on a ~10⁴ dense block**, not memory.

## 1. Which state, which Re

The bound Re_G ≤ Re* is best at the smallest Re* that can be proved. The fold is at Re_SN ≈ 223.15, but at the fold itself the linearisation is singular, so the Newton–Kantorovich margin vanishes there.

- **Target A (first proof):** an EQ1-branch state at **Re* ≈ 240–260**. Expected block about 3–5×10³ unknowns. Gives **Re_G ≤ Re***. Prototype in the sandbox; production on dicehub.
- **Target B:** EQ1 and EQ2 at Re = 600 (about 10⁴ each). Needed later as the two endpoints of a connection (TARGET_IX3 rung 3).
- Choose Re* by computing σ_min of the finite block versus Re. It scales ~ √(Re − Re_SN) near the fold. Take the smallest Re* where the radii-polynomial margin is ≥ 10× the rounding-error floor.

## 2. Proof architecture (energy / Hilbert framework, as in v1)

The unknown is u = ū + w, with w ∈ H. H is the subspace of H¹ that is divergence-free, mean-zero and {wall, s1, s2}-invariant, with period-4 symmetric extension in y; free-slip holds exactly. The equation is

    L w = −E − N(w),   E = F(ū),   N(w) = P[(w·∇)w].

**Work packages.** "Who" is code (C) or human mathematician (H).

| WP | content | who | rigorous tool |
|---|---|---|---|
| 1 | Uniform-Fourier states: re-Newton the chosen states on a = 0 grids to residual ≤ 1e−12, and store the band-limited coefficients ū. | C | float (done-able now) |
| 2 | **Y bound** ‖E‖_{H⁻¹ or L²}: ū is band-limited, so F(ū) is band-limited (2× band). Evaluate exactly on a 3/2-padded grid. | C | Arb (python-flint) or a rigorous FFT error bound |
| 3 | **Tail coercivity** ⟨L₁h, h⟩ ≥ (K²/Re − s₋)‖h‖² for \|k\| ≥ K. Needs a *rigorous* upper bound on s₋. Cheap route: ℓ¹ bound on the strain coefficients (may inflate K by up to ~√3). Tight route: interval evaluation on a fine grid plus a Lipschitz remainder. | C + H | Arb |
| 4 | **Finite block** (\|k\| < K): Galerkin matrix L_F in the symmetric subspace; float inverse A_F; rigorous ‖I − A_F L_F‖; finite-rank coupling blocks L_FT, L_TF (finite because ū is band-limited); Schur-complement bound on ‖L⁻¹‖. | C | rigorous float matmul (Rump/Higham γₙ bounds) with BLAS; Arb cross-check on subblocks |
| 5 | Nonlinear constant: \|⟨N(w), v⟩\| ≤ K₄ ‖w‖²_{H¹} ‖v‖_{H¹} on the anisotropic torus Lx × 4 × Lz, with an explicit Sobolev/Ladyzhenskaya constant. | **H** | analytic lemma |
| 6 | Newton–Kantorovich / radii polynomial in H¹: radius r*; nontriviality r* ≪ ‖ū − laminar‖. Corollary Re_G ≤ Re*. | C + H | Arb (scalars) |
| 7 | Certified unstable count: Gershgorin/Rouché-type count on the verified operator. Gives "5 unstable directions" as a theorem. | C + H | Arb |
| 8 | Write-up, and a human check of lemmas WP3, WP5, WP6 plus the symmetric-extension bookkeeping. | H | — |

**Expected margins.** Residual E ~ 1e−12 after WP1. ‖L⁻¹‖ is estimated at 10–10³ (Jacobian eigenvalue at Re 224.5 ≈ 0.149; measured amplification 5–10×). K₄ = O(1–10). The Newton–Kantorovich discriminant 2‖L⁻¹‖²K₄‖E‖ ≲ 1e−4 ≪ 1. Comfortable unless ‖L⁻¹‖ is far larger than the estimate; WP4 measures it first in floating point.

## 3. Compute plan

- **Sandbox (7 GB, 2 cores): prototype.** Target A with block ≤ 5×10³. All of WP1–WP4 in floating point first, then rigorous at small size.
- **Rented machine: production and the later rungs.** Target B (about 10⁴ blocks, Arb or rigorous float); repeats at margin 1.5; then TARGET_IX3 rungs 2–4 (unstable manifolds, connections). Those are the real compute consumers.

**Rigorous arithmetic choice.** Dense ~10⁴ × 10⁴ products done fully in Arb (python-flint `arb_mat`) cost about 10¹² ball operations, i.e. hours on many cores. Rigorous floating point (BLAS products plus a priori rounding-error bounds γₙ|A||B|, Rump 2010) costs minutes. Plan: rigorous float for the big products, Arb for scalars, residuals and spot checks.

## 4. Risks and kill checks

- **s₋ rigorous bound much larger than the sampled one.** This inflates K, and the block grows as K³. Mitigation: the tight route in WP3, or a weighted norm.
- **‖L⁻¹‖ ≫ 10³ near the fold.** Mitigation: move Re* up.
- **Prior art.** Re-check arXiv and the Kraków group before each milestone (rule 1).
- **K2:** the Waleffe CAP does not close within 3 sessions plus 1 rented-machine session.
