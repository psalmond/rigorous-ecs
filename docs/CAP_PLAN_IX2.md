# IX-2 plan: computer-assisted proof of a Waleffe-flow equilibrium

Status: **design note, nothing proved.** Written 2026-10-21 while the IX-1 equilibrium search runs.

## 1. The decisive design choice: energy (Hilbert) framework, not ℓ¹ radii polynomials

**The ℓ¹ approach fails at this Re.** The usual Fourier radii-polynomial approach (van den Berg–Breden–Lessard–van Veen 2021) works in weighted ℓ¹ with the Banach-algebra property. The approximate inverse is the diagonal Stokes operator on the tail, so the tail bound has the form

    Z1_tail ~ sup_{|k| > K} ‖ (ū·∇) h ‖ / (|k|²/Re) ~ Re ‖ū‖ |k| / |k|²

and closes only when K ≳ Re·‖ū‖_ℓ¹. At Re ≈ 400 with ‖ū‖ = O(1), that means K ≈ 10³ modes per direction. **Infeasible.**

**The energy framework fixes it.** In L²/H¹, advection by a divergence-free field is skew-adjoint, ⟨(ū·∇)h, h⟩ = 0. So it drops out of the coercivity estimate entirely. Write L = L₁ + L₂, with

    L₁ h = −(1/Re)Δh + P[(ū·∇)h] + P[S₊ h]
    L₂ h = −P[S₋ h]

where S = sym ∇ū = S₊ − S₋ is split into its positive and negative parts.

**What is left to beat.** Only the non-skew zeroth-order term P[(h·∇)ū] competes with viscosity. On modes |k| > K:

    ⟨L h, h⟩ ≥ (K²/Re − ‖S₋‖_∞) ‖h‖²

So the tail is coercive once K² > Re·‖S₋‖_∞. With ‖S₋‖_∞ ≈ 3 at Re = 400, that gives K ≈ 35. The finite part is all modes with |k| < K:

- about 7×10³ symmetric Fourier modes, 2 independent components each (divergence-free), so roughly 1.4×10⁴ unknowns;
- consistent with prediction **W3** (≤ 2×10⁴).

**Lineage (R2: imported, not invented).**
- The coercive + compact split: Hou–Wang–Yang (arXiv:2509.25116) and Chen–Hou.
- Fixed-point inclusion in Hilbert space: Nakao–Plum–Watanabe.
- The skew-symmetry of advection: the classical energy method (Orr 1907, Serrin).

## 2. Problem setting for the proof

- **Unknown:** u = ū + w, with w in the closed subspace H of H¹ (periodic, period-4 symmetric extension in y) that is
  - divergence-free,
  - invariant under {wall, s1, s2},
  - mean-zero.

  The wall symmetry makes the free-slip conditions exact. Every element of H satisfies them.
- **Equation:** F(u) = P[(u·∇)u] − (1/Re)Δu − P f = 0. Pressure is removed by the Leray projector P, a Fourier multiplier of norm 1 on L².
- **Fixed-point form** (as in HWY §3):

      L w = −E − N(w),   E = F(ū),   N(w) = P[(w·∇)w].

  - ‖E‖_{L²} is computable exactly from the Fourier coefficients of ū. With a band-limited ū, the residual is band-limited, so there is no quadrature error.
  - |⟨N(w), w'⟩| ≤ K₄ ‖w‖²_{H¹} ‖w'‖_{H¹}, with an explicit periodic Sobolev constant.
- **Inverting L:**
  - L₁ is coercive on H. Its constant is computable from min(viscous floor, strain bounds) on the tail, plus a verified eigenvalue bound on the finite part.
  - L₂ has finite rank once S₋ is approximated, or it is handled by the HWY finite-rank approximation with explicit error.
  - Alternative (Nakao–Plum): Schur-complement inverse with the finite block of size about 1.4×10⁴ inverted in interval arithmetic, and the tail bounded by coercivity.
- **Conclusion:** a Schauder (or Banach) fixed point in the ball ‖w‖_{H¹} ≤ r*, where r* solves the usual quadratic. Nontriviality follows from r* ≪ ‖ū − laminar‖_{H¹}.
- **Re_G corollary:** the equilibrium is not the laminar state, so the laminar flow is not globally attracting at this Re. That gives Re_G ≤ Re.

## 3. What needs a human mathematician

1. The coercivity lemma on H, with explicit constants, including the symmetric-extension bookkeeping.
2. The periodic Sobolev / Ladyzhenskaya constant K₄ on the anisotropic torus Lx × 4 × Lz.
3. The finite-rank error bound (HWY Lemma 3 analogue).
4. Identification: the H¹ fixed point is a smooth classical solution with free-slip walls (elliptic bootstrap).

## 4. Order of work

1. IX-1: find ū in floating point; refine to residual ≤ 1e−12 at a resolution where the coefficients have decayed to ≤ 1e−14 (prediction W2).
2. Floating-point dry run of every bound: coercivity margin, ‖L⁻¹‖ estimate, residual, Newton–Kantorovich discriminant. **Kill criterion K2 gets checked here first, cheaply.**
3. Interval arithmetic (Arb via python-flint) for the finite part: residual, Gram matrices, the verified LDLᵀ / eigenvalue bound. The rented machine is used here if the finite block is above about 10⁴.
4. Write-up of the analytic lemmas for human checking.
