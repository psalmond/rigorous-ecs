# Instability of the proved steady state: criterion, proof and plan

Written 2026-11-20 before any code (handoff v11, item 10; prior art: ledger part H). Status: analysis by an AI system, not human-reviewed. **Conditional on Theorem 1.**

## 1. Statement

Notation of the paper. ū is the approximate state, u* = ū + w* the proved solution, ‖w*‖_H ≤ r*. L = DF(ū), L* = DF(u*). A = G − μC is the N × N matrix of Lemma 3 (finite-rank identity) and R the floating-point matrix with θ ≥ ‖I − RA‖₂, θ < 1.

The linearised equation about u* in weak form is ι∂_t v + L*v = 0. It has the solution e^{σt}v₀ exactly when (L* + σι)v₀ = 0.

**Theorem 2 (criterion).** Suppose the three facts verified for Theorem 1 hold: c > 0 (Lemma 1), θ < 1, and 4C_L C_B η < 1. Suppose also c > C_B r*. If

    det R < 0,

then there are σ* > 0 and v₀ ∈ H, v₀ ≠ 0, with (DF(u*) + σ*ι)v₀ = 0. So the proved steady state is linearly unstable, with a real positive eigenvalue and an eigenfunction in the symmetry class.

The only new verified quantity is the sign of the determinant of the floating-point matrix R.

## 2. Proof

**Step 1: det A < 0.** For t ∈ [0, 1] the matrix I − t(I − RA) is invertible because θ < 1. Its determinant is continuous in t, equals 1 at t = 0 and never vanishes, so det(RA) > 0. Hence det A and det R have the same sign.

**Step 2: a two-parameter family.** Put P = L* − L, that is Pv = B(w*, v) + B(v, w*). By the lemma on C_B, ‖P‖_{H→H*} ≤ 2C_B r*, and ⟨Pv, v⟩ = ((v·∇)w*, v) ≥ −C_B r* ‖v‖²_H because ((w*·∇)v, v) = 0. For σ ≥ 0 and t ∈ [0, 1] let

    M_{σ,t} = L_μ + σι + tP,      so that      L + tP + σι = M_{σ,t} − μ ι Π_N .

M_{σ,t} is bounded and coercive: ⟨M_{σ,t}v, v⟩ ≥ c′‖v‖²_H + σ‖v‖²_{L²} with c′ = c − C_B r* > 0. So it is invertible with inverse bounded by 1/c′ (Lax–Milgram). Define

    C(σ,t)_ij = (φ_i, M_{σ,t}⁻¹ ι φ_j),      A(σ,t) = G − μ C(σ,t),      d(σ,t) = det A(σ,t).

A(0,0) is the matrix A of the paper.

**Step 3: the finite-rank identity in both directions.** For every (σ, t): L + tP + σι is invertible if and only if A(σ,t) is.
- If A(σ,t) is invertible, the proof of Lemma 3 applies word for word with M_{σ,t} in place of L_μ.
- If A(σ,t)p = 0 with p ≠ 0, put w = μ Σ_j p_j x_j with x_j = M_{σ,t}⁻¹ιφ_j. Then (φ_i, w) = μ(Cp)_i = (Gp)_i, so Π_N w = Σ_j p_j φ_j, which is not zero because G is a Gram matrix of a basis. Hence w ≠ 0, and M_{σ,t}w = μ Σ_j p_j ιφ_j = μ ι Π_N w, that is (L + tP + σι)w = 0.

**Step 4: continuity.** M_a⁻¹ − M_b⁻¹ = M_a⁻¹(M_b − M_a)M_b⁻¹, the inverses are bounded by 1/c′, and M_b − M_a = (σ_b − σ_a)ι + (t_b − t_a)P is small in H → H* when (σ_b, t_b) is close to (σ_a, t_a). So C(σ,t), and with it d(σ,t), is continuous on [0, ∞) × [0, 1].

**Step 5: from ū to u* at σ = 0.** L + tP = L(I + tL⁻¹P) and ‖L⁻¹P‖ ≤ C_L · 2C_B r* < 1, because the fixed-point theorem gives r* < 1/(2C_L C_B). So L + tP is invertible for every t ∈ [0, 1], hence d(0,t) ≠ 0 there by Step 3, and by continuity d(0,1) has the sign of d(0,0) = det A < 0.

**Step 6: large σ at t = 1.** Let x = M_{σ,1}⁻¹ιφ_j. Testing with x: c′‖x‖²_H + σ‖x‖²_{L²} ≤ (φ_j, x) ≤ ‖φ_j‖_{L²}‖x‖_{L²}, so ‖x‖_{L²} ≤ ‖φ_j‖_{L²}/σ and |C(σ,1)_ij| ≤ ‖φ_i‖‖φ_j‖/σ. So C(σ,1) → 0 and d(σ,1) → det G > 0 as σ → ∞.

**Step 7.** d(·,1) is continuous on [0, ∞), negative at 0 and positive for large σ. It vanishes at some σ* > 0. By Step 3, L + P + σ*ι = DF(u*) + σ*ι has a nontrivial kernel. ∎

## 3. What the criterion does and does not give

- It gives: existence of one real eigenvalue σ* > 0 of the linearisation at the exact solution, with eigenfunction in H. An eigenfunction in H is an eigenfunction of the full problem, so the state is unstable to perturbations of any symmetry.
- A trivial upper bound: testing the eigen-equation with v₀ gives σ*‖v₀‖² ≤ s₋‖v₀‖² − (1/Re − C_B r*)‖v₀‖²_H, hence σ* ≤ s₋ − k₀²(1/Re − C_B r*), with k₀ the smallest wavenumber of H. No lower bound on σ*.
- It does **not** give the number of unstable eigenvalues (numerically 5 in H), and it is blind to complex pairs. If det R > 0 the number of real positive eigenvalues is even, possibly zero, and nothing follows.
- Nonlinear instability is expected to follow from linear instability by the standard theory of semilinear parabolic equations (stated so in arXiv:2603.27198 with a reference to Henry's book; not checked at that source). It is not claimed here.
- That the number of real positive eigenvalues, counted with algebraic multiplicity, is odd would need the multiplicity theory of the determinant d. Not claimed.

## 4. The verified sign of det R

R is an exact matrix of doubles. Compute in floating point a pivoted factorisation ΠR ≈ L̂Û, an exactly unit-lower-triangular X_L ≈ L̂⁻¹ and an exactly upper-triangular X_U ≈ Û⁻¹. Enclose E = X_L(ΠR)X_U − I with the same rigorous matrix products as the rest of the proof. If ‖E‖_∞ < 1 then det(X_L)·det(ΠR)·det(X_U) = det(I + E) > 0, and since det X_L = 1 and det X_U is the product of its diagonal,

    sign det R = sign(Π) · ∏_i sign (X_U)_ii .

The parity of the permutation and the signs of the diagonal are exact. If ‖E‖_∞ < 1 cannot be shown the routine reports "not verified"; it never guesses. A failure of this step does not affect Theorem 1.

## 5. Why this needs one more run

The sign needs R, which exists only inside a run (4,640² doubles; not in the results packs). So: add the step to stage 6, test it at small scale, and run the pipeline once more. The Re = 224 target (prepared, not yet run) would deliver existence and instability at 224 together; a re-run at 250 would deliver instability of the state of Theorem 1.

## 6. Tests before any cloud time (registered in amendment 25)

1. The sign routine against exact rational determinants on random matrices, including permutations and ill-conditioned cases: never a wrong sign.
2. Float evidence at Re = 250 and 224 on a Galerkin band: the unstable spectrum, the sign of the determinant of the Galerkin matrix of L, and a float emulation of det(G − μC) on that band.
3. Positive control, rigorous: the pipeline's self-test (perturbed laminar flow at Re = 10, stable) must give det R > 0.
4. Negative control, rigorous, if one can be found at sandbox size: a base flow whose Galerkin operator has an odd number of real positive eigenvalues must give det R < 0. Theorem 2's Steps 1, 3, 6 and 7 with t = 0 do not need the base flow to be a solution.
5. The existing numbers of the pipeline (self-test; stage 1 at Re = 250) must not change.

## 6a. Results of these tests (2026-11-20; scores in amendment 26)

1. Sign routine: 354 of 360 random cases verified, none wrong, 6 reported "not verified".
2. Float evidence, band (8,20,10). Re = 250: five unstable eigenvalues, 0.0573 ± 0.3014i, **0.0357**, 0.0157 ± 0.9925i; determinant of the Galerkin matrix negative; emulated det(G − μC) negative. Re = 224: five, 0.0560 ± 0.2704i, **0.0247**, 0.0185 ± 0.9102i; both signs negative. The nearly singular direction of L is a *stable* real eigenvalue (−0.0127 at 250, −0.0065 at 224).
3. Positive control: self-test gives a verified +1.
4. Negative control, full rigorous chain: U = √2 sin(3πy/2) e_x at Re = 30, solve band (21,26,5), N = 780: ‖I − RA‖ ≤ 4.8e-7, **verified sign −1**; float spectrum on the same band: 7 unstable eigenvalues, one real (+0.0550). A first attempt on band (21,16,5) could not verify the inverse (column errors too large) and is kept as a failed run. Second control, the same flow at Re = 25, band (20,26,5), N = 586: verified sign **+1**; float: 2 unstable eigenvalues, a complex pair. The flow is unstable and the criterion is silent, as it must be.
5. Self-test numbers and stage 1 and 2 at Re = 250: unchanged.

**Not yet done: the sign for the state of Theorem 1.** It needs a run of the pipeline on the 128 GB machine (section 5).

## 6b. First application to a proved state (cloud run of 2026-11-25, Re = 224)

Verified sign of det(G − μC): **−1**, with ‖X_L Π R X_U − I‖_∞ ≤ 7.04e-6. θ ≤ 1.593e-3, 4C_LC_Bη ≤ 0.1226, c = 8.950e-4 against C_B r* = 2.80e-8. All hypotheses of Theorem 2 hold, so the steady state proved at Re = 224 has a real positive eigenvalue (`docs/RESULTS_A2_targetRe224.md`, Theorem 4). The self-test of the same run gave +1 for the stable laminar flow. Float spectrum of this state: five unstable eigenvalues, one real (+0.0247).

Status: computer-verified in one run; the proof in section 2 has not been audited or read by a person. The sign for the state of Theorem 1 (Re = 250) is still not evaluated.

## 7. What a reviewer must check

Steps 1 to 7; the converse direction of the finite-rank identity; the coercivity of M_{σ,t}; the sign routine of section 4 and its code (`cap/verify.py: det_sign`).
