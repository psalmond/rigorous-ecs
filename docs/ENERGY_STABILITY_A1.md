# Step A1: the energy-stability threshold of the box (plan and estimates)

Written 2026-11-19 before the computation (amendment 21). Results are appended at the end.
**Independent of Theorem 1 and of the `cap/` code.** Status of everything here: written and computed by an AI system, not human-reviewed.

## 1. Statement to be verified

Waleffe flow in Ω = [0, Lx) × (−1, 1) × [0, Lz), Lx = 2π/α, Lz = 2π/γ, free-slip walls, laminar flow U_lam = √2 sin(πy/2) e_x. For a perturbation w of U_lam (divergence-free, free-slip, periodic, any symmetry, zero mean) the energy equation is

    d/dt ½‖w‖² = −(w, S w) − Re⁻¹ ‖∇w‖²,    (w, S w) = ∫ U′(y) u v dx,   U′ = (√2π/2) cos(πy/2).

The wall terms vanish for free-slip fields. The mean of u and of w over Ω is conserved (no wall stress, same force), so "all perturbations" means zero-mean ones; a constant field drops out of both sides.

    λ_max = sup_w −(w, S w)/‖∇w‖²,     Re_E = 1/λ_max.

If Re < Re_E then d/dt ‖w‖² ≤ −2(Re⁻¹ − λ_max) k₀² ‖w‖² with k₀ the smallest wavenumber of the box, so the laminar flow attracts every initial condition: **Re_E ≤ Re_G**. Weak (Leray–Hopf) solutions satisfy the energy inequality, which is enough.

Goal: an enclosure λ_lo ≤ λ_max ≤ λ*.

## 2. Coordinates

θ = π(y + 1)/2 ∈ (0, π). Free-slip fields are exactly

    u = Σ_{n≥0} u_n cos nθ · E,   w = Σ_{n≥0} w_n cos nθ · E,   v = Σ_{n≥1} v_n sin nθ · E,   E = exp(i(a x + b z)),

summed over a = αm, b = γl. Complex fields are allowed: the forms are Hermitian with real kernels, so the supremum over complex fields equals that over real ones. Different (m, l) are orthogonal in both forms because U′ depends on y only, so the problem splits into blocks.

Per unit horizontal area, with U₀ = √2 u₀, W₀ = √2 w₀:

    ‖w‖²  = |U₀|² + |W₀|² + Σ_{n≥1} |w_n|²,       |w_n|² := |u_n|² + |v_n|² + |w_n|²
    ‖∇w‖² = k_h²(|U₀|² + |W₀|²) + Σ_{n≥1} κ_n² |w_n|²,     k_h² = a² + b²,  κ_n² = k_h² + (nπ/2)²
    (w, S w) = s · Re[ √2 U₀ v̄₁ + Σ_{n≥1} (u_n v̄_{n+1} − u_{n+1} v̄_n) ],     s = √2π/4.

The last line uses U′ = (√2π/2) sin θ and ∫₀^π sin θ sin pθ cos nθ dθ = π/2 (n = 0, p = 1), π/4 (p = n + 1, n ≥ 1), −π/4 (p = n − 1, n ≥ 2), 0 otherwise. So the form couples wall-normal index n only to n ± 1, and it has no diagonal.

Divergence: a U₀ + b W₀ = 0, and i a u_n + i b w_n + (nπ/2) v_n = 0 for n ≥ 1.

## 3. The bound

**Blocks that need no computation.** S has eigenvalues ±U′/2 and 0, so |(w, S w)| ≤ s‖w‖². In block (m, l), ‖∇w‖² ≥ k_h²‖w‖². Hence λ*‖∇w‖² + (w, S w) ≥ 0 whenever λ* k_h² ≥ s. In block (0, 0) divergence gives v = 0 and the form vanishes.

**Remaining blocks.** Fix M ≥ 1 and write g_n = κ_n |w_n| (g₀ = k_h |(U₀, W₀)|), so ‖∇w‖² = Σ g_n². For n ≥ 1,

    |u_n v̄_{n+1} − u_{n+1} v̄_n| ≤ |w_n| |w_{n+1}| = g_n g_{n+1}/(κ_n κ_{n+1}) ≤ (1/2s) τ_n (g_n² + g_{n+1}²),   τ_n = s/(κ_n κ_{n+1}),

and τ_n decreases in n. Splitting the form into pairs with both indices ≤ M, the pair (M, M+1), and pairs beyond,

    λ*‖∇w‖² + (w, S w) ≥ [ Q_M(w_{≤M}) − (τ_M/2) g_M² ] + Σ_{n>M} (λ* − τ_M) g_n².

So it is enough that (a) λ* ≥ τ_M, and (b) the finite Hermitian matrix T = λ* I − N_M − (τ_M/2) P_M is positive definite, where N_M is the matrix of −(w, S w) in coordinates orthonormal for ‖∇·‖² on divergence-free fields with n ≤ M, and P_M projects on layer M.

**Orthonormal divergence-free coordinates.** Put ṽ = −i v, so the constraint is real: (a, c_n, b)·(u_n, ṽ_n, w_n) = 0, c_n = nπ/2. Basis of the constraint plane: e₁ = (b, 0, −a)/k_h, e₂ = (−a c_n, k_h², −b c_n)/(k_h κ_n). With amplitudes p_n, q_n: u_n = (b p_n − a c_n q_n/κ_n)/k_h, ṽ_n = k_h q_n/κ_n. Layer 0: U₀ = b p₀/k_h. Since Re(u v̄) = Im(u conj ṽ), the form is x*·(iY)·x with Y real antisymmetric. T is checked through its real symmetric embedding [[D, ∓Y′], [±Y′, D]].

**Positive definiteness.** LDLᵀ without pivoting in Arb ball arithmetic: if every pivot is certainly positive, every leading principal minor is positive, and the matrix is positive definite (Sylvester). The entries are balls containing the exact entries, so this covers the exact matrix.

**Lower bound.** The Rayleigh quotient of any explicit vector of the truncated critical block, evaluated in Arb, is ≤ λ_max. Take the floating-point eigenvector.

Then 1/λ* ≤ Re_E ≤ 1/λ_lo.

## 4. What a reviewer must check

The four integrals of section 2; the normalisation of the n = 0 layer; the pair bound and the tail inequality of section 3; that the code `energy/energy_stability.py` builds the matrices of section 3; the Arb pivots. The code shares nothing with `cap/`.

## 5. Results (2026-11-19, sandbox, `logs/energy_stability_2026-11-19.log`, `results/energy_stability/`)

M = 24, 256-bit Arb, λ* = (Rayleigh quotient of the trial vector) × (1 + 1e-12).

| Box | Critical block | Blocks checked | Certified enclosure of Re_E |
|---|---|---|---|
| α = 0.5, γ = 2 (4π × 2 × π, the box of Theorem 1) | (m, l) = (0, ±1) | 28 (\|m\| ≤ 5, \|l\| ≤ 1) | **[7.694439987815, 7.694439987824]** |
| α = γ = 0.5 (validation, the box of arXiv:2503.04005) | (0, ±1) | 44 | [3.438725929172, 3.438725929177]; twice this is 6.8775, literature "≈ 6.88" |

**Verified statement.** For Waleffe flow in the box 4π × 2 × π, every zero-mean perturbation of the laminar flow decays monotonically in energy when Re < 7.69443998781, and at Re > 7.69443998783 there is a perturbation whose energy initially grows. Hence **Re_G ≥ 7.6944** for this box. With Theorem 1 (computer-verified, not human-reviewed): 7.6944 ≤ Re_G ≤ 250, the upper end conditional on Theorem 1.

Float survey of the other blocks, 1/λ: (1,1) 8.156; (2,1) 9.539; (3,1) 11.82; best spanwise-invariant block (3,0) 13.86. The critical mode is streamwise-invariant, as Busse's criterion gives for large domains, but the nearest oblique block is only 6% away.

Checks (`tests/test_energy.py`, `logs/test_energy_2026-11-19.log`): the three quadratic forms of random divergence-free free-slip fields agree with Gauss–Legendre quadrature to 6e-14 in six blocks, including oblique ones; the critical trial field's Rayleigh quotient by quadrature agrees with the certified value to 1.4e-14; the LDLᵀ certificate fails, as it must, at λ*(1 − 1e-10) and on a matrix with one eigenvalue −1e-9.

**What this is not.** A bracket of width 32. The lower end is the classical energy method and is not new as a method; the number for this box was not found in the literature (ledger part G). Not human-reviewed.
