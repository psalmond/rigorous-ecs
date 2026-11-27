# Result of the Re = 224 cloud run (2026-11-25)

Filed 2026-11-26. Files: `results/targetRe224_run_2026-11-25/` (log, `result.json`, column certificates, hashes). Scores: amendment 27 of `docs/PREDICTIONS_STAGEIX.md`.

**Status of everything on this page: computer-verified in one run. Not human-reviewed. No independent implementation.** An AI wrote the code and the analysis and read the output; that finds errors, it does not certify.

## What the run proves, if the analysis and the code are right

**Theorem 3 (existence at Re = 224).** Waleffe flow at Re = 224 in the box 4π × 2 × π has a steady weak solution u* in the symmetry class H with ‖u* − ū‖_H ≤ 5.58e-8, where ū is the state in `results/cap_targetRe224/psi1.npy` (sha256 f3b219fd…b88e). It is the only solution within 1.7066e-6 of ū. Its H-distance from the laminar flow is at least 15.27. Hence **Re_G ≤ 224** for this flow and box, and with the energy-stability bound **7.6944 ≤ Re_G ≤ 224**.

**Theorem 4 (instability of that state).** There are σ* > 0 and v₀ ≠ 0 in H with (DF(u*) + σ*ι)v₀ = 0: the linearisation about u* has a real positive eigenvalue with an eigenfunction in the symmetry class. This is Theorem 2 of `docs/INSTABILITY_PLAN.md` (the criterion) applied to the run: det(G − μC) < 0 verified, and c > C_B r*.

Theorem 4 rests on a criterion whose proof was written on 2026-11-20 and has had no cold audit and no human reader. It is the least-checked statement in the programme. What supports it besides the proof: two rigorous controls on parallel flows (sign −1 where the float spectrum has one real positive eigenvalue, +1 where it has none), the self-test of this run (+1 for the stable laminar flow), and the float spectrum of this state (five unstable eigenvalues, one real, +0.0247).

Limits, unchanged: nothing is proved about the number of unstable directions (float: five), about complex eigenvalues, about perturbations outside the symmetry class, about the branch below Re = 224, or about no-slip walls. Do not call the state an edge state.

## The numbers

| Quantity | Value | Run 2 at Re = 250, for comparison |
|---|---|---|
| Machine | 16 cores, 132 GB, Ubuntu 24.04, Python 3.12.3, numpy 2.5.3, python-flint 0.9.0 | 16 cores |
| State band; solve band | (13,28,18); (48,35,24), 84,366 functions | same |
| δ = ‖F(ū)‖_H* (256-bit Arb) | ≤ 2.4483e-11 | 2.2556e-11 |
| s₋; μ; K_N; N | ≤ 1.162534; 1.162535; 18.0473; 3,905 | 1.164980; 19.0860; 4,640 |
| c; 1/c | 8.94999e-4; 1117.3 | 8.019e-4 |
| Column certificates (relative, max) | 7.3e-5 and 2.2e-4 | 9.8e-5 (pilot) |
| θ = ‖I − RA‖₂ | ≤ 1.593e-3 (computed part 1.591e-3, column errors 1.19e-6) | 5.08e-4 |
| ‖K‖ | ≤ 37.10 | 9.03 |
| C_L | ≤ 1.128786e6 (1.50 × float) | 2.326628e5 (1.21 ×) |
| η (Arb residual) | ≤ 5.4028e-8 = 2207 δ | 5.7224e-9 = 254 δ |
| of which ‖L_μ⁻¹E‖ | ≤ 5.176e-9 | 5.536e-9 |
| of which μ‖XKq‖ | ≤ 4.885e-8 | 1.868e-10 |
| 4·C_L·C_B·η | ≤ 0.12263 < 1 | 2.677e-3 |
| r*; uniqueness radius | ≤ 5.5795e-8; ≥ 1.70665e-6 | 5.726e-9; 8.545e-6 |
| η and test value with the double-precision residual | 6.309e-6; 14.32 (does not close, as forecast) | 1.368e-6; 0.640 |
| sign det(G − μC) | −1, verified: ‖X_L Π R X_U − I‖_∞ ≤ 7.04e-6 | not evaluated |
| c against C_B r* | 8.95e-4 against 2.80e-8 | |
| Wall time; peak memory of the parent | 9.49 h (certification 7.92 h); 86.7 GB | 13.42 h; 92 GB |

## Checks made on the returned files (sandbox, 2026-11-26)

1. The state files in the archive are byte-identical to `results/cap_targetRe224/` in the repository; the hash of `psi1.npy` is the registered one. Stage 1 and 2 numbers equal the sandbox numbers registered in amendment 24.
2. The self-test numbers equal the earlier ones (C_L ≤ 4.507892e+01, η ≤ 1.2976e-04) and give a verified +1.
3. From the stored numbers, recomputed in 200-bit Arb: c = 1/Re − s₋/K_N²; 4·C_L·C_B·η = 0.1226216 < 1; r* = 5.579479e-8; r₊ = 1.706651e-6; r* < 1/(2C_LC_B) = 8.81e-7; c/(C_B r*) = 3.19e4; C_L − (1/c + μ m₁) = 9.79e3 ≥ 0; the l² norms of the stored certificates equal the logged ones.

This re-does the last step of the arithmetic only. It is not a second verification: the matrices are not in the archive.

## What did not go as forecast

**η was forecast at 7.6e-9 with a pass criterion of 2e-8. It is 5.40e-8.** So R3-η and R3-FP failed (test value 0.123 against a criterion of 0.06; r* 5.58e-8 against 2.1e-8). The proof closes all the same, with a factor 8 to spare instead of the forecast 50.

Where the forecast went wrong: the part of η that comes through the finite-rank correction, μ‖XKq‖, is 4.885e-8. At Re = 250 it was 1.868e-10, 3% of η, and I let it grow like g² (a factor 15). It grew by a factor 261. The exponent was a guess fitted to one point. The other part, ‖L_μ⁻¹E‖, came out as forecast (5.2e-9 against Re·δ = 5.5e-9), and so did C_L (1.13e6 against 1.28e6).

The sentence in `docs/A2_TARGET_Re224.md`, "η is about Re·δ and hardly grows toward the fold", is therefore wrong at Re = 224: there the fold part is 90% of η.

Cause: not diagnosed. The term is the component of the residual along the nearly singular direction, amplified by K. It can be measured in floating point in the sandbox before a run (solve L z = E on a small band); the forecast should have used that instead of a scaling law.

Consequence for going lower: a target nearer the fold (223.15 from the continuation) would need this term measured first. With C_L and this term both growing, the factor 8 would not last far.

## A rounding defect found while checking (finding F10)

`cap/scale.py: coercivity` returns `c = float(c_arb.lower())` and documents it as a lower bound. In a proof run the Arb working precision is 80 bits at that point (`cap/sobolev.py: lattice_Z` sets it and does not restore it), and then the conversion to a double rounds to nearest, so the double can lie above the true value. It does, in both runs: by 1.9e-17 relative here and by 2.2e-17 relative in run 2 at Re = 250 (true value recomputed at 400 bits).

Where the double is used as a divisor, and what covers it:

| Use | Covered by |
|---|---|
| column certificates ε_j, ε′_j = ‖ρ_j‖_H* / c (`_cert`) | the factor (1 + 8u) on the squared norm, that is 4u on the norm. Needed, to first order: 1u for its two products, 1u for the square root, 1u for the division, 0.2u for c. Total 3.2u. Covered in these runs, with 0.8u to spare, not by design |
| ‖L_μ⁻¹E‖ ≤ ‖z̃‖ + ρ_E/c and δ/c | the factor 1 + 1e-12 on ρ_E and on η |
| C_L | not affected: it uses the ball 1/c_arb |
| instability condition c > C_B r* | margin 3.2e4 |

So no inequality of Theorems 1, 3 or 4 fails on this account, by my first-order accounting, which is not machine-checked. But the code did not do what its comment says, and the cold audit of 2026-11-19 missed it. Corrected after this filing, in a separate commit: the double is moved one step toward zero. The paper's description of the rounding model needs a sentence on this in version 3.

## Not recorded by the run

The results archive carries no hash of the source that was run. From the commit after this filing `run.sh pack` adds `run/<target>/SOURCE.txt` (git commit and file hashes).
