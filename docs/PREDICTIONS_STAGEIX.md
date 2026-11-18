# Stage IX: registered predictions and kill criteria

Registered 2026-10-21, **before any run**. The hash of this file goes into `logs/REGISTRATION.log`.

## Predictions

- **W1.** Our Waleffe-flow solver finds a lower/upper equilibrium pair born in a saddle-node at Re = O(100).
- **W2.** At a lower-branch point with Re ≥ 1.3 × Re_SN, Fourier coefficients decay geometrically. Truncation ≤ 24 modes per direction gives a residual ≤ 1e−10.
- **W3.** After symmetry reduction, the CAP closes with ≤ 2×10⁴ unknowns. Dense approximate inverse ≤ 4 GB in float64.
- **W4.** The lower branch has exactly 1 unstable eigenvalue within its symmetry subspace (the edge-state property).
- **P1.** Our PCF solver reproduces EQ1 at Re = 400 (W03 cell). Energy and dissipation match published values to ≤ 1e−6 relative at resolution 32×35×32 or equivalent.
- **P2.** A PCF CAP needs ≤ 5×10⁴ unknowns after symmetry reduction at a lower-branch Re in [150, 400].

## Kill criteria

- **K1.** Prior art or an announcement appears. Then stop or pivot.
- **K2.** The Waleffe CAP doesn't close within 3 sessions plus 1 rented-machine session.
- **K3.** The PCF CAP needs a dense inverse larger than 128 GB, and no structured or block approximation closes.
- **K4.** The analytic tail estimates aren't checkable by a human mathematician within the project.

## Amendments

(Any change to a prediction is appended here with its date and reason, before the run it affects.)

### Amendment 1 (2026-10-21, session 25): refinement predictions for the IX-1 equilibrium

Added, not changed. Registered while ls_switch.py is continuing the 3D branch; the last point seen before registration is noted in the registration log. No refinement run had started.

- **R1 (branch topology; weak, ~60 %).** The subcritical 3D branch from the pitchfork at ε_c* = 0.00361906 (α = 0.5, γ = 2, Re = 600) reaches ε = 0 with ε monotonically decreasing (no fold) at 32×64×24, a = 0.6.
- **R2 (wall-normal resolution).** The ε = 0 state, interpolated Ny 64 → 96 and re-converged, changes E′ and D/D_lam by ≤ 1e−6 relative and E3d by ≤ 1e−5 relative. Newton needs ≤ 4 iterations.
- **R3 (spanwise and streamwise resolution).** Nz 24 → 32 and Nx 32 → 48, separately: E′ and D/D_lam change by ≤ 1e−5 and E3d by ≤ 1e−4 (looser, because the dealiasing cutoffs are only 7 and 10 modes).
- **R4.** W4 applies unchanged: once found and refined, the ε = 0 state has exactly 1 unstable eigenvalue in the symmetric subspace.
- **Failure handling.** If R2 or R3 fails, the state is reported as unresolved and the grid is increased (rented machine if needed). No claim is made from a failed refinement.

### Amendment 2 (2026-10-21, session 25): after R3 (Nz) was scored

- **R3 outcome, recorded before any further run.** For Nz 24 → 32 the relative changes were E′ 7.78e−5, D 5.19e−5 and E3d 3.02e−5. **FAIL** for E′ and D (predicted ≤ 1e−5); pass for E3d (≤ 1e−4). The state persists: Newton took 2 iterations, residual 8e−13, |Δx|/|x| = 8.2e−5.
- **R3b (new).** For Nz 32 → 40, from the Nz = 32 state, the relative changes in E′, D and E3d are each ≤ 3e−6. The basis: the z-spectrum at Nz = 32 decays to 2.3e−8, i.e. 6 decades.
- **R2 (unchanged)** is tested from the 32×64×24 state (Ny 64 → 96). The memory limit (7 GB) does not allow Ny = 96 at Nz = 32 here.
- **R3-x (unchanged R3 for Nx 32 → 48)** is tested from the 32×64×32 state.

### Amendment 3 (2026-10-21, session 25): R2 scored; R2b registered

- **R3b outcome.** For Nz 32 → 40 the relative changes were E′ 1.52e−6, D 1.01e−6 and E3d 7.1e−7. **PASS** (≤ 3e−6).
- **R2 outcome.** For Ny 64 → 96 at 32×·×24 the relative changes were E′ 1.01e−4, D 6.73e−5 and E3d 4.55e−5. **FAIL** (predicted ≤ 1e−6 for E′ and D, ≤ 1e−5 for E3d). The state persists (Newton 2 its, |G| 3.8e−13).
  - Observation: the interpolation residual was 1.1e−6 but the state moved 5.2e−5. Truncation errors are amplified by roughly 10³–10⁴, consistent with lift-up non-normality.
  - Hence spectral decay of the coefficients overstates the accuracy of the invariants by that factor.
- **R2b (new).** For Ny 96 → 128 at 32×·×24 the relative changes in E′, D and E3d are each ≤ 2e−6. The basis: the s-spectrum at Ny = 96 decays to about 1e−10, against about 1e−7 at Ny = 64, so ×1e−3 better input with similar amplification.
  - Run with a single-precision streak preconditioner, which affects only the GMRES rate; GMRES is right-preconditioned, so the true residual is in double.

### Amendment 4 (2026-10-21, session 25): scores

- **R2b.** For Ny 96 → 128 the relative changes were E′ 5.20e−10, D 3.46e−10 and E3d 2.33e−10. **PASS** (≤ 2e−6).
- **R3-x.** For Nx 32 → 48 (from 32×64×32) the relative changes were E′ 7.67e−10, D 5.08e−10 and E3d 3.45e−10. **PASS** (≤ 1e−5 / 1e−4).
- **Summary.** The ε = 0 state persists under refinement in every direction. Resolution requirements: Nx ≥ 32, Ny ≥ 96 (a = 0.6), Nz ≥ 32 (≥ 40 for 1e−8).

### Amendment 5 (2026-10-22, session 25): W4 scored

- **W4 outcome.** For the ε = 0 equilibrium (32×64×32; time-stepper Arnoldi, T = 4, dt = 0.04, 10 eigenvalues, all residuals ≤ 7e−10), the rightmost eigenvalues in the symmetric subspace are:
  - +0.063336 ± 0.367589i;
  - +0.034835;
  - +0.013180 ± 1.154981i;
  - −0.004465 ± 0.001464i; −0.021523 ± 0.018060i; −0.028589.
- **5 unstable** (2 complex pairs and 1 real). **FAIL** (predicted exactly 1).
- The count is complete: every eigenvalue with |e^{λT}| > 0.892 was computed.
- This state is not the edge state. Its two leading pairs resemble the 2D streak instabilities it bifurcated from (the 2D base had +0.070 ± 0.29i).
- W4 as worded refers to "the lower branch". That branch has not yet been identified; this state may lie on a different family.

### Amendment 6 (2026-10-22, session 25): W1 made specific for this family (registered before the run)

- **W1a.** Continued downward in Re at ε = 0 (32×64×32, a = 0.6, same box), the equilibrium of section 6 of RESULTS_IX1 reaches a saddle-node at Re_SN ∈ [120, 500]. The literature value for this box, from the reduced model, is a lower-branch saddle-node near Re ≈ 136. Our state has 5 unstable directions and may belong to a different family, hence the wide interval.
- **W1b.** Beyond the fold the branch returns toward higher Re with E3d smaller than on the side we started from. That is, our state is the upper (higher-E3d) member of the pair. Confidence ~55 %.
- **Failure handling.** If no fold appears down to Re = 80, W1a fails. If the solver loses the branch (corrector failure with ds < 1e−5), that is reported as such, not as a fold.

### Amendment 7 (2026-10-22, session 25): W1a / W1b scored

- **W1a outcome.** The ε = 0 equilibrium, continued downward in Re (32×64×32, a = 0.6), reaches a **saddle-node at Re_SN = 223.151**.
  - Location from a cubic fit of Re(E′) through 6 points around the turn, residual 1.5e−4; the quadratic fit gives 223.1505.
  - The fold was detected by a sign change of dRe/ds (−14 → +59) between Re 223.157 and 223.307.
  - **PASS** (registered [120, 500]).
  - Grid caveat: at Ny = 64 the invariants carry about 1e−4 relative error, so Re_SN is provisional pending confirmation on Ny = 96.
- **W1b outcome.** Beyond the fold the branch returns to higher Re with **larger** E3d (2.558e−3 at the fold, 2.580e−3 at Re 223.54 on the far side) and larger E′. **FAIL**: the starting state is the lower-E3d member of the pair, not the upper.
- **Context.** The literature value for this box, from the reduced model's lower-branch saddle-node, is ~136. Ours (223) differs, consistent with a different family (our state has 5 unstable directions).

### Amendment 8 (2026-10-22, session 25): registered before any eigen-analysis of EQ2

EQ2 is the other member of the saddle-node pair, continued round the fold at Re_SN ≈ 223.15 back up to Re = 600 (32×64×32).
- **W5.** EQ2 has **4 or 6** unstable directions in the symmetric subspace. Basis: at a generic saddle-node exactly one real eigenvalue crosses zero, and EQ1 has 5. Confidence 85 %; the residual risk is further crossings along the 380-unit Re path on each side.
- **W5b (weak, 55 %).** It is 6, i.e. the higher-E′ member is the more unstable one.

### Amendment 9 (2026-10-22, session 25): W5 scored; EQ2 refinement predictions registered

- **W5 outcome.** For EQ2 (32×64×32; time-stepper Arnoldi, T = 4, dt = 0.04, 12 eigenvalues, residuals ≤ 6e−10, complete above |μ| = 0.944) the unstable eigenvalues in the symmetric subspace are:
  - +0.099605 (real);
  - +0.065438 ± 0.156026i;
  - +0.045385 ± 0.567993i;
  - +0.016702 ± 0.018013i.
  
  That is **7 unstable**: **FAIL** (predicted 4 or 6). W5b (6) also fails.
- **Finding from the failure.**
  - The parity of the number of real positive eigenvalues (= the Leray–Schauder index of the steady problem) must flip at each simple fold. EQ1 and EQ2 both have exactly 1 real positive eigenvalue, so the parity did not flip.
  - Hence an odd number of further real zero-crossings (steady bifurcation points) lies on the path EQ1 → fold → EQ2.
  - EQ2 has a real eigenvalue near zero (−0.002518), so it may be close to one.
- **R-EQ2-y.** EQ2 refined Ny 64 → 96 (32×·×32): relative change in E′ and D ≤ 2e−4, in E3d ≤ 1e−4. Basis: EQ1's change was 1e−4; EQ2 is sharper (its s-spectrum zig-zags at about 2e−7).
- **R-EQ2-z.** EQ2 refined Nz 32 → 40 (32×64×·): relative changes ≤ 1e−5. Basis: EQ1 gave 1.5e−6; EQ2's z-tail at the cutoff is about 3e−7, so roughly ×5.

### Amendment 10 (2026-10-22, session 25): EQ2 refinement scored; R-EQ2-z2 registered

- **R-EQ2-y.** Ny 64 → 96 at Nz = 32: relative changes E′ 1.44e−6, D 3.44e−6, E3d 8.3e−7. **PASS.**
- **R-EQ2-z.** Nz 32 → 40 at Ny = 64: relative changes E′ 2.27e−5, D 5.52e−5, E3d 3.43e−5. **FAIL** (predicted ≤ 1e−5). The state persists (Newton converged in 3 iterations to 6e−15).
- **R-EQ2-z2 (new).** Nz 40 → 48 at Ny = 64: every relative change ≤ 3e−6. Basis: the z-spectrum at Nz = 40 decays to 1.4e−8, and the step 32 → 40 gave ~5e−5. The EQ1 analogue improved about 50× per step.

### Amendment 11 (2026-10-22, session 25): score

- **R-EQ2-z2.** Nz 40 → 48: relative changes E′ 7.3e−8, D 1.8e−7, E3d 1.1e−7. **PASS** (≤ 3e−6).

### Amendment 12 (2026-10-22, session 25c): CAP target A — scores and new registrations

**Scores (process note).**
- **Laminar gates S4 / S4b.** The acceptance criteria were written in the script docstring before the run, but not registered here. Both pass (docs/CAP_GATES.md). They are recorded as unregistered gates.
- **NK budget for target A.** I had said C_L < ~1.0e4 was needed at δ = 4.75e-9. The measured float ‖L⁻¹‖ is 1.92e5, so **NK would FAIL at the current δ.** This was a budget statement, not a registered prediction; recorded here so it is not lost.

**New registrations, before any run:**
- **CA-δ.** Target A, Newton-polished on a uniform grid of 48×80×64 (or larger): rigorous δ ≤ 1e-12. Basis: band-edge shell decay of about 4.5×/shell in z and 7×/shell in x. Extrapolation gives about 1–2e-13.
- **CA-L.** The float ‖L⁻¹‖_{H*→H} for that refined state lies within 2% of 1.92e5. Basis: the band-convergence study changed by < 2e-5.
- **CA-CL.** The verified C_L from the fast 2-norm route is ≤ 2.0 × the float ‖L⁻¹‖. Basis: ratios on the laminar gates were 1.53 (2-norm route, Re = 10) and 1.82 (Frobenius route, Re = 40).
- **CA-NK.** With CA-δ, CA-L and CA-CL, NK closes for target A with 4C_L²C_Bδ ≤ 0.1.

### Amendment 13 (2026-11-14, session 26): review measurements recorded; registrations for the proof-basis polish and the cloud run

**Process note (unregistered measurements, 2026-11-13 review).** Recorded so they are not lost; none was registered beforehand.
- Float η = ‖L⁻¹E‖_H at target A (32×80×40 state): 1.114e-6 on band (8,20,17), 1.125e-6 on (10,26,16); η/δ = 238. Second singular value of L⁻¹: 3.89e3 (first: 1.92e5).
- Exact lattice counts: dim V_N ≈ 4,630 with max |m| = 38 at margin 1.25; ≈ 9,370 with max |m| = 48 at margin 2.
- Scalar proxy for column width: H-tail < 1e-4 needs |n| ≤ 31, |l| ≤ 19 at kx = 23.5; < 1e-6 needs |n| ≤ 38, |l| ≤ 23.
- One rigorous column residual at solve band (48,30,18), state band (10,26,13): 24 s, 1.4 GB on one core.
- **A wrong guess of mine, kept:** before running the proxy I estimated from critical-layer scaling that columns would need |n| ≈ 90. The proxy says about 31–38.

**Plan change (not a prediction).** The fixed-point test becomes 4·C_L·C_B·η < 1 with η ≥ ‖L⁻¹E‖_H (same contraction argument; η ≤ δ/c + μ‖X K q‖). The state is polished by Galerkin–Newton in the proof basis instead of on a 48×80×64 solver grid. CA-δ, CA-L and CA-NK of amendment 12 referred to the old plan; they are superseded and will be scored "not run". CA-CL stands.

**New registrations, before any run:**
- **CP-δ.** Target A polished by Galerkin–Newton on the proof band (13,28,18): rigorous δ ≤ 5e-11. Basis: band-edge decay of 4.5×/shell in z, 7.3×/shell in x, 5.5×/shell in y gives about 1e-11.
- **CP-it.** The polish converges (in-band Galerkin residual below 1e-13 in the H* norm) within 4 chord iterations with one Jacobian.
- **CP-s.** The perturbation bound gives a certified s₋ ≤ 1.1651 for the polished state (increase ≤ 1.5e-4 over 1.164978).
- **CP-H.** ‖ū₁ − ū₀‖_H ≤ 5e-6. Basis: η ≈ 1.1e-6 for the Newton step in a larger band.
- **CV-ε.** Cloud run, solve band (48,33,24), margin 1.25: every certified column error satisfies ε_j ≤ 1e-3·‖x̃_j‖_H, and likewise for the adjoint columns. Basis: the scalar proxy (tail about 1e-5 at |n| ≤ 33) times a loss of up to about 40 between true error and residual/c. This is the least certain registration.
- **CV-f.** At that band the verified-inverse test passes with ‖I − RA‖₂ ≤ 0.5.
- **CV-η.** Rigorous η ≤ 3000·δ.
- **CV-FP.** With CA-CL, CP-δ and CV-η: 4·C_L·C_B·η ≤ 0.1, and the proved radius is below 1e-7.
- **CV-cost.** The whole cloud run (48 vCPU, 192 GB) finishes within 24 h wall time with peak memory ≤ 150 GB.

### Amendment 14 (2026-11-14, session 26): gate criteria for the second-generation verifier, registered before the first run

- **S4 (rerun, new route `cap.scale`).** Laminar Re = 10 and Re = 40: the fixed-point test closes; certified C_L ≥ the float ‖L⁻¹‖; certified C_L no larger than the first-generation values (45.1 at Re = 10, 762 at Re = 40).
- **S5 (new).** Perturbed laminar state, ‖ū − U_lam‖_H = d = 1e-4, Re = 10. The pipeline proves "exactly one solution within r₊ of ū, lying within r*". The laminar flow is a solution at distance d, so if d < r₊ then r* ≥ d must hold; r* < d would show the η bound is unsound. Pass criteria: d < r₊, r* ≥ d, r* ≤ 3d, certified η ≥ float η.
- **S6 (new).** `tests/test_scale_basis.py`: the orbit-by-orbit basis equals the original basis bit for bit on three bands. (Already run once while writing the test: pass. Recorded as unregistered.)

### Amendment 15 (2026-11-14, session 26): scores, and one stress gate registered before its run

**Scores.**
- **CP-δ.** Rigorous δ of the polished state: 2.2606e-11. **PASS** (≤ 5e-11; my point estimate was 1e-11).
- **CP-it.** One chord iteration; in-band residual 4.75e-9 → 1.95e-17. **PASS.**
- **CP-s.** s₋ ≤ 1.164980 (increase 2.2e-6). **PASS.**
- **CP-H.** ‖ū₁ − ū₀‖_H ≤ 1.129e-6. **PASS.**
- **S4 rerun, Re = 10.** Closes; C_L ≤ 45.079 (first generation 45.1; float 29.4). **PASS.**
- **S4 rerun, Re = 40.** Closes; C_L ≤ 493.8 (first generation 762; float 419.7). **PASS.** (First-order rank-one version; rerun with the duality version recorded in CAP_GATES.md.)
- **S5, first run.** d < r₊ and r* ≥ d held (sound), certified η ≥ float η held, but **r* ≤ 3d FAILED**: r*/d = 5.49. Cause: the Lax–Milgram bound δ/c on ‖L_μ⁻¹E‖ is loose by 5× when E sits at low wavenumbers. Log: `logs/cap_gate_S5_Re10.log`.
- **S5, rerun** after bounding ‖L_μ⁻¹E‖ with a certified numerical solve: r*/d = 1.30; float η = 1.0000e-4 = d; certified η = 1.30e-4. **PASS.** Log: `logs/cap_gate_S5_Re10_run2.log` (and `_run3.log` after the duality change, same numbers).
- **S6.** Pass (as recorded).
- **CA-δ, CA-L, CA-NK (amendment 12).** Not run: superseded by the plan change of amendment 13.

**Change after registration (not a prediction).** The column-error part of C and of q is now handled by duality (plan addendum, section 3), which makes it second order. CV-f and CV-ε stand as registered; CV-ε is no longer the binding requirement.

**New registration, before the run: S4c (stress gate for the duality bound).** Laminar Re = 40 with y padding 10. The first-generation code failed here because the columns are inaccurate (ε ≈ 7e-2). Prediction: with the duality bound the verified inverse passes (‖I − RA‖ < 1) and the certified C_L lies in [419.7, 1000], where 419.7 is the float ‖L⁻¹‖ from the well-resolved band. C_L < 419.7 would show the bound is unsound.

### Amendment 16 (2026-11-14, session 26): scores

- **S4c.** Laminar Re = 40, y padding 10: column errors ε ≤ 7.3e-2, η ≤ 1.6e-1; ‖I − RA‖₂ ≤ 1.33e-7; C_L ≤ 496.87. **PASS** (verified inverse passes; C_L ∈ [419.7, 1000]).
- **S4 rerun, Re = 40, duality version.** C_L ≤ 493.78, ‖I − RA‖₂ ≤ 2.6e-9. **PASS.**

Open registrations for the cloud run: CA-CL (amendment 12); CV-ε, CV-f, CV-η, CV-FP, CV-cost (amendment 13).

### Amendment 17 (2026-11-17, session 27): scores for the cloud run of 2026-11-16

Source: `results/targetA_run_2026-11-16/result.json` and log.

- **CA-CL** (verified C_L ≤ 2 × float 1.92e5). C_L ≤ 2.4012e5, ratio 1.25. **PASS.**
- **CV-ε** (every certified column error ≤ 1e-3 relative, band (48,33,24)). Largest: 4.5e-4 (columns), 7.8e-4 (adjoint columns). **PASS.**
- **CV-f** (‖I − RA‖₂ ≤ 0.5). 5.15e-4. **PASS.**
- **CV-η** (η ≤ 3000·δ). η ≤ 1.408e-6 = 62,294·δ. **FAIL**, by a factor 21. Cause: the interval radius of E in double precision, amplified through ‖R_X K‖ (see `RESULTS_IX2_targetA.md`). I had not considered that term when registering.
- **CV-FP** (4·C_L·C_B·η ≤ 0.1 and radius below 1e-7). Test value 0.680; radius 1.80e-6. **FAIL** on both counts. The test still closes (< 1).
- **CV-cost** (within 24 h, peak memory ≤ 150 GB, on 48 vCPU / 192 GB). 8.07 h on 32 vCPU / 132 GB. **PASS** on the letter; 5 of those hours were caused by a wrong worker-memory estimate.
- **W3** (stage IX plan: "the CAP closes with ≤ 2×10⁴ unknowns; dense approximate inverse ≤ 4 GB"). The solve space has 79,613 functions and the dense matrix is 51 GB. **FAIL.**

Summary: the fixed-point test closed, with far less margin than predicted.

### Amendment 18 (2026-11-17, session 28): extended-precision residual (v0.6.3); registered before gate S7 and before the second cloud run

**What changed.** `cap/hires.py` encloses the residual functional E in 256-bit Arb (plan addendum, section 6). The driver computes both enclosures, stops unless they intersect on every coefficient, and bounds η with both.

**Already run while building (unregistered, recorded as such).**
- `tests/test_hires.py` T1 to T4: pass.
- Target-A state, stage 1 only (sandbox, 24 s): δ ≤ 2.2556e-11 (double route 2.2606e-11); H* norm of the radii 9.03e-13 → 1.60e-26; in-band H* norm 6.51e-13 → 2.73e-17; containment ratio 4.5e-4.
- Pipeline self-test (d = 1e-4) with both enclosures: both give 4·C_L·C_B·η ≤ 1.1761e-2 and r*/d = 1.30. At d = 1e-4 the residual is far above rounding, so this shows only that nothing broke.

**Gate S7 (registered now, not yet run).** The self-test problem with d = 1e-13 (`python scripts/run_targetA.py --selftest --selftest-d 1e-13`). There the true residual is comparable to the double-precision radius of E, which is the situation of target A.
- S7a (soundness, both enclosures): certified η ≥ d·(1 − 1e-6) for both. A certified η below d would show an unsound bound.
- S7b (Arb enclosure): r*/d ∈ [1, 3]. Point estimate 1.30, as at d = 1e-4.
- S7c (double enclosure is the loose one): η_double ≥ 1.5·η_arb. Point estimate: a factor 2 to 4.

**Second cloud run (registered now).** Bundle v0.6.3, `CAP_BANDS="48,35,24"`, margin 1.25, x86-64, Ubuntu 24.04, 128 GB or more.

Basis of the forecast. From the log and certificates of 2026-11-16: the logged |q − q̃| term is μ·‖R_XK‖·dq = 1.32e-6, so dq = 2.86e-9. The same dq enters again through |ε|₂·‖K‖ (7.6e-8). Together 1.396e-6 of the logged μ‖XKq‖ ≤ 1.401e-6; the part that does not depend on dq is therefore about 5e-9, known only to ±5e-9. With the Arb enclosure dq is left with ρ_E·|ε′|₂ = 1.542e-12 × 5.15 = 7.9e-12 (the s-radius part is 1e-17), which gives 3.9e-9. Shifted part 7.4e-9. Sum: 1.6e-8, range 1.1e-8 to 2.3e-8. This corrects my earlier "about 9e-8, test about 0.04", which subtracted only the first of the two dq terms. The Eta-dependent rounding terms cannot be evaluated here (the columns stayed on the first server); I estimate them below 1e-13 in dq.

| ID | Prediction | Pass criterion |
|---|---|---|
| R2-stage1 | Stage 1 on the server reproduces the sandbox: δ ≤ 2.2556e-11, containment ratio 4.5e-4 | δ agrees to 4 digits; the enclosures intersect |
| R2-repro | With the double-precision enclosure (the 2026-11-16 route) on the new trial space the test closes; point estimate 0.5 to 0.8 | test_double < 1 |
| R2-CL | C_L close to run 1 | 1.92e5 ≤ C_L ≤ 2.6e5 |
| R2-f | Verified inverse as in run 1 (5.15e-4) | ‖I − RA‖₂ ≤ 5e-3 |
| R2-ε | Column errors as in run 1 | relative errors ≤ 1e-3 |
| R2-η | With the Arb enclosure η ≈ 1.6e-8 | η_arb ≤ 4e-8 |
| R2-FP | Test value ≈ 0.008; r* ≈ 1.6e-8 | test_arb ≤ 0.02 and r* ≤ 4.1e-8 |
| R2-dq | The logged |q − q̃| part of η (Arb route) ≈ 3.7e-9 | ≤ 1e-8 |
| R2-cost | 6 to 8 h on 16 to 32 vCPU; parent peak memory below 100 GB | ≤ 10 h, no out-of-memory stop |

If R2-η or R2-FP fails while test_arb < 1, the proof still closes; the failure would mean there is again a term I did not account for, and it will be recorded as such. If R2-repro fails while test_arb < 1, the statement is verified by the Arb route only and the 2026-11-16 route is not reproduced on this trial space.

### Amendment 19 (2026-11-17, session 28): score of gate S7

Run after amendment 18 was committed (66a1d65). Log: `logs/cap_gate_S7_d1e-13.log`. d = 9.911e-14 (certified lower bound of ‖ū − U_lam‖_H).

- **S7a** (soundness, both enclosures). η_arb ≤ 1.2976e-13 and η_double ≤ 4.2153e-13; both ≥ d. **PASS.**
- **S7b** (Arb enclosure, r*/d ∈ [1, 3]). r*/d = 1.31. **PASS.**
- **S7c** (η_double ≥ 1.5·η_arb). Ratio 3.25. **PASS.** In the double route the |q − q̃| term is 1.26e-13 and ρ_E/c is 1.65e-13, both above d; in the Arb route they are 2.4e-24 and 3.4e-25.

Also recorded (not predictions): `bash run.sh` end to end in a scratch copy under Python 3.12 with the shipped wheels and `CAP_BANDS="48,35,24"`. Self-tests pass; stage 1 of target A passes with the Arb residual in 28 s (δ ≤ 2.2556e-11, containment 4.50e-4); the band has 84,366 functions and stage 2 asks for about 82 GB, so the sandbox run stops there as it should. Logs: `logs/selftest_v0.6.3_py312.log`, `logs/run_sh_scratch_v0.6.3_stage1-2.log`.

Open registrations: the second cloud run (R2-*, amendment 18).

### Amendment 20 (2026-11-18, session 29): scores for the second cloud run (2026-11-17, v0.6.3, band (48,35,24))

Records: `results/targetA_run_2026-11-17/`. Registered in amendment 18 (commit 66a1d65) before the run.

| ID | Criterion | Result | Score |
|---|---|---|---|
| R2-stage1 | δ ≤ 2.2556e-11 on the server; enclosures intersect | δ ≤ 2.2556e-11; containment 4.50e-4 | **PASS** |
| R2-repro | test value with the double-precision E < 1 (estimate 0.5 to 0.8) | 0.6400 | **PASS** |
| R2-CL | 1.92e5 ≤ C_L ≤ 2.6e5 | 2.3266e5 | **PASS** |
| R2-f | ‖I − RA‖₂ ≤ 5e-3 | 5.08e-4 | **PASS** |
| R2-ε | relative column errors ≤ 1e-3 | 1.64e-4, 4.29e-4 | **PASS** |
| R2-η | η with the Arb E ≤ 4e-8 (estimate 1.6e-8, range 1.1e-8 to 2.3e-8) | 5.72e-9 | **PASS** on the criterion; the result lies outside my stated range, on the good side |
| R2-FP | test value ≤ 0.02 (estimate 0.008); r* ≤ 4.1e-8 | 2.68e-3; 5.73e-9 | **PASS** |
| R2-dq | logged \|q − q̃\| part of η ≤ 1e-8 (estimate 3.7e-9) | 6.4e-11 | **PASS** |
| R2-cost | ≤ 10 h, no out-of-memory stop (estimate 6 to 8 h); parent peak below 100 GB | 13.42 h; no stop; 92.3 GB | **FAIL** (time) |

**Why the η estimate was off by a factor 2.8.** I kept ρ_E at its run-1 value 1.5e-12. Most of that was the radius of E too: with the Arb enclosure ρ_E = 4.9e-14. That removes both the ρ_E/c part of the shifted term (1.9e-9 → 6e-11) and the ρ_E·|ε′|₂ part of |q − q̃| (3.7e-9 → 6.4e-11). The part of μ‖XKq‖ that does not depend on dq is 1.2e-10; I had it as 5e-9 ± 5e-9 from a difference of rounded log values.

**Why the time forecast failed.** I assumed certification throughput depended little on the number of cores, from run 1 (0.18 columns/s with 4 workers, 0.27 with 32, on 32 vCPU). On 16 vCPU with 16 workers it was 0.113 columns/s (141 s per column and worker). Across the three measurements throughput is roughly proportional to cores, not flat. Assembly also took 94 min against 41 min. The pilot line of the run itself said "about 10.1 h to certify the rest" at the two-hour mark, which was right to 12%.

Open registrations: none.
