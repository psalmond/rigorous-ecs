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

### Amendment 21 (2026-11-19, session 31): step A1, energy-stability threshold of the box; registered before any eigenvalue computation

**Author's decision recorded.** Step A0 of handoff v10 (cold audit of the proof) is **skipped** at the author's instruction ("we are assuming we have something and carrying on to save time"). Nothing in this session checks Theorem 1. Everything that uses it stays labelled "conditional on Theorem 1".

**Prior art:** ledger part G. Known: Re_E ≈ 6.88 (full-gap units) for the box with both periods 2π d, i.e. 3.44 in our units for α = γ = 0.5. Nothing found for our box.

**Definition.** λ_max = sup of −(w, S_lam w)/‖∇w‖² over all divergence-free, free-slip fields w periodic in the box (no symmetry restriction), with S_lam the strain of U_lam; Re_E = 1/λ_max. For Re < Re_E every zero-mean perturbation decays monotonically in energy, so Re_E ≤ Re_G. The plan and the estimates are in `docs/ENERGY_STABILITY_A1.md`, written before the computation.

**What the prediction rests on (hand calculation only, no code run).** For a streamwise-invariant mode with spanwise wavenumber b, the two-term trial field (a streak uniform in y, and one roll sin(π(y+1)/2)) has Rayleigh quotient (π/4)/(b² + π²/4). Because any trial field bounds λ_max from below, this gives **Re_E ≤ 4b²/π + π** for every admissible b: 16/π + π = 8.2347 for our box (b = 2), and 1/π + π = 3.4599 for α = γ = 0.5, against the literature's 3.44 (0.6% lower). A two-term estimate of the spanwise-invariant family (best near streamwise wavenumber 1.5) gives about 14.6, well above.

| ID | Prediction / criterion |
|---|---|
| E1 | The critical block is (m, l) = (0, ±1): streamwise-invariant, spanwise wavenumber 2. Every block with m ≠ 0 has a strictly smaller maximum |
| E2 | 8.00 ≤ Re_E ≤ 8.2347 for the box 4π × 2 × π. (Upper end: the trial-field bound above. Lower end: my guess that higher wall-normal modes lower the two-term value by at most 3%.) |
| E3 | Validation gate: the same code with α = γ = 0.5 gives 2·Re_E that rounds to 6.88 (in [6.875, 6.885]). If it does not, the code or my reading of the units is wrong: stop and find out which before quoting any number |
| E4 | Certified enclosure of Re_E for our box with relative width ≤ 1e-8; all blocks and the tail certified; run time under 10 minutes in the sandbox |
| E5 | Independent float check: the critical trial field evaluated on a grid (quadrature of −∫U′uv and of ∫|∇w|², divergence and wall conditions tested) reproduces the Rayleigh quotient to 1e-8 relative |

Terms of the bound, listed before the run (handoff, mistake 1): (i) finite block per (m, l), wall-normal index n ≤ M, exact entries in Arb; (ii) coupling of layer M to layer M+1, bounded by (τ_M/2)(g_M² + g_{M+1}²) with τ_M = s/(κ_M κ_{M+1}), s = √2π/4; (iii) tail n > M, needs λ* ≥ τ_M; (iv) blocks with λ* k_h² ≥ s need no computation since |(w, S w)| ≤ s‖w‖² and ‖∇w‖² ≥ k_h²‖w‖²; (v) the block (0,0) has v = 0 and a zero form. No rounding model: all rigorous arithmetic is Arb ball arithmetic, none of it shared with `cap/`.

### Amendment 22 (2026-11-19, session 31): scores for A1

Records: `logs/energy_stability_2026-11-19.log`, `logs/test_energy_2026-11-19.log`, `results/energy_stability/`. Registered in amendment 21 (commit 96b23cb) before the computation.

| ID | Criterion | Result | Score |
|---|---|---|---|
| E1 | critical block (0, ±1); every m ≠ 0 block strictly smaller | critical (0, ±1); next is (1, 1) at 1/λ = 8.156 | **PASS** |
| E2 | 8.00 ≤ Re_E ≤ 8.2347 | Re_E = 7.69444 | **FAIL** (below my lower end) |
| E3 | α = γ = 0.5: 2·Re_E in [6.875, 6.885] | 6.87745 | **PASS** |
| E4 | relative width ≤ 1e-8; all blocks and tail certified; under 10 minutes | 1.0e-12; 28 blocks; 0.2 s | **PASS** |
| E5 | quadrature reproduces the Rayleigh quotient to 1e-8 | 1.4e-14; forms of random fields to 6e-14 | **PASS** |

**Why E2 failed.** I took the 0.6% by which higher wall-normal modes lower the two-term value in the wide box (b = 0.5) and allowed five times that. At b = 2 the lowering is 6.6%: the roll's coupling to the n = 1, 2 streak modes is relatively stronger when the y-uniform streak is damped harder by b². The upper end (the trial-field bound) held, as it had to.

Open registrations: none.

### Amendment 23 (2026-11-19, session 31): step A2 (lower the upper bound toward the fold), sandbox part; registered before any A2 computation

**Conditional on Theorem 1** in the sense that the pipeline is the one of Theorem 1, unchanged and unaudited (A0 skipped, amendment 21). No new analysis.

**What was read before writing this (no computation):** `cap/verify.py` (`CL_fast2`, `eta_bound`) and the log and `result.json` of run 2. Two findings change the forecast formula of handoff v10, section A2:

1. *η does not scale with ‖L⁻¹‖.* In run 2, η ≤ 5.72e-9 is made of ‖L_μ⁻¹E‖ ≤ 5.54e-9 and μ‖XKq‖ ≤ 1.87e-10 (of which 6.4e-11 from |q − q̃|). The fold direction contributes 3%. The rest is the shifted, coercive operator acting on a residual that lies outside the state band, where L_μ ≈ −Δ/Re: ‖L_μ⁻¹E‖ ≈ Re·δ (250 × 2.2556e-11 = 5.64e-9). The handoff's "η ≈ 242 δ grows like ‖L⁻¹‖" is wrong, on the favourable side.
2. *C_L/float is not a constant 1.21.* The logged norms fit K = σ a bᵀ with σ = 9.03 (‖R_XK‖·‖KR_Yᵀ‖/‖K‖ = 395.9 × 3880/9.03 = 1.70e5 against ‖R_XKR_Yᵀ‖ ≤ 1.93e5), so ‖R‖ grows with ‖L⁻¹‖. The bound on ‖R_XKR_Yᵀ‖ contains ‖R_X‖·‖K − R‖·‖R_Y‖ with ‖K − R‖ ≤ f‖R‖/(1 − f) and f = ‖I − RA‖ itself proportional to ‖R‖ (rounding part 5.07e-4 of 5.08e-4). At Re = 250 this term is 1.9278e5 − 1.92e5/μ = 2.80e4 (the same inference from run 1 gives 2.84e4 with f larger by 1.4%: consistent). It grows like g², g = ‖L⁻¹‖(Re)/‖L⁻¹‖(250). The handoff's constant is wrong, on the unfavourable side.

**Forecast formula F(Re) (every term, and where its number comes from).** Λ = float ‖L⁻¹‖ at Re (to be measured), g = Λ/1.92e5, μ = s₋(1 + 1e-6), c = 1/Re − s₋/K_N², K_N² = 1.25·Re·s₋·(bump ≤ 1.0029)², C_B = 0.50266.

    C_L^fc = 1/c + Λ + μ·2.80e4·g² + 6830·g
    η^fc   = Re·δ + 1.23e-10·g² + 6.4e-11·g
    F      = 4·C_B·C_L^fc·η^fc

| Term | Source | Assumption that could be wrong |
|---|---|---|
| 1/c | definition | none |
| Λ | float, this session | float estimate on a smaller band than the solve band; gate G2 |
| μ·2.80e4·g² | run 2: m1 − 1.92e5/μ; scaling f ∝ ‖R‖, ‖K − R‖ ∝ f‖R‖ | ‖R_X‖‖R_Y‖ unchanged (c rises 10% at Re 226, so this should be conservative); rounding radii of C and D unchanged |
| 6830·g | run 2: μ(m2·\|ε′\| + \|ε\|·(m3 + ‖K‖\|ε′\|)) = 1.165 × (1111 + 4721 + 31) | column errors \|ε\|₂, \|ε′\|₂ as in run 2 on the same solve band (48,35,24) |
| Re·δ | finding 1; δ of the polished state at the new Re, rigorous, this session | residual outside the band stays high-wavenumber after the polish (it did at 250) |
| 1.23e-10·g² | run 2: (1.868e-10 − 6.38e-11); worst case that all of it is the g² part ‖R_X‖·‖K − R‖·\|q̃\| | upper estimate; the √quad part scales only like g |
| 6.4e-11·g | run 2, \|q − q̃\| part | ρ_E and the radii of q as in run 2 |
| C_B | constant of the box | none |

Check of the formula at Re = 250 (g = 1): C_L^fc = 2.327e5 (run 2: 2.3266e5), η^fc = 5.83e-9 (5.72e-9), F = 2.73e-3 (2.68e-3).

**Decision rule (from the handoff, registered now).** Candidates 240, 230, 226, 225, 224. Choose the lowest Re with F(Re) ≤ 0.05 for which (i) Newton in the proof basis converges, (ii) the polished state on band (13,28,18) has δ ≤ 1e-10, (iii) N = dim V_N ≤ 4,640, so that the solve band (48,35,24) of run 2 fits the same 128 GB machine with no more memory than run 2 (92 GB peak). A candidate closer to the fold than the chosen one is not run even if F < 1.

**Gates and predictions for the sandbox work**

| ID | Criterion |
|---|---|
| G1 | Refactor gate: with `CAP_TARGET` unset, `scripts/targetA_state.py` and stage 1 of `scripts/run_targetA.py` give δ ≤ 2.2606e-11 (double), δ ≤ 2.2556e-11 (Arb), s₋ ≤ 1.164980, state hash b2381980…, all digits as logged in run 2; `run_targetA.py --selftest` passes |
| G2 | Continuation code (`scripts/cont_proof.py`, new) at Re = 250 on its own band: after convergence, float ‖L⁻¹‖ within 3% of 1.92e5 |
| C1 | Galerkin–Newton in the proof basis converges (in-band residual < 1e-12 in H*) at 240, 230, 226, 225, 224 |
| C2 | Λ(Re) within 15% of 1.92e5·√(26.85/(Re − 223.15)): 2.42e5, 3.80e5, 5.89e5, 7.31e5, 1.08e6 |
| C3 | δ of the polished states within a factor 2.5 of 2.26e-11 (the y-tail of the branch grows by 1.55 between Re 248 and 225.5 in `results/contRe_targetA/branch.json`) |
| C4 | sampled √(2/3)·max‖S‖_F in [1.10, 1.30] at every candidate; N in [3,800, 4,700] |
| C5 | With C2 exact and δ = 3.5e-11, s₋ = 1.165: F(226) ≈ 0.017, F(225) ≈ 0.028, F(224) ≈ 0.053. So I expect the rule to choose **225 or 226**, and 224 to miss narrowly |

Not registered here: the forecast for the cloud run itself. That is written after these measurements and before the run (next amendment). Run time: use the pilot line of the run (handoff, mistake 2).

### Amendment 24 (2026-11-19, session 31): scores for the sandbox part of A2; target Re = 224 chosen; forecast for its cloud run, registered before the run

**Order of events, for the record.** After amendment 23 the author asked for the cold audit (A0) after all. It was done before this amendment and found no error that affects an inequality (`docs/AUDIT_A0_2026-11-19.md`). An AI audit finds errors; it does not certify. Status of Theorem 1 unchanged: computer-verified, not human-reviewed. The Re = 224 run uses the same pipeline; the only change to a trusted module since v0.6.4 is a corrected comment in `cap/ball.py`.

Records: `logs/A2_*.log`, `results/contProof_8_20_10/`, `results/cap_targetRe224/`. Registered in amendment 23 (commit 529dc6b).

| ID | Criterion | Result | Score |
|---|---|---|---|
| G1 | refactor reproduces the Re = 250 stage-1 numbers; self-test passes | δ ≤ 2.2606e-11 / 2.2556e-11, s₋ ≤ 1.164980, N = 4640, K_N = 19.0860, same hash; `state1.json` unchanged bit for bit; self-test C_L ≤ 4.507892e+01, η ≤ 1.2976e-04 as in the cloud logs | **PASS** |
| G2 | continuation code at Re = 250: Λ within 3% of 1.92e5 | 1.9193e5 on band (8,20,10) | **PASS** |
| C1 | Newton converges below 1e-12 at 240, 230, 226, 225, 224 | 4.1e-13, 5.6e-14, 1.1e-13, 6.5e-13, 5.1e-14 (13 points, one matrix each) | **PASS** |
| C2 | Λ within 15% of the square-root law | 240: 2.112e5 (−13%); 230: 2.880e5 (−24%); 226: 4.225e5 (−28%); 225: 5.175e5 (−29%); 224: 7.539e5 (−30%) | **FAIL** at four of five, on the favourable side |
| C3 | δ of the polished states within a factor 2.5 of 2.26e-11 | 224: 2.4483e-11 (Arb), 2.4568e-11 (double). Others not polished (not needed by the rule) | **PASS** at 224; not measured elsewhere |
| C4 | sampled √(2/3) max‖S‖_F in [1.10, 1.30]; N in [3,800, 4,700] | 224: 1.1444 (certified s₋ ≤ 1.162534); N = 3,905. Others not measured | **PASS** at 224 |
| C5 | the rule chooses 225 or 226; 224 misses narrowly | F = 0.0032, 0.0045, 0.0075, 0.0102, **0.0197** at 240, 230, 226, 225, 224 (δ and s₋ of the 224 state used throughout). The rule chooses **224** | **FAIL** (my forecast of the outcome; the rule itself was applied as registered) |

**Why C2 and C5 failed.** The square-root law was anchored at Re = 250, which is 27 above the fold and outside the square-root regime. Near the fold the measured values do follow it: (Λ(226)/Λ(225))² = 0.667 puts the fold at 223.0, against 223.15 from the pseudo-spectral continuation. But the prefactor is 0.70 of the one extrapolated from 250.

**Decision.** Target **Re = 224**: Newton converged; δ ≤ 2.4483e-11 ≤ 1e-10; N = 3,905 ≤ 4,640; F = 0.0197 ≤ 0.05. Target files: `results/cap_targetRe224/` (ψ̄ sha256 f3b219fd…b88e, state band (13,28,18)). No candidate below 224 was registered, so none is run.

**Forecast for the cloud run** `CAP_TARGET=targetRe224 CAP_BANDS="48,35,24" bash run.sh` (same machine class as run 2: x86-64, 128 GB, Ubuntu 24.04).

Inputs: Λ = 7.539e5 (float, band (8,20,10)), g = 3.927, μ = 1.162535, 1/c = 1117.3, δ = 2.4483e-11, formula of amendment 23.

| ID | Criterion (pass) | Estimate | Where the estimate comes from |
|---|---|---|---|
| R3-stage1 | on the server: δ ≤ 2.4483e-11 (Arb), s₋ ≤ 1.162534, N = 3,905, K_N = 18.0473, state hash f3b219fd… | same | sandbox stage 1 and 2, `logs/A2_stage1_targetRe224.log` |
| R3-f | ‖I − RA‖₂ ≤ 6e-3 | 2.0e-3 | 5.08e-4 × g |
| R3-ε | relative column errors ≤ 1e-3 (both) | 1.6e-4, 4.3e-4 | run 2, same solve band |
| R3-CL | 7.5e5 ≤ C_L ≤ 2.0e6 | 1.28e6 (1.70 × float) | 1117 + 7.539e5 + μ·2.80e4·g² (5.02e5) + 6830·g (2.7e4) |
| R3-η | η with the Arb residual ≤ 2e-8 | 7.6e-9 (6.2e-9 if the fold part scales like g) | Re·δ (5.48e-9) + 1.23e-10·g² (1.90e-9) + 6.4e-11·g (2.5e-10) |
| R3-FP | 4·C_L·C_B·η ≤ 0.06; r* ≤ 2.1e-8 | 0.020; r* ≈ 7.8e-9; no other solution within about 1.5e-6 | F above |
| R3-double | *The double-precision route does not close*: its test value is > 1 | about 14 (η about 5.4e-6) | run 2's 1.37e-6 is 96% the \|q − q̃\| term, which scales like g; times C_L |
| R3-mem | parent peak ≤ 92 GB, no out-of-memory stop | below run 2 | N is 3,905 instead of 4,640, same solve band |
| R3-time | within 25% of what the run's own pilot line says | not forecast by me | handoff v10, mistake 2. For planning only: run 2 took 141 s per column and worker, so about 9.6 h of certification on 16 vCPU and half that on 32 |

**What can go wrong that the formula does not see.** (i) Column errors on the same solve band could be larger near the fold (the columns contain the near-singular direction); they enter C_L only through 6830·g and through the column part of ‖I − RA‖ (1.3e-6 at 250), so a factor 10 is harmless and a factor 100 is not. The pilot stage measures this after about two hours and stops a hopeless run. (ii) The rounding part of ‖I − RA‖ could grow faster than g. (iii) Λ on band (8,20,10) could be off; at Re = 250 it agrees with the solve-band value to 0.04%.

**If it closes**, the statement is Re_G ≤ 224 for the box, with the same status as Theorem 1. It says nothing about states below the fold of this branch.

Open registrations: the cloud run above (R3-*).

### Amendment 25 (2026-11-20, session 32): observables of the proved state, and the instability criterion; registered before any computation

Author's request (2026-11-20): paper version 2 (audit corrections, the bracket, the free corollaries) and the instability proof. Prior art for the second: ledger part H. Plan and proof, written before any code: `docs/INSTABILITY_PLAN.md`.

**A. Observables of the proved solution** (conditional on Theorem 1; for paper v2). Dissipation relative to laminar, D/D_lam = ‖∇u‖²/‖∇U_lam‖², enclosed two ways: from ‖∇ū‖ ± r*, and from the energy balance (1/Re)‖∇u‖² = (f, u), which holds for the exact solution, as (U_lam, ū)/|T| ± 2r*/(π|T|^{1/2}). Kinetic energy relative to laminar from ‖ū‖_{L²} ± 2r*. All in Arb from `psi1.npy` directly, not through `cap/ball.py`.

| ID | Prediction / criterion |
|---|---|
| O1 | D/D_lam in [0.4426, 0.4446] (linear interpolation of the pseudo-spectral branch, 0.44234 at Re 248.2 and 0.45030 at 259.4, gives 0.4436) |
| O2 | The two enclosures of D/D_lam intersect. If they do not, one of the formulas or the state file is wrong |
| O3 | Each enclosure has width at most 1e-8 |

**B. Instability: float evidence** (band (8,20,10), states from `results/contProof_8_20_10/`).

| ID | Prediction / criterion |
|---|---|
| I1 | At Re = 250 the Galerkin operator has 5 eigenvalues with positive real part in the symmetric subspace (the number in handoff v10, from the pseudo-spectral solver), an odd number of them real |
| I2 | The Galerkin matrix of L has negative determinant at Re = 250 (sign from an LU factorisation), and the float emulation of det(G − μC) on the band has the same sign |
| I3 | At Re = 224 the same count and the same sign as at 250 (no eigenvalue crosses zero between 250 and 224 on this side of the fold) |

**C. Instability: rigorous step and its tests**

| ID | Criterion |
|---|---|
| S1 | `det_sign` agrees with the exact rational determinant on at least 300 random matrices (sizes up to 60, with permutations, condition numbers up to 1e10). A wrong sign is a failure; "not verified" is allowed and counted |
| S2 | Self-test of the pipeline: det R > 0 verified (the laminar flow at Re = 10 is stable), and the self-test's existing numbers (C_L ≤ 4.507892e+01, η ≤ 1.2976e-04) unchanged |
| S3 | Stage 1 and 2 at Re = 250 unchanged (δ, s₋, N, K_N as before) |
| S4 | Negative control, if a sandbox-size base flow with an odd number of real positive Galerkin eigenvalues is found: the verified sign is −1. For every control tried, the verified sign must equal (−1) to the number of real positive eigenvalues of the float Galerkin operator on the same band. A mismatch stops the work |

**D. What I expect of a cloud run with the sign step** (to be registered properly once S1 to S4 are scored): det R < 0 at Re = 250 and at Re = 224, if I1 to I3 hold.

### Amendment 26 (2026-11-20, session 32): scores for amendment 25; predictions for cloud runs with the sign step, registered before any such run

Records: `logs/observables_targetA.log`, `logs/instability_float_8_20_10.log`, `logs/test_det_sign.log`, `logs/instability_gate_S2_S3.log`, `logs/instability_control_*.log`. Registered in amendment 25 before the computations.

| ID | Criterion | Result | Score |
|---|---|---|---|
| O1 | D/D_lam in [0.4426, 0.4446] | [0.44377553658, 0.44377553717] | **PASS** |
| O2 | the two enclosures intersect | yes; the midpoints agree to 4e-17 (the Galerkin state satisfies the energy balance on its own band) | **PASS** |
| O3 | widths at most 1e-8 | 7.7e-10 and 5.8e-10 | **PASS** |
| I1 | Re = 250: 5 unstable eigenvalues, an odd number real | 5; one real (+0.0357), two complex pairs | **PASS** |
| I2 | det of the Galerkin matrix negative; float emulation of det(G − μC) the same | −1 and −1 (and det of the shifted matrix +1) | **PASS** |
| I3 | Re = 224: same count and sign | 5; one real (+0.0247); −1 | **PASS** |
| S1 | `det_sign` against exact determinants, ≥ 300 cases, no wrong sign | 354 correct, 0 wrong, 6 not verified | **PASS** |
| S2 | self-test: det R > 0 verified; existing numbers unchanged | +1; C_L ≤ 4.507892e+01, η ≤ 1.2976e-04 as before | **PASS** |
| S3 | stage 1 and 2 at Re = 250 unchanged | δ ≤ 2.2556e-11, s₋ ≤ 1.164980, N = 4,640, K_N = 19.0860 | **PASS** |
| S4 | controls: verified sign equals (−1)^(number of real positive float eigenvalues) | see below | see below |

**Controls (S4).** Parallel flows U = √2 sin(3πy/2) e_x, which lie in the symmetry class; full rigorous chain on the solve band, float spectrum on the same band.

| Flow | Solve band; N | ‖I − RA‖ | Verified sign | Float spectrum | Score |
|---|---|---|---|---|---|
| Re = 30, band (21,16,5) | 3,903 functions; 780 | 1.109 (column errors) | not reached: inverse not verified | not computed | **attempt failed** (kept) |
| Re = 30, band (21,26,5) | 6,268 functions; 780 | ≤ 4.8e-7 | **−1** | 7 unstable, 1 real (+0.0550) | **PASS** |
| Re = 25, band (20,26,5) | 5,976 functions; 586 | ≤ 2.2e-8 | **+1** | 2 unstable, a complex pair (+0.0693 ± 1.3324i), none real | **PASS**: the flow is unstable and the criterion is silent, as it must be |

By-product: the Re = 30 control is itself a computer-verified statement (not human-reviewed): the linearisation of the Navier–Stokes equations about U = √2 sin(3πy/2) e_x between free-slip walls, at Re = 30 in the box 4π × 2 × π, has a real positive eigenvalue with eigenfunction in the symmetry class.

**Predictions for cloud runs with v0.6.7** (the sign step is new; everything else in these runs is covered by amendment 24 or by run 2).

| ID | Criterion |
|---|---|
| R3-sign | Re = 224 run: the sign of det(G − μC) is verified and is −1; the run prints INSTABILITY. (Float: one real unstable eigenvalue, +0.0247.) |
| R4-repeat | Re = 250 run with v0.6.7, band (48,35,24): C_L, η, r* agree with run 2 to the digits printed in the paper (2.3267e5, 5.7225e-9, 5.727e-9); small differences in the last digit of matrix norms are possible because BLAS threading differs between machines |
| R4-sign | Re = 250 run: the sign is verified and is −1; the run prints INSTABILITY. (Float: one real unstable eigenvalue, +0.0357.) |
| R-verif | In either run the sign step verifies (‖X_L Π R X_U − I‖_∞ < 1). Risk: R is ill-conditioned (‖K‖ ≈ 9 to 35 against small singular values of order 1/‖A‖). If it does not verify, the run still proves existence and says "not evaluated"; the sign then needs higher-precision arithmetic for one N × N factorisation |

Open registrations: the Re = 224 run (R3-*, R3-sign) and, if the author chooses it, the Re = 250 re-run (R4-*).

### Amendment 27 (2026-11-26, session 34): scores for the Re = 224 cloud run of 2026-11-25

Run: `CAP_TARGET=targetRe224 CAP_BANDS="48,35,24" bash run.sh`, bundle v0.6.8 according to the author (code identical to v0.6.7; the archive records no source hash), 16 cores, 132 GB. Files: `results/targetRe224_run_2026-11-25/`. Registered in amendment 24 (commit 75c77c3) and amendment 26 (commit 0ee42a2), before the run.

| ID | Criterion | Result | Score |
|---|---|---|---|
| R3-stage1 | δ ≤ 2.4483e-11 (Arb), s₋ ≤ 1.162534, N = 3,905, K_N = 18.0473, state hash f3b219fd… | 2.4483e-11; 1.162534; 3,905; 18.0473; same hash | **PASS** |
| R3-f | ‖I − RA‖₂ ≤ 6e-3 (estimate 2.0e-3) | 1.59e-3 | **PASS** |
| R3-ε | relative column errors ≤ 1e-3, both (estimates 1.6e-4, 4.3e-4) | 7.3e-5, 2.2e-4 | **PASS** |
| R3-CL | 7.5e5 ≤ C_L ≤ 2.0e6 (estimate 1.28e6, 1.70 × float) | 1.128786e6, 1.50 × float | **PASS** |
| R3-η | η with the Arb residual ≤ 2e-8 (estimate 7.6e-9) | **5.4028e-8** | **FAIL**: 2.7 times the criterion, 7 times the estimate |
| R3-FP | 4·C_L·C_B·η ≤ 0.06; r* ≤ 2.1e-8 (estimates 0.020; 7.8e-9; no other solution within about 1.5e-6) | **0.1226; 5.58e-8**; none within 1.7066e-6 | **FAIL** on both numbers. The test value is below 1, so the proof closes |
| R3-double | the double-precision route does not close (estimate: test value about 14, η about 5.4e-6) | 14.32; 6.31e-6 | **PASS** |
| R3-mem | parent peak ≤ 92 GB, no out-of-memory stop | 86.7 GB | **PASS** |
| R3-time | within 25% of the run's own pilot line | pilot line: 7.1 h to certify the rest; taken: 7.92 h (+12%) | **PASS** |
| R3-sign | sign of det(G − μC) verified and −1; the run prints INSTABILITY | −1; printed | **PASS** |
| R-verif | the sign step verifies (‖X_L Π R X_U − I‖_∞ < 1) | 7.04e-6 | **PASS** |

Nine of eleven pass. The two failures are one error of mine.

**Why R3-η and R3-FP failed.** The formula of amendment 23 has three terms for η: Re·δ, a fold term 1.23e-10·g², and 6.4e-11·g. The first came out as forecast (‖L_μ⁻¹E‖ ≤ 5.18e-9). The third came out below forecast (5.5e-11 against 2.5e-10). The fold term, μ‖XKq‖, is 4.885e-8 against a forecast of 1.9e-9: it grew by a factor 261 from Re = 250, not by g² = 15. Its coefficient and its exponent were fitted to a single point, the run at Re = 250, where the term was 3% of η. I registered the forecast with that stated ("6.2e-9 if the fold part scales like g") but did not test the scaling, although the term can be measured in floating point in the sandbox. Handoff rule for forecasts, added: a term that is small at the calibration point and has a guessed exponent must be measured at the target before the forecast is registered.

The finding in `docs/A2_TARGET_Re224.md` that η hardly grows toward the fold is withdrawn for Re = 224.

**Statements.** `docs/RESULTS_A2_targetRe224.md`: Theorem 3 (existence at Re = 224, Re_G ≤ 224) and Theorem 4 (a real positive eigenvalue). Computer-verified in one run, not human-reviewed, no independent implementation. Theorem 4 rests on the criterion of `docs/INSTABILITY_PLAN.md`, which has had no audit.

**Found while checking: F10.** The double `c` in `cap/scale.py` is rounded to nearest and lies above the true coercivity constant by 1.9e-17 relative (2.2e-17 in run 2). Covered by existing slack in every use, by first-order accounting; details and the correction in `docs/RESULTS_A2_targetRe224.md` and the addendum to `docs/AUDIT_A0_2026-11-19.md`.

Open registrations: R4-* (a Re = 250 re-run), only if the author chooses to run it. Nothing else is registered.

### Amendment 28 (2026-11-26, session 35): observables of the state proved at Re = 224; registered before the computation

For paper version 3 (the author's decision of 2026-11-26: version 2 was not deposited; version 3 is written around the Re = 224 run). Conditional on Theorem 3. Command: `python scripts/observables.py targetRe224 5.5794788938309015e-08` (r* of the run; the script is the one used for the Re = 250 state, unchanged).

| ID | Criterion |
|---|---|
| O1' | the two enclosures of D/D_lam (gradient norm; energy balance) intersect |
| O2' | widths at most 2e-8 for D/D_lam (both routes) and for E/E_lam. Estimate 7.5e-9 and 5.7e-9: the widths at Re = 250 times the ratio of the radii, 9.74 |
| O3' | D/D_lam in [0.38, 0.4438] and E/E_lam in [0.26, 0.3163]: both below the Re = 250 values, because the state is farther from the laminar flow (15.28 against 14.72). The lower ends are guesses; no float value was computed beforehand |

Not registered because nothing is computed: the propositions on regularity and larger boxes apply to the Re = 224 solution with the same proofs.

### Amendment 29 (2026-11-26, session 35): scores for amendment 28

`logs/observables_targetRe224.log`, `results/cap_targetRe224/observables.json`. Registered in amendment 28 (commit before the computation; hash in `logs/REGISTRATION.log`).

| ID | Criterion | Result | Score |
|---|---|---|---|
| O1' | the two enclosures of D/D_lam intersect | yes; the midpoints agree to 6e-17 | **PASS** |
| O2' | widths at most 2e-8 (estimates 7.5e-9 and 5.7e-9 for D) | D: 7.16e-9 and 5.65e-9; E: 1.86e-8 | **PASS** (E with little to spare; I gave no separate estimate for it) |
| O3' | D/D_lam in [0.38, 0.4438], E/E_lam in [0.26, 0.3163] | D/D_lam in [0.400883917335, 0.400883922989]; E/E_lam in [0.27388340793, 0.27388342653] | **PASS** |

Conditional on Theorem 3. Used in paper version 3, Proposition on dissipation and energy, rounded outward.

Open registrations: R4-* (a Re = 250 re-run), only if the author chooses to run it.

