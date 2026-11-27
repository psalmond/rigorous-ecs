# Session notes (verbatim incidents and decisions)

## 2026-10-21 session 24
- run_gates run1: G4 FAIL (2.1e-4 > 1e-4). Diagnosis: harness called step(dt, 1) without passing back the
  previous nonlinear term, so AB2 restarted with Euler every step -> first order. Fixed harness; run2 ALL PASS.
  Solver unchanged. Logs: gates_IX1_run1.log, gates_IX1_run2.log, G4_diagnosis.log.
- Newton from the Re=1000 DNS end state (16x32x16): stalled at |G| ~ 1.8e-2 (line search). Log kept.
- Homotopy run1: 2D Newton failed at eps=0.01. Cause: eps too large (lift-up gives streaks ~ Re*eps = O(4)).
  Run2 with deps=5e-4: 2D states fine; first instability of the streaky state is OSCILLATORY (+0.023+1.32i at
  eps=0.001), continuation of the laminar mode -0.049+1.37i. ARPACK 'LR' on the raw operator gave inconsistent
  leading eigenvalues on repeat calls (+0.023 vs -0.18) -> replaced by time-stepper Arnoldi with kx filtering.
- INCIDENT: used `pkill -f homotopy_ssp...`, which matched the shell's own command line and killed the shell
  (exit 144), violating the standing agreement "kill by PID, never pkill -f". Only the intended homotopy run was
  killed; DNS runs had already finished. No data lost.
- DNS results files lacked the grid size in their names; the 24x48x24 runs overwrote the 16x32x16 Re1000/600
  snapshots. Renamed and fixed the naming in explore_dns.py.
- DNS survey (alpha=1, gamma=2): Re=400 decays (16x32x16). Re=600 and Re=1000 at 24x48x24 sustain 3D activity
  (E3d ~ 2e-3..7e-3) for 300 time units.
PID 674
- Homotopy run3 (alpha=1, gamma=2, Re=400, 16x32x16, time-stepper eigs in |kx|=alpha sector): the 2D streaky state
  first loses stability OSCILLATORILY (complex pair, Re>0 from eps~0.0008). A REAL eigenvalue rose to a maximum of
  -0.0053 at eps=0.0075 (near miss), then fell and merged into a complex pair at eps~0.009. No steady bifurcation up
  to eps=0.0105; run stopped by PID 674 (kill), log kept (homotopy_a1g2Re400_run3.out).
  Decision: repeat at Re=600 (DNS sustains 3D activity there), same box.
PID 996
- Laminar check at Re=600 (|kx|=1): leading eig -0.0399 (16x32x16) / -0.0395 (24x48x24): laminar stable as
  expected; the real instability of the streaky state is genuine.
- Homotopy Re=600 run1: a REAL unstable eigenvalue (+0.0232) already at eps=0.0004 -> branch switch. Stokes-
  preconditioned Newton failed to converge for amp=+-0.05 (E3d stuck 1.3e-5, several minutes each). Stopped by PID
  996. Decision: switch to time-stepper Newton (phi_T(u) - u = 0, Viswanath / Channelflow style).
PID 1308
- ts-Newton run (T=4, dt=0.02) at Re=600 from x2d(eps=4e-4)+0.02*phi: |G|/|x| 1.55e-2 -> 6.3e-4 in 9 steps, then
  stalled; GMRES hit maxiter (info=3, ~180 its) every step: T=4 leaves too many slow modes. Stopped (PID 1308).
  Decision: T=15, dt=0.025; Newton now saves every iterate.
PID 1672
- ts-Newton T=15: first GMRES 180 its/409 s, step 0.065, |G|/|x| 0.194 -> 0.177. Worse than T=4. Stopped (PID 1672).
- KEY FINDING (logs/gmres_stokes_probe_Re600.log): on the Stokes-preconditioned Jacobian at the Re=600 2D state,
  restarted GMRES(200) STAGNATES at 1e-1 after 1800 its, while GMRES(600) converges to 9e-9 in 550 its (16 s).
  All earlier Newton stalls are attributable to restarted GMRES. Defaults changed: restart=800, maxiter=1, rtol=1e-8.
PID 1892
- EQUILIBRIUM FOUND (logs/bs_a1g2Re600.out): branch switch converged quadratically at eps=4e-4 (E3d=1.65e-5);
  arclength continuation in eps (12 steps, corrector 2 its each) crossed eps=0 smoothly with E3d increasing;
  Newton at eps=0: |G| 7.1e-5 -> 2.9e-8 -> 1.1e-14.  Unforced Waleffe flow, alpha=1, gamma=2, Re=600,
  16x32x16: E'=1.124459e-02, E3d=5.046687e-05, |R|/|u|=8.4e-16.  Saved results/EQ_waleffe_a1g2_Re600_16x32x16.npy.
  Provisional until resolution refinement.
PID 2223
- REFINEMENT RED FLAG (logs/refine_Re600.out): at 16x32x16 the y-spectrum is NOT decayed: max|coef| ~ 3-6e-4 flat
  from |m|=6 to the 2/3 cutoff (|m|=10); z decays only to 2.5e-4 at the cutoff.  Ny=32 on the period-4 extension =
  only ~16 points across the gap.  The 16x32x16 "equilibrium" is UNDER-RESOLVED and may be a discretisation artifact.
  Interpolated to 24x48x24, |G|=1.3e-3 and Newton crawls (1.29e-3 -> 1.08e-3 in 6 its).  Stopped (PID 2223).
  Do NOT claim an equilibrium until it persists under refinement with decayed spectra.
PID 2525
- 2026-10-22. y-first refinement (16x32x16 -> 16x48x16), with GMRES convergence now LOGGED: every linear solve
  converged to ~1e-8 (650 its), yet Newton needed steps 0.125, 0.0625, ... (|G| 1.28e-3 -> 1.12e-3).  So this
  stall is NOT a solver-budget/timeout issue: the coarse state is far (nonlinearly) from any 48-point solution.
  Stopped (PID 2525).  Localisation diagnostic (logs/localisation_EQ16.log): unresolved content sits in |y|<0.3
  around the critical layer U=0 (y0 in [-0.13,0.13]), width ~ Re^(-1/3) = 0.12; roughly uniform in z.
  Plan: (1) continue the coarse branch DOWN in Re (broader structure), refine where resolved, return on fine grid;
  (2) build a graded (mapped) y-coordinate solver clustering points at the critical layer.
PID 2560
- Mapped (graded) solver gates run1 (logs/gates_IX1b_mapped_run1.log): M1 (a=0 tie to uniform, 5.8e-14), M2-M5, M7,
  M8 PASS.  M6 FAIL AS REGISTERED: laminar residual*Re = 1.3e-8 (Ny=32), 8.0e-12 (48), 2.2e-11 (64): spectral
  convergence to the round-off floor (~Ny^2 eps from dense Dy Dy blocks) by Ny=48, then plateau; my 'decreasing'
  clause did not allow for reaching machine precision.  Verdict kept; no code change.
PID 2614
- VERDICT ON THE 16x32x16 'EQUILIBRIUM': UNCONFIRMED, PROBABLY A DISCRETISATION ARTIFACT.  Evidence:
  (i) uniform refinement 16x48x16: accurate linear solves (1e-8) but Newton damped to 1/8..1/16;
  (ii) graded grid (a=0.6, 16x48x16): transported |G|=1.6e-3, same damping (0.125, 0.125, ...);
  (iii) Re continuation 600 -> 505: y-tail frozen at 3.7e-4 (a physical lower-branch layer should broaden);
  (iv) z-tail also unresolved (2.5-3e-4 at the 16-point cutoff).
  Both runs stopped (PIDs 2560, 2614).  Not to be claimed.  Plan: redo homotopy + branch switch on a resolved
  graded grid with a streak (mean-flow) block preconditioner.
PID 2935
- graded SSP run1 (PID 2935) stopped after first 2D step: block eigenvalues implausible (+0.585 real, degenerate pairs, sym fraction 0 for all) -> debugging block_eigs.
- FINDING: block_eigs is CORRECT (laminar 8x32x12 a=0.6: block +0.02247+-1.0096i vs time-stepper +0.02257+-1.0098i),
  but the GRADED DISCRETISATION makes LAMINAR Waleffe flow linearly UNSTABLE (spurious; laminar is stable for all Re).
  The uniform dealiased solver had laminar stable (-0.0399+-1.376i at Re=600).  Gates M1-M8 tested consistency, not
  the spectrum: gate-design gap.  Mapping the spurious instability in (a, Ny) next.
- Debug of block eigenvalues: (a) the +0.59 eigenvalue is a non-symmetric odd-even grid mode, excluded by the wall
  symmetry; (b) the 'sym fraction 0' everywhere came from degenerate (+-kz) eigenspaces -> replaced by solving the
  eigenproblem inside the (wall, s1)-symmetric subspace of the block (block_eigs_sym; matches time-stepper to 1e-4).
  (c) Laminar scan (logs/laminar_spectrum_scan_Re600.log): spurious laminar instability ONLY at a=0.6, Ny=32
  (under-resolved walls); a=0.6 Ny>=64 stable and converged (-0.00833).  New spectral gate M9 registered.
PID 3552
- graded run PID 3552 stopped (31 min, 1 eps step): preconditioner rebuilt every Newton it (66 s) + sym basis rebuilt per eig. Fixed (reuse with rebuild_its=25; cached sym basis); resumed from x2d_eps0.00020.
PID 4147
- ROOT CAUSE OF THE ARTIFACT (logs/sspm_a1g2Re600_16x64x24_a06_run2.out vs logs/homotopy_a1g2Re600_run1.out):
  at eps=4e-4 the resolved graded 2D state has the same energy as the coarse one (E'=4.6044e-3 both) and the same
  oscillatory pair (+0.00905+-1.3639i vs +0.00937+-1.3638i), but the coarse REAL unstable eigenvalue +0.0232
  (the branch-switch point of the coarse 'equilibrium') and the +0.0135+-0.37i pair are ABSENT on the resolved grid
  (real mode stays -0.00833).  The coarse 3D branch bifurcated from a spurious eigenvalue.  Artifact verdict
  strengthened from 'probable' to 'established at evidence grade'.
- 2D-step Newton slowness diagnosed (logs/diag_2d_newton.log): GMRES accurate (true rel res 2e-8, 1-5 its) but
  full Newton steps rejected (damped to 1/8) because lift-up makes the streak response O(Re)-sensitive to eps and the
  zeroth-order predictor is too far.  Fix: secant predictor.  Also: the real symmetric eigenvalue -0.00833 is a pure
  viscous mode (-(kx^2+kz^2)/Re = -5/600), uncoupled to the streaks; not the sought instability.  Run PID 4147
  stopped at eps~8e-4; restart from saved eps=6e-4 (with 4e-4 as secant history), deps=4e-4.
PID 4540
- alpha=1 graded run3 (PID 4540) stopped at eps=1e-3: secant predictor works (2 Newton its, 67 s/step), but the
  streaks' first instability remains OSCILLATORY (+0.042+-1.26i at eps=1e-3); steady mode was a near miss at Re=400
  too.  R1 check: lower-branch Waleffe-flow states are documented for alpha=0.5 (Lx=4pi), Lz=pi, Re=400 (Beaume et
  al., reduced model; lower-branch saddle-node ~ Re 136 in that model).  ('Re=666' I quoted earlier is NOT in those
  sources -- retracted.)  Switching to alpha=0.5, Nx=32.  Eigen/gate blocks now built only for the needed harmonic.
PID 4648
- alpha=0.5 run1 (PID 4648): first 2D step laminar->eps=4e-4 FAILED (12 its, damped 1/8; no secant history).
  2D streak states are x-independent, hence identical for any alpha: transplanted the alpha=1 graded states
  (eps=6e-4, 1e-3) onto the 32-point x grid; resume alpha=0.5 from eps=1e-3 with secant history.
PID 4799
- Detector fixed BEFORE it could misfire: steady bifurcation now = parity flip of #(real positive symmetric
  eigenvalues) (degree theory / sign of det J); a complex pair landing on the real axis (Im 0.57->0.51->0.45, extrapolated
  collision eps~5e-3) changes the count by 2 and is NOT a steady bifurcation.  Run PID 4799 stopped at eps=2.2e-3
  (parity 0 so far: no real positive symmetric eigenvalues); resumed from eps=2.2e-3 with secant history 1.8e-3.
PID 4944
- PARITY FLIP DETECTED between eps=3.4e-3 and 3.8e-3: a streak-coupled real symmetric eigenvalue rose
  -0.0335 (eps 3.0e-3) -> -0.0113 (3.4e-3) -> +0.0072 (3.8e-3).  BUG: selection used min|lambda| and picked the viscous
  -0.00708 mode instead of the crossing +0.00722 one.  Stopped (PID 4944) before the branch switch could use it; fixed
  (smallest positive when the count rises); re-run from eps=3.4e-3 (history 3.0e-3).
PID 5145
- Branch switch at eps=3.8e-3 (PID 5145): Newton it0 GMRES 245 its (~25 min), step 0.5, |G| 3.3e-2 -> 2.5e-2.  Stopped.
  Reasons: (i) switching off the bifurcation point onto a probably SUBCRITICAL branch; (ii) ~5 s per matvec.
  Plan: Keller branch switching from the bracketed bifurcation point eps_c~3.64e-3 (tangent = critical eigenvector);
  profile and speed up the mapped operators.
- INCIDENT (process management): launching with `cd ... && nohup python ... &` backgrounds a SUBSHELL, so `$!`
  recorded the subshell PID; `kill $PID` then killed the subshell and the python child survived.  Orphan PID 2563
  (continue_Re.py, the coarse-artifact Re continuation) ran ~11:15-15:31 at 100% of one core, writing to
  logs/cont_Re_down.out.  Audit of all other logs: every other run's log stops at its recorded stop time; no other
  orphans.  Impact: WALL-CLOCK times recorded 11:15-15:31 are inflated ~2x (31-min steps, '6 s matvec', '25 min GMRES');
  iteration counts and all scientific conclusions unaffected.  Uncontended matvec on 32x64x24: 0.45 s.
  Fix: scripts/launch.sh (PID = python process itself) and scripts/stop.sh (kills the process and its children).
5560

## Session 25b: Keller first step stalled (2026-10-21)
- Run PID 5560: the first arclength corrector from the bifurcation point did not complete in 32 min (4 preconditioner rebuilds, i.e. GMRES > 40 its each solve). Stopped with scripts/stop.sh 5560.
- Diagnosis: the streak preconditioner is *exact* at the 2D base, so at eps_c it is singular along the critical mode phi (lambda = 1.4e-4); M^-1 amplifies phi ~1e4. Rebuilding gives the same M (mean flow unchanged by a phi perturbation), so rebuilds were wasted.
- A bordered (Schur-complement) preconditioner alone does NOT fix it: M is block-diagonal in kx, gp lives in kx = 0 and the tangent phi in kx = +-alpha, so the Schur complement is identically 0 at tp = 0. Code now detects this and falls back to diag.
- Fix: rank-one Sherman-Morrison deflation M' = M + sigma u r^T/|r|, r = M^-1 phi (PrecondCache.deflate); skipped automatically when |r| < 10. Relaunched with KELLER_RESUME=0.0036220 (log logs/keller_a05g2Re600_r2.out); arclength now logs GMRES its per corrector iteration.
- Ledger correction (before it was published): an earlier session summary said the streak-coupled real eigenvalue went -0.0335 -> -0.0113 -> +0.0072. The logs do not show this. The printed real eigenvalues at eps <= 0.0034 are the eps-independent viscous modes -0.00708 and -0.01120 (= -(a^2+g^2+pi^2/4)/Re). The secant seed -0.01133 is unsubstantiated; it affects only the secant starting point, and the secant converged. RESULTS_IX1.md is written from the logs.
- Run r2 (PID 5817) stopped. The first corrector iteration with diag bordering took 265 GMRES its (info=1). |M^-1 phi| = 16 only, so the rank-one deflation was not the issue. The rebuild after it showed |M^-1 phi| = 0.41, meaning the mean flow had moved: the step slid along the 2D branch. Second iteration: |G| 6.7e-3 -> 1.6e-3, GMRES 800 its unconverged.
- Diagnosis: with tangent (phi, 0) at a Z2 pitchfork, k = (-M^-1 gp, 1), the direction along the symmetric branch, is an exact null vector of the diag-preconditioned bordered operator at delta = 0 and an O(delta) near-null vector of the true one. Also, the predictor residual is dominated by the quadratic term (1/2) D2G[phi, phi] (rms 6.7e-3 at ds = 0.01), not delta*J*phi.
- Fix (r3): (i) Keller second-order predictor w2 = -M^-1 (non-alpha part of G(x_c + d phi)); this is exact because M is the exact Jacobian on the kx = 0, +-2 alpha blocks of the 2D base. (ii) Two-level Nicolaides deflation of k inside GMRES (continuation.arclength(coarse=True)). The rank-one preconditioner deflation is kept in the code but not used. Log: logs/keller_a05g2Re600_r3.out.
- r3 (PID 6222) stopped after the predictor line: "Keller predictor ds=0.01: |G| first-order 6.700e-03 -> second-order 1.660e-01". Offline scaling test: the kx = 0 response w0 ~ 940 ds^2, so the expansion is valid only for ds <~ 1e-3. At ds = 3e-4, the second-order predictor leaves residual 1e-5 in kx = alpha and <= 1e-7 elsewhere.
- **BUG (found by that test): integer truncation of wavenumbers.** `(fftfreq(N)*N).astype(int)` gives 6 for 6.999..., at N = 24 and 48.
  - Effect: the kz -> -kz permutation in precond.py was wrong. The preconditioner was exact on kx = 0 (6.6e-12) but O(1)-wrong on every kx != 0 harmonic (81 at m = 1, ~1 elsewhere).
  - The forward blocks were exact (4.5e-12); the bug was only in the negative-harmonic path and the eigenvector-to-field map.
  - Fixed with np.rint in precond.py, mapped.from_uniform, and the spectrum printouts in keller_switch, ssp_mapped, refine_and_analyse and bounds_dryrun. All harmonics are now exact to <= 2.4e-11.
  - Not affected: Newton residuals and converged states (the solver core uses float wavenumbers), and the block eigenvalues (recomputed at eps = 0.0034, eps_c and 0.0038, identical).
  - The 2026-10-21 note calling the secant seed -0.01133 "unsubstantiated" is itself corrected: it is the 6th symmetric-sector eigenvalue at eps = 0.0034 (the logs printed 5).
  - Earlier "precond_test.log: exactness 5.55e-12" was at Nx = 16, Nz = 24 on the alpha = 1 box. It should have failed there too, since Nz = 24, unless the test vector had no kx != 0 content. Not re-investigated; superseded by the per-harmonic test (scratchpad diag_M.py), which should become a gate.
- r4 (PID 6446) stopped after one corrector iteration. Predictor at ds = 1e-3: |G| 6.9e-5 -> 1.75e-4. The corrector needed GMRES 800 its (true rel res 1.4e-7), and the coarse correction gave beta = +893 (q jump ~900), which is unphysical.
- **Lyapunov-Schmidt normal form computed** (scratchpad lyap_schmidt.py; exact polarisation D2G since G is quadratic; dense SVD of the alpha block):
  - sigma_min of the alpha block = 2.30e-5 (next 1.41e-2), with left/right singular vectors psi, v; |<v, phi>| = 0.9999997.
  - mu = psi.D2G[x_q, phi] = -0.704 + 1.362i; c3 = psi.D2G[phi, w2] = -7.68e-3 + 1.49e-2i.
  - c3/mu = 1.091e-2 - 1.7e-14 i (real, as it must be: a consistency check).
  - Exact pitchfork at q_c* = 0.3619063 (eps_c* = 0.00361906).
  - Branch: q - q_c* = -1.091e-2 a^2 (a = coefficient of unit-norm v). **SUBCRITICAL**: the 3D branch lies at eps < eps_c, i.e. heads toward eps = 0.
  - |x_q| = 250 (lift-up), |w2| = 2.45.
- Why the arclength switch was degenerate: the tangent (phi, 0) at a pitchfork makes the bordered system singular along the symmetric-branch direction, and |x_q| = 250 makes that direction dominate. The rhs-eigenvector phi is not the null vector of the Newton map (|J phi| = 0.017 vs sigma_min = 2.3e-5).
- New approach: the normal-form initial guess x_c + (q_a - q_c) x_q + a v + a^2 w2 at fixed q_a = q_c* - 0.0109 a^2, then Newton at fixed q_a with the preconditioner rebuilt at the matching mean flow.
- ls_switch.py (PID 6745, logs/ls_a05g2Re600.out) reproduced the normal form (c3/mu = 1.09143e-2, imag/real 1.6e-12). Ansatz residual rms at a = 0.1/0.2/0.4/0.8/1.6: 8.2e-6 / 1.7e-5 / 4.3e-5 / 1.5e-4 / 8.5e-4.
- **First 3D equilibrium of forced Waleffe flow on the resolved grid (32x64x24, a = 0.6):**
  - eps = 0.00360160: Newton 2 its (4.3e-5 -> 2.9e-10 -> 1.1e-14); GMRES 11-14 its with the fixed preconditioner. E3d = 1.172e-6; amplitude <x - x_c, v> = 0.4001 (target 0.4).
  - eps = 0.00357977: E3d = 2.639e-6 (ratio 2.25 = 1.5^2, as for a pitchfork); amplitude 0.6002.
  - The branch lies at eps < eps_c: subcritical, as the normal form predicted.
- ls_switch stopped after step 6 (eps = 0.00321520; PID 6745) to add the inexact-Newton forcing term. The last corrector iteration had been running GMRES to 800 its against the round-off floor (rel res 3e-5 at |G| = 3e-10), about 6 min per step plus a preconditioner rebuild. Resumed with LS_RESUME=1, LS_FORCING=1e-3 (logs/ls_a05g2Re600_r2.out).
- 3D branch continued from eps = 0.00321520 to eps = -0.00009946 (crossing) with eps monotonically decreasing and no fold (consistent with R1, registered before). E3d grew 2.7e-5 -> 2.65e-4; deps/ds drifted -9.96e-3 -> -9.55e-3. With the forcing term, steps took ~1-4 min.
- Near eps ~ 0 GMRES degraded: the last arclength corrector iterations hit 800 its, and Newton at eps = 0 needed 202, then 800 (rel res 3e-4). The streak preconditioner ignores wave-mean coupling, which grows with E3d.
- Newton at eps = 0 inside ls_switch: |G| 7.5e-5, 7.1e-5, 7.6e-7, 2.3e-10, 1.6e-10. It then crept at the round-off floor (GMRES rel res 0.69 at 800 its, because newton_fixed had no forcing term). Stopped (PID 7341). The final iterate was not saved, a design flaw now fixed: newton_fixed gains forcing=, stall=, and save= is used.
- Re-polishing from x3d_last (eps = -0.0000995) with scripts/polish_eq.py (log logs/polish_EQ_a05g2Re600_32x64x24.out).
- Refinement Nz 24 -> 32 (logs/refine_EQ_Nz32.out). The same state persists (Newton 2 its, |G| 8e-13). Relative changes: E' 7.8e-5, D 5.2e-5, E3d 3.0e-5. **R3 FAIL** for E' and D (predicted <= 1e-5). Scored in amendment 2 before further runs; R3b registered.
- Nz 32 -> 40 run (PID 8534) stopped and logged as aborted (logs/refine_EQ_Nz40_aborted.out). The interpolated residual (7.3e-5) was as large as for 24 -> 32. Diagnosis: refine_mapped dropped the s-Nyquist mode (4e-6 of the state), so it was not an identity even on the same grid (residual 7.25e-5 for A -> A).
  - Impact: only the Newton initial guess. The invariants come from states converged on each grid, so the R3 score stands.
  - Fix: exact copy when Ny is unchanged; coarse Nyquist split +-1/2 when upsampling. Interpolation residuals are now 1e-12 (identity), 4.8e-7 (Nz 32 -> 40) and 1.1e-6 (Ny 64 -> 96).
- Note: the s-spectrum shows a slight uptick at the s-Nyquist mode (9.2e-8 -> 1.9e-7). s is not dealiased (dealias_s=False). To be watched in R2.
- Reference build 32x96x40 (PID 8971) OOM-killed by the cgroup at anon-rss 6.1 GB during the first Newton iteration (dmesg). Falling back to 32x96x32. 32x96x40 needs the rented machine.
- Reference 32x96x32 (PID 9089) stopped after >1 h in the second linear solve. Newton reached |G| = 1.0e-8 after 1 iteration; iterate saved to results/refine_EQ_a05g2Re600_ref_32x96x32/xB.npy. The GMRES stall at |G| ~ 1e-8 with the complex64 preconditioner is not understood; to investigate. It was also halving the speed of the W4 eigen run (2 cores). py-spy showed scipy gmres applying psolve after the matvec, i.e. left preconditioning, which confirms the earlier diagnosis behind the switch to explicit right preconditioning.
- W4 eigen run (PID 9097) stopped after 2 h with no output. A timing probe run while it was active showed 10 s per linearised step, an artefact of two processes oversubscribing 2 cores. Uncontended: 0.25 s per step (dnonlin 0.09, CN 0.09, project 0.06). Stopping was premature (the progress was lost). Relaunched alone with dt = 0.04, T = 4, k = 10 (logs/eig_EQ_32x64x32_r2.out). Lesson: never run two 2-thread jobs together on this sandbox when one of them is long.
- Re continuation (PID 10637) was OOM-killed at 6.1 GB after Re = 580 (dmesg). Cause: on a preconditioner rebuild the old factorisation (2.9 GB at 32x64x32) was still referenced (pcache.Minv and the local Mx/Minv), so two existed at once, plus the GMRES workspace (scipy allocates (restart+1) x n up front; restart = 800 means 1.3 GB). Fixed: the old preconditioner is released and gc'd before a rebuild; local references are dropped; default GMRES restart is 300 x 3 cycles. Resumed with RESUME=1 from Re 590/580.
- Incident: `pkill -P $$` (meant to clear stale children) killed the tool shell itself (exit 144). Nothing else was affected (no python running). Same class of error as the session-24 pkill -f incident: use scripts/stop.sh PID only. Also: a diagnostic piped through `| tail` hit the 30-min background limit and lost all output. Always log to a file via launch.sh.
- Diagnostic (scripts/diag_arclength_step.py, logs/diag_arclength_step.out): at Re 396 the corrector's first two solves took 11 and 20 GMRES its, but the third (|G| ~ 1e-9) ran for hundreds. Inexact Newton leaves the residual in the hardest-preconditioned directions, and tol = 1e-10 was far below the grid accuracy (~1e-4 at Ny = 64). Fix: continuation tol 1e-9, GMRES capped at 100 its per corrector solve, rebuild only above 150 its (rebuilds did not help). Stopped PID 11754; resuming the continuation from Re 416/396.
- Continuation stalled at Re 316 (step at ds 0.2, then 0.1, corrector failed). Diagnosis:
  - Preconditioner benchmark at the Re 316 state (logs/bench_precond_Re316.out): block-diagonal 21 its (dG/dRe rhs) and 25 its (random rhs) to 1e-6. Harmonic SGS (new, precond.HarmonicSGS): 10-12 its but about the same wall time. Not the bottleneck.
  - Inverse iteration (logs/invit_Re316.out): smallest |eig(J)| ~ 0.25, 0.33 +- 0.16i. J is NOT near-singular; the it-0 value 1e-4 was a random-start artefact. No bifurcation near Re 316.
  - Logged corrector (logs/diag_arclength_step_Re316.out): |G| 1.3e-3 -> 3.2e-6 (12 its) -> 2.1e-8 (100 its, rel res 6e-3); then 100 its gave rel res 0.94. Inexact Newton leaves the residual in a few lift-up/non-normal directions where Krylov is slow, and tol = 1e-9 was 1e5 below the grid accuracy.
  - Fix: continuation tol 1e-8 (accept < 1e-7). Polish only the kept states (fold, endpoints) with large Krylov budgets.
  - Note for the proof stage: these slow directions are where the approximate inverse must be accurate.
- Container restarted around Re 276 -> (step 2 retry at ds = 0.1). Saved states (Re 296, 276) persisted; only the in-progress step was lost. Resumed (r5).
- r5: corrector failed from Re 276 at ds 0.2 and 0.1 (the saved Re 276 state is at |G| = 7e-8, near the 1e-7 acceptance). The reachable residual floor rises with E3d. Relaunched (r6) with CONT_TOL=1e-7 (accept < 1e-6; grid error ~1e-4) and corrector logging on.
- r6 corrector history at Re 256: |G| 5.2e-3 -> 1.3e-4 -> 4.1e-7, then 9 iterations of 100 GMRES its each gaining only ~10% (rel res 0.9). Added stall-acceptance to arclength (accept if |G| < 10 tol and not halving). Relaunched r7 from 276/256.
- r7: from Re 236 the step at ds 0.2 oscillated (|G| ~ 1e-2, no damping), and at ds 0.1 it stagnated at |G| ~ 3e-6 (GMRES rel res 0.99 per 100 its). The stagnation floor rises with E3d (4e-7 at Re 256, 3e-6 at 226). Accepting larger residuals is unsafe: the residual sits in the directions J^-1 amplifies (1e3-1e4). Relaunched r8 with the harmonic SGS preconditioner (mmax = 2) and a damped corrector (backtracking).
- r8 (SGS precond): from Re 236 at ds 0.2 the corrector needed damping 0.25 -> 0.0625 -> 0.0156 with |G| stuck at ~7e-3. Interpretation: the predictor is outside the Newton basin, consistent with a fold near Re ~ 220-235 (|dRe/ds| had started to decrease). Added fail-fast (damping < 0.1 -> return failure) and a DS0 override. Relaunched r9 with DS0 = 0.05.
- **ROOT CAUSE of the late-Newton GMRES stagnation (and a CORRECTION):**
  - scripts/resid_spectrum.py: 97% of the stuck residual lies outside the projected subspace (non-symmetric / non-solenoidal / aliased), peaking at the s-Nyquist mode.
  - scripts/test_projected_precond.py (logs/test_projected_precond.out): P is idempotent (1e-14), J = I on range(I - P) (3e-14), but the streak preconditioner has |M^-1 v - v| = 0.81|v| there. It is not symmetry-projected, and on the non-symmetric sector it acts like the unstable streak linearisation.
  - Same system, same rhs: unprojected M took 201 its (rel res 0.14), |G| -> 1.1e-7; projected P M^-1 P + (I - P) took 24 its (rel res 9e-7), |G| -> 5.1e-10 in one Newton step.
  - Every unprojected update had injected junk outside the subspace, which reappeared as residual.
  - **The earlier notes attributing the stagnation to "lift-up non-normal slow directions" were WRONG.** That was a plausible story that I did not test; the data now show the cause.
  - Fix: the projected preconditioner is the default in StreakPreconditioner and HarmonicSGS.
  - Probably also explains the info=1 / round-off-floor behaviour at the end of every Newton solve since session 24.
  - Unaffected: converged states and refinement scores (residuals were checked directly). The "1e3-1e4 amplification" in R2 rests on states converged on each grid, so it stands, but its lift-up interpretation is now unverified.
- Probes (scripts/newton_Re_probe.py, logs/newton_probe_Re224.out): Newton at fixed Re 223.54 from the Re 224.54 state converged (|G| 1.6e-3 -> 1.5e-11 in 4 its; |dx|/|x| = 1.2% for dRe = -1). Newton at Re 221.54 stalled (damping 0.002). Arnoldi on J^-1 at Re 224.54 (scripts/smallest_eigs.py, logs/smalleig_Re224.out): smallest eigenvalues of J are 0.149, -0.454, 0.627, 0.66 +- 0.36i (residuals <= 3e-8, all in the symmetric subspace), so J is not near-singular there. The block inverse-iteration estimates (inverse_iter.py) were unreliable, including the '~0.25 at Re 316' reading. Resuming the arclength continuation from 224.54/223.54 with ds = 0.0106 (r11).
- Continuation r11 went round the fold and up the other member of the pair to Re 612.74 (stopped by the watcher). The second member at Re ~ 600: E' ~ 0.340, E3d ~ 4.75e-4, D/Dlam ~ 0.235 (the first member at 600: E' = 0.176, E3d = 2.58e-4, D/Dlam = 0.528). Bug noted: the '8 steps past fold' stop only tested on the fold step itself. Polishing EQ2 at Re = 600 from a linear interpolation of the 592.74 and 612.74 states.
- **CORRECTION (amplification claim).**
  - EQ1 Ny 64 -> 96 recomputed at Nz = 32 with the fixed (projected) preconditioner (logs/refine_EQ1_Nz32_Ny96.out): rel changes E' 1.93e-5, D 1.28e-5, E3d 7.97e-6. Interpolation residual 1.13e-6, state change 1.04e-5.
  - EQ2 Ny 64 -> 96: residual 1.9e-6, state change 8.9e-6, invariants <= 3.4e-6.
  - So truncation-to-state amplification is ~5-10x, NOT the "1e3-1e4 (lift-up)" stated in amendment 3, RESULTS_IX1, the session-25 project doc and TARGET_IX3 (K6). That figure compared spectral-tail size (1e-7) with invariant changes measured from an Nz = 24 baseline, which is itself under-resolved: Ny refinement at Nz = 24 gave 1e-4, at Nz = 32 2e-5.
  - Conclusion withdrawn. Consequence for the CAP: no evidence of ||J^-1|| ~ 1e3-1e4; K6 less likely.
- to_uniform target A at 32x96x40 (PID 465) OOM-killed at 6.1 GB during the preconditioner build: each block was assembled in complex128 before the cast to complex64. Fixed: blocks are assembled directly in complex64 when single=True. Relaunched at 32x80x40.

## Session 26 (2026-11-13/14): review of v0.5.0, second-generation verifier, cloud packaging (v0.6.0)

- Review (project doc REVIEW_v0_5_0_dicehub_readiness_2026-11-13): target still open; the v0.5.0 run plan was not runnable as written.
  - V_N reaches |m| = 38 (margin 1.25); the planned 48x80x64 solver grid carries |m| <= 15, so the streak-preconditioned column solves could not represent their own right-hand sides.
  - `verified_CL_scalable` would not survive target-A sizes (cond() of the full matrix, two factorisations, dense mass matrix, dense Gram conversions, serial loops).
  - Float measurements: eta = ||L^-1 E||_H = 1.12e-6 = 238 delta; sigma_2(L^-1) = 3.9e3 against sigma_1 = 1.92e5. The large norm is ONE direction (fold eigenvalue x non-normality). The feasibility note's "not a near-zero eigenvalue" is misleading and is corrected here.
  - A wrong guess of mine, kept: I estimated columns would need |n| ~ 90 from critical-layer scaling. The scalar proxy gives |n| <= 31-38.
- Built (all gated, see CAP_GATES.md): cap/scale.py (orbit-by-orbit basis, parallel assembly, one in-place LU, parallel certificates with checkpoints), CL_fast2, eta bound, fixed-point test in eta, proof-basis polish, s_minus by perturbation, run.sh + scripts/run_targetA.py.
- Polish of target A on band (13,28,18): ONE chord step, in-band residual 4.75e-9 -> 1.95e-17; rigorous delta 4.752e-9 -> 2.261e-11; ||u1 - u0||_H <= 1.129e-6 (equals the float eta, as it should); s_minus <= 1.164980. Done in the sandbox in 12 minutes; the 48x80x64 solver-grid refinement is no longer needed.
- Gate S5, first run: soundness held (r* >= d) but the registered tightness criterion r* <= 3d FAILED (r*/d = 5.49): the Lax-Milgram bound delta/c on ||L_mu^-1 E|| was loose by 5x. Fix: bound it a posteriori with a certified numerical solve z~. Rerun: r*/d = 1.30, PASS. Both logs kept.
- Realised while sizing the pilot: with one huge singular value in K, the first-order bound on the column-error part of C would need column errors ~1e-8 relative, which the proxy says the 128^3-grid bands cannot deliver (1e-5 to 2e-6 for the highest kx). Fix: duality. (phi_i, x_j - x~_j) = <rho_j, y~_i> + <rho_j, y_i - y~_i>; the first term is computed (rounding level by Galerkin orthogonality), the remainder is <= ||rho_j|| eta_i, second order. Same for q. ||I - RA|| at laminar Re = 10: 2.0e-7 -> 2.8e-11.
  - This was found by estimate, not by a failed run. Whether the remaining requirement is met at target A is exactly what the pilot stage measures (registered: CV-f).
- Not tested at scale (cannot be, 7 GB): LAPACK on an 80k x 80k matrix through scipy; 48 forked workers; the target-A columns themselves. The run is self-checking: bad columns give large certificates and the pilot stops the run after about an hour.
- Timing at the real configuration (sandbox core): one column-pair certificate 51 s and 2.7 GB (128^3 ball grid); one float matrix column 0.52 s; basis of 79,613 functions 49 s.

## Session 27 (2026-11-16/17): the cloud run

- Run on Scaleway (32 vCPU, 132 GB, Ubuntu 24.04). Two false starts (run.sh as root; disk full at the first checkpoint, 47 min lost), then a complete run of 8.07 h.
- RESULT: the fixed-point test closed. C_L <= 2.4012e5 (1.25 x float), eta <= 1.4082e-6, 4 C_L C_B eta <= 0.6799, r* <= 1.799e-6, distance to laminar >= 14.72. Details and reviewer checklist: docs/RESULTS_IX2_targetA.md.
- Scores (amendment 17): CA-CL, CV-eps, CV-f, CV-cost pass; CV-eta and CV-FP FAIL (margin 0.68 instead of <= 0.1); W3 FAIL (79,613 unknowns, not <= 2e4).
- Why the margin is thin: the interval radius of E (double precision) at low wavenumbers, 6.5e-13 in H* against a true in-band E of 2e-17, amplified by ||R_X K||. Not anticipated. Remedy: E in extended precision; needs stage 3 again.
- My error, costly: per-worker memory was measured as peak RSS, which counts the shared columns (12 GB instead of ~3 GB), so stage 5 ran 4 workers instead of 32. About 5 h of rental wasted. Fixed (v0.6.2).
- Untested-at-scale paths that worked first time: dgetrf/dgetrs on 79,613 x 79,613 through scipy (184 s + 74 s), 32 forked assembly workers.
- Prior art re-checked 2026-11-17 (web search): nothing new on shear-flow ECS proofs or Re_G upper bounds.
- Status wording to keep: "computer-verified, subject to human review". Not a theorem yet.

## Session 28 (2026-11-17): paper draft; extended-precision residual (v0.6.3)

- Paper draft written as a Claude doc ("A computer-assisted proof of a nontrivial steady state of Waleffe flow at Re = 250 (draft)"); pointer and to-do list in the project doc PAPER_DRAFT_targetA_2026-11-17. It reports one execution and says so.
- Built cap/hires.py: E in 256-bit Arb (divergence form, Kronecker-substitution convolution with acb_poly, Leray projection in Arb, then conversion to balls). 24 s for the target-A state. The driver computes both enclosures, stops unless they intersect everywhere, and bounds eta with both (plan addendum section 6).
- Measured at target A: delta 2.2606e-11 -> 2.2556e-11; H* norm of the radii 9.0e-13 -> 1.6e-26; true in-band E 2.7e-17 in H* (the float estimate 2e-17 was right).
- A test of mine was wrong twice before it was right (kept): T3 first demanded an absolute radius ratio < 1e-6 (wrong for a state that is not a solution; the right criterion is radius at midpoint-rounding level), and T4 first compared an Arb enclosure's upper distance with a tight radius (two enclosures of the same number must intersect, not nest). The code under test was not changed.
- Correction of an earlier estimate: "extended precision would give eta about 9e-8, test about 0.04" subtracted only mu*||R_X K||*dq from the logged eta. The same dq also enters through |eps|_2*||K||. Redone from the log and the returned certificates: eta about 1.6e-8 (1.1e-8 to 2.3e-8), test about 0.008. Registered in amendment 18. The Eta-dependent rounding terms could not be evaluated (columns stayed on the first server).
- Correction of an earlier time estimate: I told the user "one 3-hour run". From the measured throughput of run 1 (0.27 columns/s with 32 workers, memory-bandwidth bound) the certification stage alone is about 4.8 h; the forecast is 6 to 8 h.
- Gate S7 registered (amendment 18) and then run: pass (amendment 19). bash run.sh tested end to end in a scratch copy (Python 3.12, shipped wheels) up to the stage-2 memory stop.
- Not tested: stages 3 to 6 at target A with the new residual (cannot be, 8 GB). The run reports both test values, so a surprise in the Arb route cannot hide a reproduction of the 2026-11-16 route or the reverse.

## Session 29 (2026-11-18): second cloud run returned

- Run of 2026-11-17 on Scaleway (16 vCPU, 132 GB), bundle v0.6.3, band (48,35,24), 84,366 functions, 13.42 h, no incidents. Archive sha256 f375cd12...ca1e.
- RESULT: both routes closed. Double-precision E (the 2026-11-16 route): 4 C_L C_B eta <= 0.6401. Arb E: eta <= 5.7225e-9, test <= 2.677e-3, r* <= 5.727e-9, no other solution within 8.544e-6. C_L <= 2.3267e5 (1.21 x float).
- Checked here: the certificates file reproduces the logged maxima and l2 sums; C_L recomputed from the logged norms agrees to 12 digits; test value, r* and r+ recomputed in Arb from the logged C_L, C_B, eta agree; state hash, mu and c are identical to run 1; stage-1 numbers on the server equal the sandbox values.
- Scores (amendment 20): eight of nine pass. FAIL: time (13.4 h against "at most 10 h"; my estimate was 6 to 8 h). My advice that fewer cores would cost little time was wrong: throughput is roughly proportional to cores.
- My eta estimate (1.6e-8) was pessimistic by 2.8x because I kept rho_E fixed; most of rho_E was the radius of E.
- Wording to keep: this is a repeat with the same code on a different trial space and machine, not an independent implementation. Status unchanged: computer-verified, subject to human review.

## Session 30 (2026-11-18/19): paper to LaTeX, reference and arXiv checks, deposit preparation, handoff v10

- Paper built as LaTeX/PDF (12 pages), author Pete Salmond, DOI 10.5281/zenodo.24333833 on the title page. Sources in paper/.
- Reference check at source found a miscitation of mine (van Veen 2015) and one citation I could not locate at all (Waleffe 2006, removed). arXiv search found no competing proof; it did find the nearest numerical analogue, van Veen & Goto 2015 (3D Kolmogorov flow, edge state, saddle-node), which the paper had not cited. Ledger part F.
- The introduction now says outright that the torus problem is 3D Kolmogorov flow in a symmetry class.
- One-page summary drafted.
- Not checkable from the session: whether the DOI resolves (the record may still be a draft).
- v0.6.4 is the deposited bundle and is frozen. v0.6.5 adds HANDOFF_v10.md, paper/, ledger part F and these notes; no code change.
- Handoff v10 orders the next work so that an error in the unreviewed proof does least damage: A0 cold audit, A1 energy-stability lower bound (independent of the proof), A2 lower the bound toward the fold (same pipeline), then new analysis.

## Session 31 (2026-11-19): A1 bracket, A0 audit, A2 target at Re = 224 (v0.6.6)

- Author's answer at the start: Zenodo record published.
- The author first asked to skip the audit ("we are assuming we have something and carrying on to save time"); recorded in amendment 21. Later in the session the author asked for it after all; it was done before the A2 forecast was registered (amendment 24).
- A1 (independent of Theorem 1): verified Re_E in [7.694439987815, 7.694439987824] for the box; critical mode streamwise-invariant, spanwise wavenumber 2; validation against arXiv:2503.04005 (6.8775 against "≈ 6.88" for their box). Own Arb code (`energy/`), LDL^T pivots for positive definiteness, Gershgorin-type tail. 0.2 s. Prediction E2 FAILED (I guessed >= 8.00). Ledger part G, amendments 21, 22.
- A0: analysis re-derived line by line, trusted modules read, nine numerical attacks. No finding that breaks an inequality. Findings: numpy complex multiply DOES use FMA (docstring and paper wrong; bound re-derived, 2.42u < 4u); np.abs(complex) is good to 2.2u, not 1u (assumption unstated; every use has slack); the s_minus branch-and-bound is not part of run.sh (re-run today: bit-identical); smaller items held by slack; two defects in first-generation code that the runs do not use. `docs/AUDIT_A0_2026-11-19.md`. Only change to a trusted module: the comment in cap/ball.py.
- A2: target name as a parameter (gate: Re = 250 stage 1 and the self-test reproduce exactly); continuation in the proof basis from 250 to 224 (`scripts/cont_proof.py`); Lambda = 2.11e5, 2.88e5, 4.23e5, 5.17e5, 7.54e5 at 240, 230, 226, 225, 224 (30% below the square-root law of the handoff: C2 FAILED, favourably); target Re = 224 polished (delta <= 2.4483e-11), s_minus <= 1.162534, N = 3905; forecast test value 0.020; registered (amendment 24). Not run: needs the cloud machine.
- Reading the run-2 log before registering showed two errors in handoff v10's A2 formula: eta is about Re*delta (fold direction 3%), and the C_L slack grows like ||L^-1||^2.
- Prior art re-checked (two extended searches): nothing overlapping. New neighbour: Jaquette (NJIT), steady-state CAPs for axisymmetric NS with swirl in a no-slip cylinder.
- Working practice note: two long waits were interrupted by the author; background jobs plus short status messages work better than foreground sleeps.
- Not done: the Re = 224 cloud run; paper v2; the free corollaries (larger boxes, rigorous dissipation) listed in HANDOFF_v11.md section 2.

## Session 32 (2026-11-20): paper version 2; instability criterion (v0.6.7)

- Author's request: (1) a second version of the paper with the audit corrections, the bracket and the free corollaries; (2) the instability proof.
- Observables (new, rigorous, conditional on Theorem 1): D(u)/D(U_lam) in [0.44377553658, 0.44377553717], E(u)/E(U_lam) in [0.3162841942, 0.3162841963]; two independent enclosures of D (gradient norm; energy balance) intersect. Arb only, from the state file. `scripts/observables.py`.
- Paper version 2: `paper/waleffe_re250_cap_v2.tex/.pdf`, 16 pages, generated from version 1 by `paper/make_v2.py` (asserted substitutions) plus `paper/v2_new_sections.tex`. Version 1 files untouched. Not deposited; DOI and bundle hash are macros to fill. One citation added (Rajkotia-Zaheer & Goluskin), checked at the arXiv page.
- Instability. Prior art: ledger part H (nothing for shear-flow coherent structures; standard routes are eigenvalue counts and validated eigenpairs). Chosen route: the sign of det(G - mu C). Theorem 2 of `docs/INSTABILITY_PLAN.md`, written before any code: det R < 0 (R the verified approximate inverse) implies a real positive eigenvalue of the linearisation at the exact solution. The passage from ubar to the exact solution costs nothing: it uses r* < 1/(2 C_L C_B), which the fixed-point test already gives.
- Float evidence (band (8,20,10)): at Re = 250 five unstable eigenvalues, 0.0573 +- 0.3014i, 0.0357, 0.0157 +- 0.9925i; at Re = 224 five, 0.0560 +- 0.2704i, 0.0247, 0.0185 +- 0.9102i. One real in each case; determinant negative in three float evaluations. The near-singular (fold) eigenvalue is stable: -0.0127 at 250, -0.0065 at 224.
- Rigorous sign routine `cap/verify.py: det_sign` (verified LU of an exact float matrix); 354 of 360 random cases verified, none wrong. Called in `scale.bounds`, reported by `scripts/run_targetA.py`. Self-test: +1, existing numbers unchanged. Stage 1 and 2 at Re = 250 unchanged.
- LIMIT: the cloud runs did not keep R or A. The sign for the state of Theorem 1 needs one more run.
- Controls through the full rigorous chain (`scripts/instability_control.py`): parallel flow sqrt2 sin(3 pi y/2) e_x at Re = 30: verified sign -1; float spectrum on the same band: 7 unstable, 1 real. First attempt on band (21,16,5) FAILED to verify the inverse (column-error part of ||I - RA|| was 1.109; log kept as `logs/instability_control_h3_Re30_band21_16_5_FAILED.log`); band (21,26,5) gave 4.8e-7.
- Second control, the same flow at Re = 25 (unstable through one complex pair only): verified sign +1, float 2 unstable, none real. The criterion is silent there, as it must be.
- Mistakes: reported a background job as running when it had crashed at once; first paper build failed on an anchor copied across a line break.

## Session 33 (2026-11-24): preparing the deposit of paper version 2 (v0.6.8)

- Author: deposit version 2 first; the cloud run later.
- The one unconfirmed citation detail was checked at the publisher's page: J. Fluid Mech. 1026, A8; the label changes from (2025) to (2026).
- Abstract wording tightened ("no error that affects an inequality"). Paper date 24 November. No code change.
- Bundle v0.6.8 built for the deposit; the deposit copy of the paper source fills the bundle hash (and the new DOI once Zenodo has reserved it). `docs/DEPOSIT_v2.md`.

## Session 34 (2026-11-26): the Re = 224 run came back and closed

- Author returned `targetRe224_results_2026-11-25_1652.tar.gz` (sha256 b02928ac…2f17). Run of 2026-11-25, 16 cores, 9.49 h.
- Fixed-point test closed: 4·C_L·C_B·η ≤ 0.1226, r* ≤ 5.58e-8, so Re_G ≤ 224. Sign of det(G − μC) verified −1: a real positive eigenvalue. Statements in `docs/RESULTS_A2_targetRe224.md`. One run, not human-reviewed.
- Scores (amendment 27): nine of eleven pass. R3-η and R3-FP failed: η is 5.40e-8, forecast 7.6e-9, criterion 2e-8. The fold term of η was fitted to one point with a guessed exponent. Kept verbatim. The "η hardly grows toward the fold" finding is withdrawn.
- Mistake of the audit, found now (F10): the double `c` is rounded to nearest, above the true value by 2e-17 relative in both runs. Covered by slack in every use (first-order accounting). Corrected in a separate commit after the filing.
- The results archive records no source hash. To add to `run.sh pack`.

## Session 35 (2026-11-26): paper version 3

- Author: version 2 was not deposited; write version 3 around the Re = 224 run. GitHub still holds the v0.6.4 state plus six commits of the author's (README, CITATION.cff, .zenodo.json, wheels); the results are not there yet.
- Prior art re-checked today (ledger part I): nothing overlapping; two papers to cite beside the criterion (Cao-Labora et al., arXiv:2601.23040, read at the abstract page; Breden–Cadiot–Zurek, arXiv:2603.27198, confirmed at the abstract page).
- Observables of the Re = 224 state: registered (amendment 28), computed, scored (amendment 29): D/D_lam in [0.4008839173, 0.4008839230].
- The proof of the criterion was re-derived step by step while it was written into the paper. Same author, same session: not an audit. One simplification: only the direction "singular matrix gives a kernel" of the finite-rank identity is used, so the paper proves only that direction. One addition: the bound σ < s₋.
- Paper: new title; Theorems 3 and 4 in the introduction; new Sections 9 and 10; consequences for both states; F10 and the failed forecast stated; statuses per theorem. 21 pages, no LaTeX warnings. Every number in the new table and theorems checked by script against `result.json` for the direction of rounding.

## Session 36 (2026-11-27): paper version 3 revised for form; DOI reserved

- Author: Zenodo reserved 10.5281/zenodo.24582046 for version 3 (the DOI does not resolve yet: draft). Requests: contents list off the abstract page; anything else out of shape; the abstract to hint at usefulness; clearer conclusions.
- Done: contents on its own page; abstract shortened (about 340 words with the status paragraph) with one conditional sentence on use; keywords and MSC 2020 codes; outline paragraph at the end of the introduction; "Conclusions and outlook" with a summary, "what the results are for, if they hold", and a "Checking" item; version history moved to the end of the last section; tables float after their definition (flafter) and the energy table stays in its section; one command per line in the code section. No theorem, proof or number changed.
- Bundle v0.6.10 supersedes v0.6.9 (never deposited): same code, revised paper source with the DOI.
