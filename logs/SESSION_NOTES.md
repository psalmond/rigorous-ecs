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
