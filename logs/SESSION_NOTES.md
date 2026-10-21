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
