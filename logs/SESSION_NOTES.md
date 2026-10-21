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
