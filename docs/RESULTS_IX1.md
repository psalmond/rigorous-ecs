# IX-1 results ledger (Waleffe flow, floating point)

Evidence grade only. Predictions are in `PREDICTIONS_STAGEIX.md`, registered before any run. Failures and incidents are kept verbatim in `logs/SESSION_NOTES.md`.

## Solver

- Gates G1–G6 ALL PASS (`logs/gates_IX1_run2.log`). Run 1 had a G4 harness bug, kept.
- The G7 eigensolver consistency check passed. Its criterion was set after the run: values agree across T and dt, and match the exact Stokes decay rates.

## Equilibrium search: the route, including dead ends

| Step | Outcome |
|---|---|
| Newton from a Re = 1000 DNS snapshot (16×32×16) | stalled at \|G\| ≈ 1.8e−2 |
| Self-sustaining-process homotopy, Re = 400 (α = 1, γ = 2) | the first instability of the streaky 2D state is oscillatory. The steady sinuous mode is a near miss: max real eigenvalue −0.0053 at ε = 0.0075 |
| SSP homotopy, Re = 600 | real unstable eigenvalue +0.0232 already at ε = 4e−4 |
| Branch switch with Stokes Newton, restarted GMRES | failed |
| Time-stepper Newton, T = 4 / T = 15 | stalled / worse |
| **Diagnosis** | restarted GMRES stagnates on this operator; unrestarted GMRES converges (9e−9 in 550 iterations) |
| Branch switch with Stokes Newton, unrestarted GMRES | **converged quadratically** to a 3D state at ε = 4e−4 (E3d = 1.65e−5) |
| Arclength continuation ε → 0 | running |

## Predictions

| # | Outcome | Evidence |
|---|---|---|
| W1 | pending | saddle-node location in Re not yet computed |
| W2 | pending | |
| W3 | pending | `scripts/bounds_dryrun.py` |
| W4 | pending | |
