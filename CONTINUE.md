# Continuing this work

One-page state of play for the author, collaborators, or a fresh session.

## Where things stand

| Item | State | Where |
|---|---|---|
| Rules, prior-art ledger, registered predictions | done; predictions hashed in `logs/REGISTRATION.log` before any run | `docs/` |
| Waleffe-flow spectral solver (Fourier³ via symmetric period-4 extension) | done; gates G1–G6 ALL PASS (run 2) | `src/ecs/waleffe.py`, `logs/gates_IX1_run2.log` |
| Newton–Krylov, arclength continuation, time-stepper eigensolver | done; eigensolver consistency check G7 passed (criterion set after the run; see notes) | `src/ecs/newton.py`, `src/ecs/continuation.py`, `logs/G7_eigs_timestepper.log` |
| DNS survey α = 1, γ = 2 | Re = 400 decays; Re = 600 and 1000 sustain 3D activity for 300 time units (24×48×24) | `logs/dns/` |
| Equilibrium search (IX-1) | **in progress**: SSP homotopy at Re = 400 | `scripts/homotopy_ssp.py`, `logs/homotopy_*` |
| CAP design (IX-2) | design note: energy/Hilbert (coercive + compact) framework, not ℓ¹ | `docs/CAP_PLAN_IX2.md` |

Incidents and decisions are logged verbatim in `logs/SESSION_NOTES.md`.

## Next steps

1. Finish IX-1:
   - obtain a 3D equilibrium at ε = 0;
   - refine to residual ≤ 1e−12;
   - check spectral decay (W2);
   - count unstable eigenvalues (W4);
   - continue in Re to the saddle-node (W1).
2. Floating-point dry run of the IX-2 bounds (coercivity margin, residual, inverse-norm estimate).
3. Interval arithmetic for the finite part (Arb). Use a rented machine if the finite block is above about 10⁴.

## Reproduce

```bash
pip install -r requirements.txt
python scripts/run_gates.py
python scripts/explore_dns.py 1.0 2.0 1000 0.3 300 24 48 24 1
python scripts/homotopy_ssp.py 1.0 2.0 400 16 32 16 0.03 0.0005 tag
```

## Practical notes

- The sandbox has 2 cores and 7 GB. One heavy job at a time is fastest.
- Kill processes by PID, never `pkill -f` (see session notes).
- Result files carry the grid size in their names.
