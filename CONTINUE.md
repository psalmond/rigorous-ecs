# Continuing this work

One-page state of play for the author, collaborators, or a fresh session. Updated 2026-11-18 (bundle v0.6.4).

## Where things stand

| Item | State | Where |
|---|---|---|
| Rules, prior-art ledger, registered predictions | current to amendment 20; hashes in `logs/REGISTRATION.log` | `docs/` |
| Waleffe-flow solvers, continuation, eigensolver | done (stage IX-1) | `src/ecs/`, `docs/RESULTS_IX1.md` |
| Target A: EQ1 branch at Re = 250, box 4π × 2 × π | state polished in the proof basis, band (13,28,18); rigorous δ ≤ 2.26e-11, s₋ ≤ 1.164980 | `results/cap_targetA/`, `logs/targetA_*.log` |
| Rigorous verifier, second generation | built; gates S4 (Re = 10, 40), S5, S6 pass | `cap/scale.py`, `cap/verify.py`, `docs/CAP_GATES.md` |
| Proof plan | v3 + v4 addendum (η-form test, rank-one column errors, polish, s₋ by perturbation) | `docs/CAP_PLAN_IX2_v3.md`, `docs/CAP_PLAN_IX2_v4_addendum.md` |
| **Target-A proof run** | **done 2026-11-16: the fixed-point test closed** (4·C_L·C_B·η ≤ 0.68; r* ≤ 1.8e-6). Computer-verified, not yet human-reviewed | `docs/RESULTS_IX2_targetA.md`, `results/targetA_run_2026-11-16/` |
| **Second run** | **done 2026-11-17 on a different trial space and machine.** The first route is reproduced (0.640); with E in 256-bit Arb the test value is 2.68e-3 and r* ≤ 5.73e-9. Same status: computer-verified, not yet human-reviewed | `docs/RESULTS_IX2_targetA.md`, `results/targetA_run_2026-11-17/` |
| Prior art (re-checked 2026-11-13) | target still open | `docs/PRIORART_LEDGER.md` part E |

Incidents and decisions are logged verbatim in `logs/SESSION_NOTES.md`.

## Next steps

1. **Human review** of the analysis and code, following the checklist in `docs/RESULTS_IX2_targetA.md`. Until then the status is "computer-verified".
2. Second run: done (see the table). No further cloud run is planned. If one is ever needed: throughput is roughly proportional to cores (16 vCPU: 13.4 h; 32 vCPU: about 7 h).
3. Paper draft: Claude doc "A computer-assisted proof of a nontrivial steady state of Waleffe flow at Re = 250 (draft)", updated with both runs on 2026-11-18. Before deposit: check the references, add the DOI, repeat the prior-art check.
4. Re-check prior art (R1), then the write-up. Rule: contact outside groups only with a major finding; a reviewed proof qualifies.
5. Follow-ons: rigorous energy-stability lower bound for the same box (two-sided bracket); rigorous unstable-eigenvalue count.

## Reproduce what is in the bundle (sandbox-sized)

```bash
pip install -r requirements-lock.txt
python tests/test_scale_basis.py                       # S6
python tests/test_hires.py                             # extended-precision residual (1 s)
python scripts/cap_gate_laminar.py 10                  # S4, Re = 10 (10 s)
python scripts/cap_gate_laminar.py 10 2.0 10 1e-4      # S5 (40 s)
python scripts/run_targetA.py --selftest               # the whole pipeline on a tiny problem (1 min)
python scripts/targetA_polish.py 13 28 18              # the polish (12 min on 2 cores, 3 GB)
python scripts/targetA_state.py                        # rigorous δ and s₋ of the polished state (15 s)
```

## Practical notes

- The sandbox has 2 cores and 7 GB. One heavy job at a time is fastest.
- `CAP_WORKERS` sets the number of worker processes (default: all cores).
- Never use `pkill`; use `scripts/stop.sh PID` or `bash run.sh stop`.
