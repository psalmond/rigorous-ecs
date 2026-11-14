# Continuing this work

One-page state of play for the author, collaborators, or a fresh session. Updated 2026-11-14 (bundle v0.6.0).

## Where things stand

| Item | State | Where |
|---|---|---|
| Rules, prior-art ledger, registered predictions | current to amendment 15; hashes in `logs/REGISTRATION.log` | `docs/` |
| Waleffe-flow solvers, continuation, eigensolver | done (stage IX-1) | `src/ecs/`, `docs/RESULTS_IX1.md` |
| Target A: EQ1 branch at Re = 250, box 4π × 2 × π | state polished in the proof basis, band (13,28,18); rigorous δ ≤ 2.26e-11, s₋ ≤ 1.164980 | `results/cap_targetA/`, `logs/targetA_*.log` |
| Rigorous verifier, second generation | built; gates S4 (Re = 10, 40), S5, S6 pass | `cap/scale.py`, `cap/verify.py`, `docs/CAP_GATES.md` |
| Proof plan | v3 + v4 addendum (η-form test, rank-one column errors, polish, s₋ by perturbation) | `docs/CAP_PLAN_IX2_v3.md`, `docs/CAP_PLAN_IX2_v4_addendum.md` |
| **Target-A proof run** | **not run yet**: needs about 75 GB RAM. One command on a cloud VM | `run.sh`, `docs/CLOUD_RUNBOOK.md` |
| Prior art (re-checked 2026-11-13) | target still open | `docs/PRIORART_LEDGER.md` part E |

Incidents and decisions are logged verbatim in `logs/SESSION_NOTES.md`.

## Next steps

1. **Cloud run** (`docs/CLOUD_RUNBOOK.md`): Ubuntu 24.04 VM with 128–192 GB, `bash run.sh`, bring back `targetA_results_*.tar.gz`.
2. Score the registered predictions CA-CL and CV-* (amendments 12–13) from `result.json`.
3. If it closes: human review of the analytic estimates (v3 + v4 addendum), then the write-up. Re-check prior art first (R1).
4. If the pilot fails on both solve bands: send the log back; the next lever is a larger or trimmed solve band.

## Reproduce what is in the bundle (sandbox-sized)

```bash
pip install -r requirements-lock.txt
python tests/test_scale_basis.py                       # S6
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
