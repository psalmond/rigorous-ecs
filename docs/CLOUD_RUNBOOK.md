# Cloud runbook: the target-A proof run on a rented VM (bundle v0.6.3)

## Second run (2026-11-17, v0.6.3)

Purpose: reproduce the result of 2026-11-16 on a different trial space, and in the same run bound η with the residual evaluated in 256-bit Arb (`cap/hires.py`), which should move the test value from about 0.7 to about 0.01 (registered forecast: amendment 18).

- Machine: x86-64, Ubuntu 24.04, **128 GB RAM or more**, 16 to 32 vCPU. The band (48,35,24) has 84,366 functions; stage 2 asks for about 82 GB, and the parent process should peak near 95 GB (extrapolated from the 84 GB of run 1).
- Expected time: 6 to 8 hours. The pilot line (after about 1 to 1.5 h) prints its own forecast for the long stage.

```bash
# on your computer
scp rigorous-ecs_v0.6.3_2026-11-17.zip root@SERVER_IP:

# on the server
ssh root@SERVER_IP
python3 -m zipfile -e rigorous-ecs_v0.6.3_2026-11-17.zip . && cd rigorous-ecs
CAP_BANDS="48,35,24" bash run.sh
```

New lines to expect in the log:
- stage 1: `residual E in 256-bit Arb: delta <= 2.2556e-11 (double-precision route 2.2606e-11); ... the two enclosures intersect on every coefficient (worst ... = 4.50e-04)`
- stage 6: `4 C_L C_B eta:  ... with the Arb enclosure of E,  ... with the double-precision enclosure (2026-11-16 route)`

The rest of this runbook is unchanged from v0.6.0 to v0.6.2, apart from file names.

Supersedes `DICEHUB_RUNBOOK.md`. The run is one command. Everything that could be done beforehand (polishing the state, its rigorous residual and strain bound) is already in the bundle.

## What to rent

Any x86-64 VM with **Ubuntu 24.04** works. Sizes below are Hetzner Cloud "dedicated vCPU" types; prices are EU list prices seen in November 2026 (net, hourly billing) and may have changed.

| Type | vCPU | RAM | About per hour | Expected run | Note |
|---|---|---|---|---|---|
| **CCX63** | 48 | 192 GB | €1.37 | 4–7 h | recommended: both solve bands fit with room to spare |
| CCX53 | 32 | 128 GB | €0.86 | 6–10 h | works; fewer workers, so slower |

- Use Ubuntu **24.04**, not 22.04: the pinned numpy needs Python ≥ 3.12.
- Disk: the computation is all in RAM. Disk is only used for restart checkpoints: about 6.3 GB in total, written once (columns) or overwritten in place (certificates); nothing accumulates. With less than about 8 GB free the checkpoints go to the RAM disk `/dev/shm` instead (they then survive a crash of the run but not a reboot); the stage-2 log line says where they went. A failed checkpoint write is a warning, never a stop.
- Run times are extrapolated from a 2-core sandbox (one column certificate: 51 s, 2.7 GB; one matrix column: 0.5 s). Treat them as ±2×.
- A new Hetzner account may have a limit below these sizes; if the type is not selectable, ask for a limit increase or take the smaller type.

## The run

```bash
# on your computer
scp rigorous-ecs_v0.6.3_2026-11-17.zip root@SERVER_IP:

# on the server
ssh root@SERVER_IP
python3 -m zipfile -e rigorous-ecs_v0.6.3_2026-11-17.zip . && cd rigorous-ecs
bash run.sh
```

`bash run.sh` does three things:
1. **Setup (1 min).** Creates a virtualenv and installs the pinned packages from `vendor/wheels` (no internet needed; falls back to PyPI if the wheels do not fit).
2. **Self-tests (3 min).** The basis test and the whole pipeline on a tiny problem with a known answer. If either fails, the long run is not started.
3. **The run.** Started detached, so closing the SSH session does not stop it. The script then follows the log; Ctrl-C only stops following.

Later:

```bash
ssh root@SERVER_IP 'cd rigorous-ecs && bash run.sh status'
```

When the log shows a `RESULT:` line the run has packed its small result files:

```bash
scp 'root@SERVER_IP:rigorous-ecs/targetA_results_*.tar.gz' .
```

Then **delete the server** (a powered-off server is still billed).

## What the log shows

One line per stage. A full run looks like this:

| Line | Meaning | Rough time (CCX63) |
|---|---|---|
| `STAGE 1 state: PASS` | rigorous δ ≤ 2.26e-11, s₋ ≤ 1.164980, C_B | 15 s |
| `STAGE 2 basis: PASS` | 79,613 basis functions, N = 4,640, exact invariance verified, memory fits | 1 min |
| `STAGE 3 columns: PASS` | float matrix assembled, factorised, 9,280 columns solved | 30–60 min |
| `STAGE 4 pilot: PASS` | sample of columns certified; predicted ‖I − RA‖ < 0.5; time and memory forecast | 2–5 min |
| `STAGE 5 certify: PASS` | all 9,280 column certificates | 2.5–5 h |
| `STAGE 6 bounds: PASS` | C_L, η, 4·C_L·C_B·η < 1, radius, distance to laminar | 10–20 min |
| `RESULT: PROVED …` | the theorem statement with its radius | |

## If something does not pass

- **`STAGE 2 basis: FAIL … needs about X GB`**: the machine is too small for that band. Use a bigger type.
- **`STAGE 4 pilot: FAIL`**: the columns are not accurate enough on that solve band. The run moves on to the next band by itself (`48,35,24`, wider in y, where the columns decay slowest). If the last band fails too it stops with `RESULT: NOT PROVED`; the cost so far is about one hour. Send the log back before trying larger bands.
- **`STAGE 6 bounds: FAIL`**: the verified inverse or the fixed-point test did not close. The numbers in the log say which term is too large.
- **The VM rebooted or the run was stopped**: `bash run.sh` again. Finished stages are loaded from `run/targetA/`; certification resumes from its last checkpoint (written every 10 minutes).

## Options

```bash
bash run.sh pilot                         # stop after stage 4 (about 1 h): sizes the run without paying for stage 5
CAP_WORKERS=24 bash run.sh                # fewer worker processes
CAP_BANDS="48,35,26" bash run.sh          # choose the solve band(s) yourself, separated by ';'
bash run.sh stop                          # stop; `bash run.sh` resumes
bash run.sh pack                          # make the result archive now
```

## What comes back

`targetA_results_<date>.tar.gz` (a few MB): the run log, setup and self-test logs, `result.json` with every bound, the column certificates ε_j and η_j, and the state's scalar inputs. The large float arrays stay on the server; they are not part of the proof.

## What a PASS does and does not mean

A `RESULT: PROVED` line means every inequality of `CAP_PLAN_IX2_v3.md` + `CAP_PLAN_IX2_v4_addendum.md` was verified with rigorous error bounds on that machine. It is a theorem only after a human has checked the analytic estimates and the documented rounding assumptions (README, "Status of claims").
