# Step A2: target Re = 224 (prepared 2026-11-19, sandbox). Ready for one cloud run

**Same pipeline as Theorem 1, no new analysis.** Status of anything it proves: the status of Theorem 1 (computer-verified, not human-reviewed).

## What was done

1. `run.sh`, `scripts/run_targetA.py`, `scripts/targetA_polish.py`, `scripts/targetA_state.py` take a target name (`CAP_TARGET`, default `targetA`); state files live in `results/cap_<name>/`. Gate: the Re = 250 stage-1 numbers and the self-test reproduce exactly.
2. `scripts/cont_proof.py` (new, float, untrusted): continuation of the branch in Re directly in the proof basis, band (8,20,10), tangent predictor and Newton with dense LU, 34 s per matrix. From Re = 250 to 224 in 13 points.
3. `scripts/make_target.py` (new): target directory from a continuation state, rigorous δ of the pre-polish state, branch-and-bound certificate of sup‖S‖_F.
4. Polish on the proof band (13,28,18) with the existing `cap/polish.py` (two chord steps), then stage 1 and stage 2 of the run.

## The branch near the fold (float, band (8,20,10))

| Re | 250 | 240 | 230 | 226 | 225 | 224 |
|---|---|---|---|---|---|---|
| Λ = ‖L⁻¹‖ | 1.919e5 | 2.112e5 | 2.880e5 | 4.225e5 | 5.175e5 | 7.539e5 |
| ‖ū − U_lam‖_H | 14.722 | 14.844 | 15.035 | 15.166 | 15.213 | 15.279 |
| forecast test value F | 0.0027 | 0.0032 | 0.0045 | 0.0075 | 0.0102 | 0.0197 |

(Λ(226)/Λ(225))² puts the fold at Re ≈ 223.0.

## The target

| Quantity | Value | Source |
|---|---|---|
| State | `results/cap_targetRe224/psi1.npy`, sha256 f3b219fddf4edb4db16db3a45c739502c38dba4daf428f4ec82dc4742400b88e, band (13,28,18) | polish, `logs/A2_polish_targetRe224.log` |
| δ | ≤ 2.4483e-11 (256-bit), ≤ 2.4568e-11 (double); the two enclosures intersect | `logs/A2_stage1_targetRe224.log` |
| s₋ | ≤ 1.162534 = 1.162303 (branch and bound on the pre-polish state, 322,144 evaluations, converged) + 2.30e-4 (perturbation) | `logs/A2_make_target_Re224_certify.log` |
| ‖ū − U_lam‖_H | ≥ 15.2787 | stage 1 |
| K_N, N, 1/c | 18.0473, 3,905, 1117.3 | stage 2 |
| Memory estimate of the run | 78 GB (run 2: 82 GB estimated, 92 GB peak) | stage 2 |

## The run

    CAP_TARGET=targetRe224 CAP_BANDS="48,35,24" bash run.sh

Forecast and pass criteria: amendment 24 of `docs/PREDICTIONS_STAGEIX.md` (test value about 0.020, criterion ≤ 0.06; C_L about 1.28e6; η about 7.6e-9; the double-precision route is expected not to close, only the 256-bit route). Time: read the run's pilot line. Log: `logs/targetRe224_run.log`; results pack: `targetRe224_results_<date>.tar.gz`.

## Two corrections to handoff v10, section A2

- η is about Re·δ and hardly grows toward the fold. It is the coercive, shifted operator acting on a residual outside the state band; the fold direction contributes 3% at Re = 250.
- C_L/float is not a constant 1.21. The slack term ‖R_X‖·‖K − R‖·‖R_Y‖ grows like ‖L⁻¹‖². At Re = 224 the forecast ratio is 1.70. A verified inverse with one refinement step, or matrix products in higher precision, would remove most of it; that is a code change and was not made.

## Not done

- No target at 225 or 226 was polished (the rule did not need them). `scripts/make_target.py` and the saved continuation states make each a 20-minute job.
- Nothing below 224. A new candidate needs a new registration; at 223.5 the square-root law near the fold suggests Λ ≈ 1.1e6 and F ≈ 0.04.

## Addendum, 2026-11-20: the same run now evaluates the instability criterion

From v0.6.7 stage 6 also computes the verified sign of det(G − μC) and reports whether the proved solution has a real positive eigenvalue (`docs/INSTABILITY_PLAN.md`). The step is not used by the existence proof and cannot make it fail. Float evidence on band (8,20,10) at Re = 224: five unstable eigenvalues, one real (+0.0247), determinant negative. So the run of this target is expected to prove existence and instability together. Prediction R3-sign is registered in amendment 26.

## Addendum, 2026-11-26: the run was made and closed; one finding above is withdrawn

Cloud run of 2026-11-25: the fixed-point test closed (4·C_L·C_B·η ≤ 0.1226) and the instability criterion applied (verified sign −1). Statements, numbers and checks: `docs/RESULTS_A2_targetRe224.md`. Scores: amendment 27.

Withdrawn: "η is about Re·δ and hardly grows toward the fold." At Re = 224 η is 2207 δ, and 90% of it is the fold part μ‖XKq‖ (4.885e-8, against 1.868e-10 at Re = 250). The forecast of η failed by a factor 7 for this reason. The estimate for 223.5 in "Not done" (F ≈ 0.04) used the same law and is void.

