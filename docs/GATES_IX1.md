# IX-1 solver gates (registered before the first run, 2026-10-21)

| Gate | What it tests | Pass criterion |
|---|---|---|
| G1 | The laminar profile √2 sin(πy/2) is an exact steady state of the projected system | ‖rhs(laminar)‖/‖laminar‖ ≤ 1e−13 |
| G2a/b | Time stepper (CNAB2) and projection: unforced 2D Taylor–Green vortex (an exact NS solution whose nonlinear term is a pure gradient) | max error at dt = T/200 ≤ 1e−6; observed order ≥ 1.8 |
| G3 | Projection: idempotent, divergence-free, symmetric | all deviations ≤ 1e−13 |
| G3c | The symmetry generators commute (required for the sequential-average projection to be the projector onto the joint fixed space) | ≤ 1e−13 |
| G4 | Energy budget along a DNS trajectory: dE/dt = ⟨f·u⟩ − ⟨\|∇u\|²⟩/Re | mismatch / ∫D dt ≤ 1e−4 |
| G5 | Analytic linearisation of the nonlinear term vs central finite differences | ≤ 1e−9 |
| G6 | Equivariance: each coded symmetry (wall, s1, s2) commutes with the full right-hand side, tested on an asymmetric field | ≤ 1e−12 |

G6 is the gate that matters most for correctness. A mis-coded symmetry would pass G3 (it is still a projection) but would silently restrict the search to a space that is not invariant.
