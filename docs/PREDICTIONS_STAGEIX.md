# Stage IX: registered predictions and kill criteria

Registered 2026-10-21, **before any run**. The hash of this file goes into `logs/REGISTRATION.log`.

## Predictions

- **W1.** Our Waleffe-flow solver finds a lower/upper equilibrium pair born in a saddle-node at Re = O(100).
- **W2.** At a lower-branch point with Re ≥ 1.3 × Re_SN, Fourier coefficients decay geometrically. Truncation ≤ 24 modes per direction gives a residual ≤ 1e−10.
- **W3.** After symmetry reduction, the CAP closes with ≤ 2×10⁴ unknowns. Dense approximate inverse ≤ 4 GB in float64.
- **W4.** The lower branch has exactly 1 unstable eigenvalue within its symmetry subspace (the edge-state property).
- **P1.** Our PCF solver reproduces EQ1 at Re = 400 (W03 cell). Energy and dissipation match published values to ≤ 1e−6 relative at resolution 32×35×32 or equivalent.
- **P2.** A PCF CAP needs ≤ 5×10⁴ unknowns after symmetry reduction at a lower-branch Re in [150, 400].

## Kill criteria

- **K1.** Prior art or an announcement appears. Then stop or pivot.
- **K2.** The Waleffe CAP doesn't close within 3 sessions plus 1 rented-machine session.
- **K3.** The PCF CAP needs a dense inverse larger than 128 GB, and no structured or block approximation closes.
- **K4.** The analytic tail estimates aren't checkable by a human mathematician within the project.

## Amendments

(Any change to a prediction is appended here with its date and reason, before the run it affects.)

### Amendment 1 (2026-10-21, session 25): refinement predictions for the IX-1 equilibrium

Added, not changed. Registered while ls_switch.py is continuing the 3D branch; the last point seen before registration is noted in the registration log. No refinement run had started.

- **R1 (branch topology; weak, ~60 %).** The subcritical 3D branch from the pitchfork at ε_c* = 0.00361906 (α = 0.5, γ = 2, Re = 600) reaches ε = 0 with ε monotonically decreasing (no fold) at 32×64×24, a = 0.6.
- **R2 (wall-normal resolution).** The ε = 0 state, interpolated Ny 64 → 96 and re-converged, changes E′ and D/D_lam by ≤ 1e−6 relative and E3d by ≤ 1e−5 relative. Newton needs ≤ 4 iterations.
- **R3 (spanwise and streamwise resolution).** Nz 24 → 32 and Nx 32 → 48, separately: E′ and D/D_lam change by ≤ 1e−5 and E3d by ≤ 1e−4 (looser, because the dealiasing cutoffs are only 7 and 10 modes).
- **R4.** W4 applies unchanged: once found and refined, the ε = 0 state has exactly 1 unstable eigenvalue in the symmetric subspace.
- **Failure handling.** If R2 or R3 fails, the state is reported as unresolved and the grid is increased (rented machine if needed). No claim is made from a failed refinement.
