# IX-1b gates: graded (mapped) wall-normal solver (registered before first run, 2026-10-22)

| Gate | What it tests | Pass criterion |
|---|---|---|
| M1 | **Tie to the uniform solver.** With a = 0 and s-dealiasing on, the mapped class reproduces `ecs.waleffe.Waleffe`. Check rhs on a random symmetric field, transported between representations | rel. difference ≤ 1e−12 |
| M2 | Projection at a = 0.6: idempotent; discrete divergence zero; J-orthogonal (⟨Pu, v − Pv⟩_J = 0); symmetric | each ≤ 1e−12 |
| M3 | Equivariance at a = 0.6: rhs(S u) = S rhs(u) for wall, s1, s2, on an asymmetric field | ≤ 1e−12 |
| M4 | Skewness of the nonlinear term at a = 0.6: ⟨N(u), u⟩_J = 0 | ≤ 1e−13 relative to ‖N‖‖u‖ |
| M5 | Jacobian vs central FD at a = 0.6 | ≤ 1e−8 |
| M6 | Laminar residual at a = 0.6 decays spectrally in Ny | ≤ 1e−10 at Ny = 64 |
| M7 | Interpolation: a resolved uniform state, transported to the mapped grid and back, is unchanged up to the uniform truncation level | ≤ 1e−10 for a band-limited test field |
| M8 | Energy budget along a DNS trajectory at a = 0.6, two time steps | mismatch / ∫D dt ≤ 1e−4 and decreasing at ≈ second order |

**Amendment (before first run):** M7 is evaluated at Ny = 128, not 64. A band-limited function of y is *not* band-limited in s. By Jacobi–Anger its s-spectrum involves Bessel functions J_n(k_y a/π), with argument up to 3 here, so Ny = 64 can only represent it to ~1e−6. That is a resolution fact, not a code property. M7 tests the code.

## Amendment 2 (2026-10-22): spectral gate M9, registered after the gap was found

Gates M1–M8 test consistency (projection, symmetry, Jacobian, energy). None tests the **spectrum**. At a = 0.6, Ny = 32 the graded discretisation makes laminar flow spuriously unstable (+0.0225 ± 1.01i, confirmed independently by the time-stepper). It disappears for Ny ≥ 64 (`logs/laminar_spectrum_scan_Re600.log`).

| Gate | Test | Criterion |
|---|---|---|
| M9 | Before any equilibrium search on a graded grid: rightmost laminar eigenvalue of the kx = α harmonic in the physical symmetry class, at the run's (Nx, Ny, Nz, a, Re) | Re(λ) < 0, and within 1e−4 of the value at 1.5× Ny |
