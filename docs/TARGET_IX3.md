# Declared target (agreed with the author 2026-10-22)

**Aim.** A computer-assisted proof of **chaos (symbolic dynamics / a horseshoe) in a wall-bounded Navier–Stokes flow**, built on proven exact coherent structures and proven connections between them.
- First Waleffe flow (free-slip, Fourier). Then plane Couette flow (no-slip).
- Secondary deliverable on the way: the first rigorous **upper** bound on Re_G.

**Why.** An existence proof of one equilibrium only confirms what numerics already show; its value is methodological. Proved chaos in deterministic NS is new knowledge, the NS analogue of Tucker's Lorenz proof. The prior art (PRIORART_LEDGER part D) shows it is proved only for 1D PDEs (Kuramoto–Sivashinsky).

**Rungs**
1. CAP of the equilibrium: Newton–Kantorovich in an energy/Sobolev framework, Arb.
2. CAP of its unstable manifold. It is 5-dimensional in the symmetric subspace; the parameterization method is the candidate (Cabré–Fontich–de la Llave; Lessard et al. for PDEs).
3. A second invariant object (equilibrium or periodic orbit), and a proved transverse connection between the two (boundary-value or rigorous-integration approach).
4. Covering relations / a horseshoe (Zgliczyński–Gidea), or a Shilnikov-type argument.

**Design constraint from now on.** Every tool must extend from a single state to connections. Concretely:
- Fourier representation (uniform period-4 extension) for anything that enters a proof. The graded grid is for exploration only.
- Symmetry-reduced throughout.
- Bounds in weighted ℓ¹ or Sobolev norms compatible with a rigorous integrator.

**Kill and pivot criteria (in addition to K1–K4)**
- **K5.** The Kraków group, or anyone else, posts NS chaos in a shear flow. Then switch to plane Couette (no-slip, Chebyshev), where their Fourier-diagonal requirement fails.
- **K6.** The equilibrium CAP does not close at sizes a 128 GB machine can handle. (The earlier ‖J⁻¹‖ ~ 1e3–1e4 estimate was withdrawn 2026-10-22; measured amplification is about 5–10×.) Then move to a smaller box or lower Re on the branch before attempting connections.
