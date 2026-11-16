# Prior-art ledger (R1)

## Part A: why the earlier lines were set aside (searches 2026-10-21)

| Line | Prior art | Verdict |
|---|---|---|
| Reflection-breaking pitchfork in self-similar NS (IJP family) | Guillod–Šverák (arXiv:1704.00560, JMFM 2023); Albritton–Guillod–Korobkov–Ren (arXiv:2601.03161) | Mechanism known |
| Selection among non-unique solutions near an unstable self-similar profile | Albritton–Colombo–Mescolini (arXiv:2507.19257): deterministic threshold ε ~ ν^{κ_c} | Deterministic half done; the stochastic version is crowded |
| Non-axisymmetric (m ≥ 1) census of unforced Jia–Šverák profiles | None found (GS, HWY, IJP are all axisymmetric) | Open, but judged not field-moving |

## Part B: Stage IX, rigorous exact coherent structures (searches 2026-10-21)

| Question | Finding | Verdict |
|---|---|---|
| Computer-assisted proof (CAP) of any plane Couette / channel / pipe / Waleffe-flow ECS? | None found. Waleffe (2006 notes): lower-branch simplicity "suggests a rigorous mathematical proof of their existence might be achievable". van Veen (CMS 2015 abstract): low-Re equilibria in a periodic box "may be amenable to rigorous computation". | **Open** |
| State of the art for 3D NS CAPs | van den Berg–Breden–Lessard–van Veen (JNS 2021): periodic orbits on T³, Fourier only. Kim–Nakao–Watanabe: 3D Rayleigh–Bénard bifurcating solutions, supercritical, near onset. Liu–Nakao–Oishi (CNSNS 2022): FEM on 3D domains, small Re. Wunderlich (KIT thesis 2022): 2D strip with obstacle. Cadiot–Lessard (arXiv:2502.20644): Fourier–Chebyshev in time. Breden et al.: Chebyshev CAPs | 3D CAPs exist only in periodic or supercritical/low-Re settings. Subcritical, disconnected-from-base, wall-bounded ECS: **none** |
| Rigorous upper bound on Re_G (3D plane Couette / pipe)? | Rigorous bounds are lower bounds only: energy method (Re_E ≈ 20.7, 3D PCF); sum-of-squares beyond the energy method in 2D (Fuentes–Goluskin–Chernyshenko 2022; arXiv:2604.23915; arXiv:2606.18232). Upper bounds are only numerical, from ECS. For 2D PCF, Re_G is unknown, possibly infinite | **Open**: one proven ECS gives the first rigorous upper bound |
| Active competitors | Xuefeng Liu (KAKENHI 2026–2029 "Computer-assisted solution verification for 3D flows with large Reynolds numbers"; talk on "multiple solutions to NS in 3D domains"); Y. Watanabe (same project title); the Lessard / van den Berg / Breden / van Veen tool-holders; AI-lab mass releases (OpenAI Oct-2026, not checked item by item) | **Medium risk.** Re-check before any write-up |
| Waleffe flow facts | Linearly stable at all Re; ECS are born in saddle-node bifurcations at Re = O(100) (Beaume, Knobloch, Chini, Julien) | Good warm-up |

**Re-check list before any public claim:** arXiv full-text search for "computer-assisted" together with Couette, Waleffe or "coherent"; Liu's and Watanabe's 2026 output; the Lessard and van den Berg groups; the OpenAI release index.

## Part C: box selection (2026-10-22)

- Beaume, Knobloch et al. (arXiv:1407.2980; WHOI GFD report): lower-branch exact coherent states of Waleffe flow for **α = 0.5 (Lx = 4π), Lz = π**. The case reported is at Re = 400. Their reduced model has a lower-branch saddle-node near Re ≈ 136. These results come from the reduced (asymptotic) model; full Navier–Stokes confirmation is listed as future work.
- A figure of "Re = 666" quoted in session notes was misattributed and is **retracted**.
- Decision: the IX-1 search moves to α = 0.5, γ = 2. In the α = 1 box, the streaks' first instability is oscillatory, at both Re = 400 and Re = 600.

## Part D: rigorous chaos and connecting orbits (searches 2026-10-22)

| Question | Finding | Verdict |
|---|---|---|
| Rigorous (computer-assisted) chaos in a dissipative PDE? | **Yes, in 1D.** Wilczak–Zgliczyński: symbolic dynamics for the Kuramoto–Sivashinsky PDE (ν = 0.1212), with countably many homoclinic and heteroclinic orbits between two periodic orbits (arXiv:2405.17087). Covering relations and cone conditions; their own C¹ rigorous integrator. They need the linear part **diagonal in Fourier**; odd symmetry breaks translation invariance. | Method exists for 1D periodic PDEs |
| The same framework for Navier–Stokes? | Wilczak–Zgliczyński, "Self-consistent bounds method for dissipative PDEs" (arXiv:2502.09760, Feb 2025): proves convergence and isolation for NS on T^d, i.e. NS **fits** their integrator framework. **No chaos, periodic or connecting orbits for NS proved there.** C¹ integrator for 1D PDEs (arXiv:2604.01046, 2026): no NS. | **Highest competitor risk.** The Kraków group has the tools for NS on a torus |
| Rigorous chaos in any Navier–Stokes flow? | None found. Bedrossian–Blumenthal–Punshon-Smith: positive Lyapunov exponent for **stochastically forced** Galerkin 2D NS (arXiv:2106.13748); not a CAP and not deterministic. Periodic orbits in NS by CAP: van den Berg–Breden–Lessard–van Veen (arXiv:1902.00384, 3D T³). Kolmogorov-flow equilibria by CAP (Kim, Nakao et al.). | **Open** (deterministic NS chaos) |
| Computer-assisted proof of chaos or connections in a shear flow or exact coherent structures? | None found. Heteroclinic CAPs exist only for low-dimensional ODEs and 1D PDEs (Ohta–Kawasaki, SIAM 2018; Shimizu–Morioka, arXiv:2605.07500; transverse heteroclinics, arXiv:2405.12446). | **Open** |
| OpenAI Sept 2026 Navier–Stokes release | Forced 3D NS finite-time **blowup** (166 pp., Lean project; disputed provenance). Not about shear flows, coherent structures or chaos. | Not overlapping |
| Other new 3D NS CAPs | arXiv:2609.16157 (Sept 2026): computer-assisted global **regularity** for families of periodic 3D NS initial data. Not equilibria or chaos. | Not overlapping |

**Implication (rule 2).** Waleffe flow with free-slip walls is, through the period-4 extension, NS on a torus restricted to a symmetry subspace, with a Fourier-diagonal Stokes operator. That is exactly the setting the Kraków integrator needs. This is good, because the tools transfer, and bad, because they could do it too. Our edge is the ECS pipeline (continuation, normal forms, a resolved state in hand) and the shear-flow motivation. **Re-check the Kraków group's arXiv output before every milestone.**

## Part E: re-check before the cloud run (2026-11-13; rule R1)

Web search only (no arXiv full-text search). Nothing found that proves a shear-flow exact coherent structure or a rigorous upper bound on Re_G.

| Item | Finding | Effect |
|---|---|---|
| Rigorous Re_G bounds | A. Zhang (Ohio State), Zenodo 10.5281/zenodo.24031059, 2026-11-07: computer-assisted proof that 2D plane Couette flow with L = 1.659 is globally stable for Re ≤ 197.639 (energy threshold 177.2), building on Darrow–Carlson–Goluskin (arXiv:2606.18232). Produced in three days with an AI research system; the record says no human has yet checked the proofs line by line. | Lower-bound side, 2D; no overlap. A rigorous upper bound is the natural counterpart. The record describes the earlier quartic-Lyapunov result as numerical, so part A's "SOS beyond the energy method" entries should be read as numerical unless separately verified |
| Kraków group | Wilczak–Zgliczyński, rigorous C¹ integration (arXiv:2604.01046): tested on Burgers, KS, Swift–Hohenberg; NS named as motivation. No NS chaos or connecting orbits found | K5 not triggered |
| OpenAI October release | Family 376, "Universal computation in forced Navier–Stokes flows" (9 manuscripts): engineered smooth forces on T³ such that a particle enters a set iff a Turing machine halts; Lean for lemmas only | Not Eulerian chaos, not a shear flow, not a CAP. Any later "first complicated dynamics in NS" claim must be worded to exclude it |
| Liu / Watanabe; Lessard / van den Berg / Breden / van Veen | Nothing new found on 3D shear-flow equilibria | Unchanged (medium risk) |

Re-check again before any write-up.

**2026-11-17 re-check (web search, after the run):** nothing new found on computer-assisted proofs of shear-flow exact coherent structures or rigorous upper bounds on Re_G. Note for framing: Waleffe flow is described in the bounds literature as a wall-bounded Kolmogorov flow (arXiv:2503.04005).
