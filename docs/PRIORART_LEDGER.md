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

## Part F: reference check and arXiv search before the deposit (2026-11-18)

**Question.** Has anyone proved the existence of an exact coherent structure of a three-dimensional shear flow, or a rigorous upper bound on a global-stability Reynolds number? **Nothing found.** Keyword searches on the web and restricted to arxiv.org (nine queries; the arXiv API was not reachable from the session). Not exhaustive; does not cover work that is not on arXiv; the AI-lab bulk releases of 2026 were not checked item by item.

| Item | What it does | Relation |
|---|---|---|
| van Veen & Goto, arXiv:1512.02570 | 3D Kolmogorov flow in a periodic cube; laminar flow linearly stable; edge-state equilibrium found **numerically**, upper and lower branches meeting in a saddle-node near Re ≈ 142.5 (their units), one unstable eigenvalue | Nearest numerical analogue. With free-slip walls our problem is 3D Kolmogorov flow (one forcing wavelength per period) in a symmetry class, box 4π × 4 × π. Cited; said in the introduction |
| Watanabe, J. Comput. Appl. Math. 2009 (doi:10.1016/j.cam.2008.03.034), 2016 (302, 157–170) | Computer-assisted proofs of nontrivial steady states of **2D** Kolmogorov flow on branches that bifurcate from the laminar state | 2D, supercritical. Cited |
| Liu, Nakao & Oishi, arXiv:2101.03727 | Computer-assisted existence proof for stationary Navier–Stokes in general 3D domains (finite elements) | Different setting and method. Cited |
| Darrow, Carlson & Goluskin, arXiv:2606.18232 | Global stability of 2D plane Couette and Poiseuille flow above the energy threshold; by their own account not yet rigorous to the standard of a computer-assisted proof | Lower-bound side. Cited |
| Zhang, Zenodo 10.5281/zenodo.24031059 (2026-11-07) | Computer-assisted proof of the 2D plane Couette bound | Lower-bound side. Cited |
| Lima de Jesus Silva, arXiv:2609.16157 | Computer-assisted global regularity for families of 3D periodic Navier–Stokes flows | No steady states. Not cited |

**Corrections to our own citations (same day).**
- van Veen 2015 (CMS Winter Meeting abstract, with S. Goto) speaks of equilibria and periodic orbits of body-forced flow in a periodic box at low Reynolds number, not of shear-flow coherent structures. The paper had cited it for the latter; fixed.
- "Waleffe 2006" (a remark that a rigorous existence proof for lower-branch states might be achievable) could not be located at a citable source. Removed from the paper. Part B of this ledger still quotes it; treat that quote as unverified.
- Brent–Percival–Zimmermann's constant for complex products is √5·u; the code uses the looser 4u. The paper now says so.
- Not verified at source: the journal reference of van Veen & Goto (believed Fluid Dyn. Res. 48, 2016); volume and pages of Watanabe 2009 and of Liu–Nakao–Oishi. Cited by arXiv number or DOI.

Re-check again before any further write-up or before starting A1 to A6 of `HANDOFF_v10.md`.

## Part G: energy-stability threshold of Waleffe flow (2026-11-19; rule R1, before step A1)

**Question.** Is the energy-stability Reynolds number Re_E of Waleffe flow known, for our box (4π × 2 × π, α = 0.5, γ = 2) or in general, and is a verified computation of it worth doing?

| Item | Finding (checked at the source named) | Effect |
|---|---|---|
| Rajkotia-Zaheer & Goluskin, "Bounds on dissipation in three-dimensional planar shear flows: reduction to two-dimensional problems", arXiv:2503.04005v3 (J. Fluid Mech., doi 10.1017/jfm.2025.10958). Read: arXiv HTML v3, section 4 | Waleffe flow scaled with the **full** gap d and the rms laminar velocity (walls at ±1/2, U = √2 sin(πz), stress-free). In the domain with streamwise and spanwise periods 2π (units of d) "the laminar flow is globally stable if Re ≤ Re_E ≈ 6.88", stated as consistent with an approximate value in Rollin, Dubief & Doering (J. Fluid Mech. 670, 2011) | **Known for a different box.** Our Re uses the half gap, so their value is 3.44 in our units, for the box 4π × 2 × 4π (α = γ = 0.5). Three digits, numerical, not verified. Used as a validation gate (E3 below) |
| Same paper, criterion after Busse (1972) | For models with the 180° rotation symmetry, a sufficient criterion under which the energy-stability minimiser is streamwise-invariant. As used there it needs all horizontal wavenumbers admissible (large-domain limit) | Does not settle a small box. In our box the 3D blocks must be checked directly; this is cheap |
| Rollin, Dubief & Doering 2011 | Not read at source (publisher page only). Quoted second-hand from the item above | Do not cite for a number |
| Our box, α = 0.5, γ = 2 | No value found (two web searches, 2026-11-19) | **Open but elementary.** A verified enclosure is a few minutes of compute and gives the lower end of a two-sided bracket for Re_G in the box of Theorem 1. It is independent of the unreviewed proof |

Source field (R2): the method is the classical energy method (Serrin; Joseph 1976); the tail argument is a Gershgorin-type bound for a block-tridiagonal form, and positive-definiteness of the finite blocks is checked by exact-pivot LDLᵀ in ball arithmetic (Sylvester's criterion).

**Re-check of the main claim, same day** (two extended web searches: computer-assisted proofs of shear-flow exact coherent structures; rigorous upper bounds on Re_G). Nothing found that overlaps. New neighbouring items, none read beyond the search result:
- J. Jaquette (NJIT), seminar at Princeton, 1 October 2026: computer-assisted proofs of **steady states of axisymmetric Navier–Stokes with swirl** in a periodic cylinder with no-slip walls and body forcing (Fourier–Zernike basis). Not a shear-flow coherent structure, but it is a no-slip steady-state CAP and the nearest new neighbour. Read before any plane-Couette scoping (A6).
- arXiv:2609.27062, "A catalog of exact steady states in Kolmogorov flow": numerical.
- Zenodo 10.5281/zenodo.23986033 (5 November 2026), stochastically forced shear, AI-written, unchecked: not overlapping.

## Part H: proving that the Re = 250 state is unstable (2026-11-20; rules R1 and R2, before any analysis or code)

**Question.** Has linear instability, or the number of unstable eigenvalues, been proved for an exact coherent structure of a shear flow? What methods exist for proving instability of a steady state obtained by a computer-assisted proof, and is there one that reuses what our proof has already computed?

| Item | Finding (source read as stated) | Effect |
|---|---|---|
| Shear-flow coherent structures | Two extended web searches (computer-assisted instability / Morse index of Navier–Stokes steady states; verified Morse index by determinant or index arguments): nothing found. Consistent with part F: no existence proof of such a state was found either | **Open** |
| Breden, Cadiot & Zurek, "Constructive existence proofs and stability of stationary solutions to parabolic PDEs using Gegenbauer polynomials", arXiv:2603.27198 (28 March 2026). Read: abstract page and search extract of the PDF | Existence by Newton–Kantorovich, then linear stability decided by enclosing the spectrum of the linearisation; one-dimensional parabolic problems; an example with Morse index 2. The extract says that after a Fourier-series proof of a steady state the Morse index is often straightforward to obtain, because the proof already controls the inverse of the linearisation sharply, and that for semilinear parabolic equations spectral instability implies nonlinear instability (they cite Henry's book, section 5.1; not checked by us at that source) | The standard route: count eigenvalues exactly. For us it would need eigenvalue exclusion over a half-plane with N = 4,640; not attempted now |
| Lessard & Mireles James, "A functional analytic approach to validated numerics for eigenvalues of delay equations", J. Comput. Dyn. (2020), doi:10.3934/jcd.2020005. Read: abstract | Validated eigenvalue locations and validated counts (Morse index), by contour integration among other tools | Same route, different setting |
| Hou et al., arXiv:2509.25116 (search extract only) | An exact unstable eigenpair proved near an approximate one, as part of a non-uniqueness proof for Navier–Stokes | The eigenpair route: a second Newton–Kantorovich problem. For us: a second inverse bound of the size of the first |
| Lahmann & Plum, instability proof for the Orr–Sommerfeld equation with the Blasius profile (title seen in a reference list only; not read) | A computer-assisted instability proof for a shear-flow *linear* problem about a laminar profile | Neighbour, different object |

**Sideways (R2).** The cheapest known instability criterion is not an eigenvalue computation but a sign: the Leray–Schauder index of a nondegenerate steady state is (−1)^β with β the number of real unstable eigenvalues, and for a finite-rank perturbation of an invertible operator that index is the sign of a finite determinant (the Weinstein–Aronszajn determinant). Source field: degree theory and perturbation determinants; both classical. Our proof already verifies that the N × N matrix A = G − μC is invertible and holds a verified approximate inverse R. **The sign of det A costs one verified LU factorisation of R and no new analysis of the operator.** If it is negative, the state has a real positive eigenvalue. If it is positive the criterion is silent.

**Verdict.** Proceed with the determinant-sign criterion (`docs/INSTABILITY_PLAN.md`). It proves instability, not the index: it cannot see complex pairs and cannot give the count 5. The exact count stays on the list as the eigenvalue-exclusion problem.

**Limit found at once.** The matrices A and R of the two cloud runs were not saved (the results packs hold the certificates and the scalars only). So the sign cannot be evaluated from the existing runs; it needs one more run of the pipeline with the sign step added.

## Part I: re-check before paper version 3 (2026-11-26; rule R1)

**Questions.** As in parts F and H: (a) an existence proof of an exact coherent structure of a three-dimensional shear flow; (b) a rigorous upper bound on a global-stability Reynolds number; (c) a proof of instability of such a state, or a determinant-sign criterion for instability of a steady Navier–Stokes solution obtained by a computer-assisted proof.

**How.** Three extended web searches (one per question), result pages read as returned; two sources opened (arXiv abstract pages). A keyword search, not exhaustive, and it does not cover work that is not indexed.

| Item | Finding | Effect |
|---|---|---|
| (a), (b) | Nothing found. Returned neighbours already in the ledger: Liu–Nakao–Oishi (arXiv:2101.03727), the 2D plane Poiseuille bounds (arXiv:2604.23915), Lima de Jesus Silva (arXiv:2609.16157) | Claims stay "to our knowledge" |
| G. Cao-Labora, M. Colombo, M. Dolce, P. Ventura, "Instability of two-dimensional Taylor–Green vortices", arXiv:2601.23040 (30 January 2026). Read: abstract page | For linear Hamiltonian operators, unstable eigenvalues are the zeros of a holomorphic function given by the determinant of a finite-dimensional matrix; applied, with a computer-assisted argument, to the linearised **Euler** operator at the 2D Taylor–Green vortex | Nearest relative of our criterion in method (a finite determinant decides instability). Different equation and object; they locate eigenvalues, we use only a sign on the real axis. **To cite in version 3** |
| M. Breden, M. Cadiot, A. Zurek, arXiv:2603.27198 (28 March 2026). Title, authors and date confirmed at the abstract page | As in part H: existence, then stability by enclosing the spectrum; one-dimensional parabolic problems | **To cite in version 3** as the standard route |
| Ionescu, Jia, Palasek, part II of "On the non-uniqueness of solutions of the axi-symmetric swirl-free Navier–Stokes equations", arXiv:2611.27984 (search extract only) | Computer-assisted construction of a linearly unstable self-similar solution; the unstable eigenpair is corrected by a contraction argument | The eigenpair route, for self-similar profiles. Not a shear-flow state. Not cited: read as an extract only |
| Hou et al., arXiv:2509.25116 (extract, as in part H) | Same route | Unchanged |

**Verdict.** No overlap found with Theorems 1, 3 or 4. The determinant-sign idea is classical and has a recent relative for Euler; the paper must say so and not present the criterion as a new idea.

