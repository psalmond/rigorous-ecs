# One-page summary: a proved steady state of Waleffe flow at Re = 250

## The claim

Waleffe flow (shear flow between free-slip walls, driven by a sinusoidal body force) in the periodic box 4π × 2 × π has, at Re = 250, a steady solution other than the laminar flow. It lies within 5.8 × 10⁻⁹, in the energy norm, of an explicit numerical state whose distance from the laminar flow is 14.7. The laminar flow is therefore not globally stable there: Re_G ≤ 250.

To our knowledge this is the first existence proof of an exact coherent structure of a three-dimensional shear flow, and the first rigorous upper bound on a global-stability Reynolds number.

## Status

Computer-assisted. Every inequality was verified with rigorous error bounds in two runs, on different trial spaces and machines. The fixed-point test needs a value below 1 and gets 0.0027.

No human has yet checked the analysis or the code. Both were written with an AI system (Claude), under the author's direction, and the proof is built so that nothing rests on trusting it: the claim is a short list of inequalities, each proved in a few lines or verified by code anyone can read and rerun. That is also exactly the part that needs review, which is why we are writing.

## What it opens up

Only the first item is proved, and the third is a measurement. The other two are what the same method should reach; neither has been tried.

- **Rigorous upper bounds on Re_G** (done, for one flow and box). Until now only lower bounds were rigorous. The matching energy-stability lower bound for this box, which would give a two-sided bracket, is standard and not yet computed.
- **Exact coherent structures as objects one can prove things about** (not done). The same operators give the partner state of the saddle-node pair, a rigorous count of unstable eigenvalues, and, with a bordered system, the saddle-node itself.
- **It is cheap enough to repeat** (measured). The linearisation is nearly singular here, with ‖L⁻¹‖ ≈ 2 × 10⁵, because the state sits close to its saddle-node at Re ≈ 223. Even so the proof took 13 hours on a rented 16-core machine with 84,000 unknowns.
- **A route to no-slip flows** (not attempted). The three ingredients below do not depend on the Fourier structure; the basis and the dual-norm computation do. Whether plane Couette flow is in reach is the question we would most like an expert opinion on.

## What makes it work

A Newton–Kantorovich argument in the energy space, with three ingredients:

1. **Coercive shift plus exact finite-rank correction.** A shift on the low wavenumbers makes the linearised operator coercive; the shift is then undone exactly by a correction of rank 4,640.
2. **Duality.** The correction columns are only approximate (relative error a few times 10⁻⁴), but a duality argument makes their errors enter at second order. A first-order bound fails by orders of magnitude.
3. **Test on ‖L⁻¹F(ū)‖, not ‖L⁻¹‖·‖F(ū)‖**, with the residual evaluated in 256-bit arithmetic. The usual product form gives 2.5 and does not close.

## Limits

- One state, one Reynolds number, one box. Nothing is proved about its stability.
- Free-slip walls. Reflection across a wall turns the problem into Navier–Stokes on a torus with a body force and a symmetry constraint, that is, three-dimensional Kolmogorov flow in a symmetry class. In that sense it is closer to existing work on the torus (the edge state computed by van Veen and Goto, 2015; the periodic orbits proved by van den Berg, Breden, Lessard and van Veen, 2021) than to plane Couette flow.
- The two runs used the same code. They rule out a one-off fault and dependence on one trial space; they are not an independent implementation.

## What we are asking

A critical read, aimed at finding what is wrong:

1. The analysis: one proposition and five short lemmas (Sections 3 to 6 of the paper).
2. The rounding model the code assumes (Section 7).
3. Whether the claim of novelty is right.

Section 9 of the paper lists everything that is unchecked. Our aim is to have this checked and published openly, and then to find out whether the method reaches no-slip flows. If it looks sound to you, we would be glad to work on that together, or to see you take it further yourself.

**Material.** Paper, code (about 2,200 lines of Python, rerun with one command), the records of both runs, and the predictions registered before each run, including the ones that failed. All at doi:10.5281/zenodo.24333833.
