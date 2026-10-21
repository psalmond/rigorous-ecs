# Methods imported from other fields (rule R2 ledger)

Each entry gives where the idea comes from, what it does here, and its status.

| Idea | Source field / references | Use here | Status |
|---|---|---|---|
| Free-slip walls as a symmetric period-4 extension | classical spectral methods (cosine/sine series) | exact free-slip in a pure Fourier basis; proof-friendly | in use (`waleffe.py`) |
| Graded wall-normal grid by an analytic periodic map y = s − (a/π) sin πs | mapped spectral methods: Kosloff–Tal-Ezer (1993); Bayliss–Turkel adaptive mappings for flame fronts (1992) | clusters resolution at the critical layer (width ~ Re^{−1/3}); preserves all symmetries | in use (`mapped.py`), gates M1–M8 |
| Block-diagonal-in-(kx, kz), dense wall-normal operators; orthogonal projection in the J-weighted inner product | channel-flow DNS: Kim–Moin–Moser (1987) | exact discrete div-free projection on the graded grid; dense Ny×Ny blocks | in use |
| Jacobi–Anger expansion | Bessel-function theory | predicts that a band-limited field in y is not band-limited in s; sized gate M7 | used in gate design |
| **Streak (mean-flow) block preconditioner** | lower-branch asymptotics: Hall–Sherwin vortex–wave interaction (2010); Beaume–Knobloch–Chini–Julien reduced mean + fluctuation model | invert the Jacobian about the streamwise-mean flow exactly, block by block in kx | in use (`precond.py`): 647 → 19 GMRES iterations (192 s → 3 s) |
| Exact block eigenvalues for bifurcation detection | the same block structure (x-independent base ⇒ kx decouples) | dense eigenproblem of the kx = α harmonic, plus a symmetry filter | in use (`ssp_mapped.py`) |
| Skew-adjointness of advection (energy method) | Orr (1907), Serrin; Hou–Wang–Yang coercive + compact | the proof (IX-2) works in an L²/H¹ framework, where the tail needs K² > Re‖S₋‖, not K > Re‖u‖ | design (`CAP_PLAN_IX2.md`) |
| Unrestarted Krylov with logged convergence | numerical linear algebra (restarted GMRES stagnation; Embree) | removes all early "Newton stalls" | in use |

## Candidates not yet used

- **Deflation** (Farrell–Birkisson–Funke 2015, deflated continuation). Finds several distinct solutions of a discretised PDE from one initial guess, and traces disconnected bifurcation branches. Exact coherent structures are precisely disconnected branches.
- **Dörfler marking / adaptive spectral sets** (adaptive FEM; Cohen–Dahmen–DeVore adaptive wavelets). Enlarge the retained mode set where the a-posteriori residual is largest. The same residual is the proof's Y₀.
- **Krylov subspace recycling** (GCRO-DR, Parks–de Sturler). Reuse Krylov information across Newton and continuation steps.
- **Spurious-solution detection by Newton–Kantorovich across resolutions.** A coarse solution is "real" if the fine-grid Newton–Kantorovich condition holds at its interpolant. This is a cheap floating-point preview of the proof itself.
