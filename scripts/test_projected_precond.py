"""Test: does symmetry/solenoidal projection of the preconditioner remove the GMRES stagnation?
M_tilde^-1 = P M^-1 P + (I - P), with P the solver's projection (dealias, symmetry, div-free)."""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from scipy.sparse.linalg import LinearOperator, gmres
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
X, Re = sys.argv[1], float(sys.argv[2])
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re, a=0.6)
x = np.load(X); n = x.size; h0 = W.from_vec(x); h = W.project(h0)
Pv = lambda z: W.to_vec(W.project(W.from_vec(z)))
rng = np.random.default_rng(0); z = rng.standard_normal(n)
print(f"idempotency |P P z - P z|/|P z| = {np.linalg.norm(Pv(Pv(z)) - Pv(z))/np.linalg.norm(Pv(z)):.1e}", flush=True)
v = z - Pv(z)
print(f"J on (I-P) range: |J v - v|/|v| = {np.linalg.norm(nk.dG_of(W, x, v) - v)/np.linalg.norm(v):.1e}", flush=True)
g = W.phys(h0 + W.stokes_solve(W.nonlin(h) + W.project(W.fh))).ravel()
print(f"|g| = {np.linalg.norm(g)/np.sqrt(n):.2e}, |(I-P)g|/|g| = {np.linalg.norm(g - Pv(g))/np.linalg.norm(g):.2f}", flush=True)
M = StreakPreconditioner(W, h, log=print)
Mt = lambda r: Pv(M(Pv(r))) + (r - Pv(r))
print(f"M on (I-P) range: |M^-1 v - v|/|v| = {np.linalg.norm(M(v) - v)/np.linalg.norm(v):.1e}", flush=True)
for name, Pre in (("M (current)", M), ("P M P + (I-P)", Mt)):
    cnt = [0]
    def AP(y): cnt[0] += 1; return nk.dG_of(W, x, Pre(y))
    t = time.time()
    y, info = gmres(LinearOperator((n, n), matvec=AP, dtype=float), -g, rtol=1e-6, restart=200, maxiter=1)
    dz = Pre(y)
    lr = np.linalg.norm(nk.dG_of(W, x, dz) + g)/np.linalg.norm(g)
    xn = x + dz; hn = W.project(W.from_vec(xn))
    gn = W.phys(W.from_vec(xn) + W.stokes_solve(W.nonlin(hn) + W.project(W.fh))).ravel()
    print(f"{name:16s}: its={cnt[0]} info={info} lin rel res={lr:.1e}  |G| after Newton step: {np.linalg.norm(gn)/np.sqrt(n):.2e}  ({time.time()-t:.0f}s)", flush=True)
