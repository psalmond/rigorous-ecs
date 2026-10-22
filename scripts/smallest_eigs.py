"""Smallest-magnitude eigenvalues of the Newton Jacobian J = dG (full space; J = I on range(I-P)),
by ARPACK Arnoldi on J^-1 (each application = right-preconditioned GMRES to rtol 1e-10).
Usage: python scripts/smallest_eigs.py X.npy Re [k=4]"""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from scipy.sparse.linalg import LinearOperator, gmres, eigs
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
X, Re = sys.argv[1], float(sys.argv[2]); k = int(sys.argv[3]) if len(sys.argv) > 3 else 4
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re, a=0.6)
x = np.load(X); n = x.size; h = W.project(W.from_vec(x))
print(f"=== smallest eigs of J, Re={Re}, |rhs|/|u|={W.norm(W.rhs(h))/W.norm(h):.1e}  {time.ctime()}", flush=True)
M = StreakPreconditioner(W, h, log=print)
J = lambda v: nk.dG_of(W, x, v)
AP = LinearOperator((n, n), matvec=lambda y: J(M(y)), dtype=float)
cnt = [0, 0]
def Jinv(b):
    cnt[0] += 1
    nit = [0]
    y, info = gmres(AP, b, rtol=1e-10, restart=300, maxiter=3, callback=lambda r: nit.__setitem__(0, nit[0]+1), callback_type="pr_norm")
    cnt[1] += nit[0]
    return M(y)
Pv = lambda z: W.to_vec(W.project(W.from_vec(z)))
v0 = Pv(np.random.default_rng(3).standard_normal(n))   # start in the symmetric subspace
t = time.time()
vals, vecs = eigs(LinearOperator((n, n), matvec=Jinv, dtype=float), k=k, which="LM", v0=v0, tol=1e-8, ncv=max(2*k+2, 12))
mu = 1.0/vals
o = np.argsort(np.abs(mu))
print(f"Arnoldi on J^-1: {cnt[0]} solves, {cnt[1]} GMRES its total, {time.time()-t:.0f}s", flush=True)
for j in o:
    v = vecs[:, j]
    r = np.linalg.norm(J(v.real) + 1j*J(v.imag) - mu[j]*v)/np.linalg.norm(v)
    sf_ = np.linalg.norm(Pv(v.real) + 1j*Pv(v.imag))/np.linalg.norm(v)
    print(f"   mu = {mu[j].real:+.4e} {mu[j].imag:+.3e}i   |J v - mu v|/|v| = {r:.1e}   in-subspace fraction {sf_:.3f}", flush=True)
