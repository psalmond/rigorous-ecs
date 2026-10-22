"""Smallest-magnitude eigenvalues of the Newton Jacobian J = dG at an equilibrium (symmetric subspace),
by block inverse iteration with GMRES solves (streak preconditioner) and Rayleigh-Ritz on the block.
A near-zero eigenvalue signals a fold or branch point nearby.
Usage: python scripts/inverse_iter.py X.npy Re [nblock=3] [iters=12]"""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.linalg import qr, eig
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
X, Re = sys.argv[1], float(sys.argv[2]); nb = int(sys.argv[3]) if len(sys.argv) > 3 else 3; its = int(sys.argv[4]) if len(sys.argv) > 4 else 12
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re, a=0.6)
x = np.load(X); n = x.size; h = W.project(W.from_vec(x))
print(f"=== inverse iteration Re={Re} |rhs|/|u|={W.norm(W.rhs(h))/W.norm(h):.1e}", flush=True)
M = StreakPreconditioner(W, h, log=print)
J = lambda v: nk.dG_of(W, x, v)
AP = LinearOperator((n, n), matvec=lambda y: J(M(y)), dtype=float)
def Jinv(b):
    y, info = gmres(AP, b, rtol=1e-9, restart=300, maxiter=2)
    return M(y)
rng = np.random.default_rng(1)
V = np.stack([W.to_vec(W.project(W.spec(rng.standard_normal((3, W.Nx, W.Ny, W.Nz))))) for _ in range(nb)], axis=1)
V, _ = qr(V, mode="economic")
for k in range(its):
    t = time.time()
    Z = np.stack([Jinv(V[:, j]) for j in range(nb)], axis=1)
    V, _ = qr(Z, mode="economic")
    JV = np.stack([J(V[:, j]) for j in range(nb)], axis=1)
    mu, _ = eig(V.T @ JV)
    mu = mu[np.argsort(np.abs(mu))]
    res = np.linalg.norm(JV - V @ (V.T @ JV)) / np.sqrt(nb)
    print(f"it {k}: Ritz values of J (smallest |.|): " + "  ".join(f"{m.real:+.3e}{m.imag:+.2e}i" for m in mu) + f"   block res {res:.1e}  ({time.time()-t:.0f}s)", flush=True)
