"""Benchmark: GMRES iterations for J v = b at a 3D state, block-diagonal streak preconditioner vs harmonic SGS."""
import sys, time, json, os; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from scipy.sparse.linalg import LinearOperator, gmres
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner, HarmonicSGS
X, Re = sys.argv[1], float(sys.argv[2])
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re, a=0.6)
x = np.load(X); n = x.size; h = W.project(W.from_vec(x))
print(f"state |rhs|/|u| = {W.norm(W.rhs(h))/W.norm(h):.1e}", flush=True)
M = StreakPreconditioner(W, h, log=print)
rng = np.random.default_rng(0)
bs = {"dG/dRe": nk.dG_dRe(W, x), "random": nk.dG_of(W, x, W.to_vec(W.project(W.spec(rng.standard_normal((3, 32, 64, 32))))))}
pre = {"block-diag": M}
for mm in (1, 2, 3):
    pre[f"SGS m<={mm}"] = HarmonicSGS(M, h, mmax=mm)
for bn, b in bs.items():
    for pn, P in pre.items():
        cnt = [0]
        def AP(y): cnt[0] += 1; return nk.dG_of(W, x, P(y))
        t = time.time()
        y, info = gmres(LinearOperator((n, n), matvec=AP, dtype=float), b, rtol=1e-6, restart=400, maxiter=1)
        tr = np.linalg.norm(nk.dG_of(W, x, P(y)) - b)/np.linalg.norm(b)
        print(f"{bn:8s} {pn:12s}: its={cnt[0]:4d} info={info} true rel res={tr:.1e}  time={time.time()-t:.0f}s", flush=True)
