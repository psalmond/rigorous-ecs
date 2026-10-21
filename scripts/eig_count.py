"""W4: rightmost eigenvalues (symmetric subspace) of an equilibrium of Waleffe flow on the graded grid,
by Arnoldi on the linearised time-T map (time-stepper; stiff modes crushed).  Reports the number of
eigenvalues with Re(lambda) > 0 and the residual of each pair.

Usage: python scripts/eig_count.py alpha gamma Re a Nx Ny Nz X.npy k T dt tag
"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import newton as nk
from ecs.mapped import WaleffeMapped

alpha, gamma, Re, amap = map(float, sys.argv[1:5])
Nx, Ny, Nz = map(int, sys.argv[5:8])
X0 = sys.argv[8]; k = int(sys.argv[9]); T = float(sys.argv[10]); dt = float(sys.argv[11]); tag = sys.argv[12]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"eig_{tag}")
os.makedirs(out, exist_ok=True)
def P(*x): print(" ".join(str(t) for t in x), flush=True)

W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, Ny, Nz, Re, a=amap)
x = np.load(X0)
h = W.project(W.from_vec(x))
P(f"=== eig count {Nx}x{Ny}x{Nz} a={amap} Re={Re} k={k} T={T} dt={dt}  {time.ctime()}")
P(f"state check: |rhs|/|u| = {W.norm(W.rhs(h))/W.norm(h):.2e}")
t0 = time.time()
res = nk.eigs_timestepper(W, x, k=k, T=T, dt=dt, tol=1e-9, seed=1)
P(f"Arnoldi done in {time.time()-t0:.0f}s")
nun = 0
rows = []
for lam, r in res:
    P(f"   lambda = {lam.real:+.6f} {lam.imag:+.6f}i   residual {r:.1e}")
    rows.append(dict(re=float(lam.real), im=float(lam.imag), res=float(r)))
    if lam.real > 0: nun += 1
P(f"number of eigenvalues with Re > 0 among the {len(res)} computed: {nun}  (complex pairs count 2)")
P(f"   smallest computed |mu| = exp(T*min Re) = {np.exp(T*min(l.real for l, _ in res)):.4f} (must be < 1 for the count to be complete)")
json.dump(dict(grid=[Nx, Ny, Nz], T=T, dt=dt, eigs=rows, n_unstable=nun), open(os.path.join(out, "eigs.json"), "w"), indent=1)
P(f"=== end {time.ctime()}")
