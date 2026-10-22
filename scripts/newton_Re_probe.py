"""Probe: plain Newton at fixed Re from a nearby state (zero-order predictor), logging |G| and the Newton
step size.  Usage: python scripts/newton_Re_probe.py X.npy Re0 dRe1 [dRe2 ...]"""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct, newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
X, Re0 = sys.argv[1], float(sys.argv[2]); dREs = [float(a) for a in sys.argv[3:]]
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re0, a=0.6)
def G(x, q):
    W.set_Re(100*q); h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + W.project(W.fh))).ravel()
def J(x, q, v): W.set_Re(100*q); return nk.dG_of(W, x, v)
def fac(x, q): W.set_Re(100*q); return StreakPreconditioner(W, W.project(W.from_vec(x)), log=print)
x0 = np.load(X)
for d in dREs:
    q = (Re0 + d)/100
    print(f"=== Newton at Re={Re0+d:.4f} from the Re={Re0} state  {time.ctime()}", flush=True)
    pc = ct.PrecondCache(fac, rebuild_its=150)
    xs = [x0.copy()]
    def logf(s): print(s, flush=True)
    x, ok = ct.newton_fixed(G, J, x0.copy(), q, tol=1e-9, maxit=12, log=logf, pcache=pc, forcing=1e-4, stall=1e-8)
    print(f"   converged={ok}  |x - x0|/|x0| = {np.linalg.norm(x - x0)/np.linalg.norm(x0):.2e}", flush=True)
    if ok:
        np.save(os.path.join(os.path.dirname(X), f"x_probe_Re{Re0+d:.3f}.npy"), x)
