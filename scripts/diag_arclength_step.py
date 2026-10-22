import sys, time, json; import numpy as np
sys.path.insert(0, "/home/claude/rigorous-ecs/src")
from ecs import continuation as ct, newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, 316.4171, a=0.6)
d = "/home/claude/rigorous-ecs/results/contRe_EQ_32x64x32/"
pts = json.load(open(d+"branch.json"))
x0 = np.load(d+"x_prev.npy"); q0 = pts[-2]["Re"]/100; x1 = np.load(d+"x_last.npy"); q1 = pts[-1]["Re"]/100
def G(x, q):
    W.set_Re(100.0*q); h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + W.project(W.fh))).ravel()
def J(x, q, v): W.set_Re(100.0*q); return nk.dG_of(W, x, v)
def Gp(x, q): W.set_Re(100.0*q); return 100.0*nk.dG_dRe(W, x)
def factory(x, q): W.set_Re(100.0*q); return StreakPreconditioner(W, W.project(W.from_vec(x)), log=print)
n = x0.size
dd = np.concatenate([(x1-x0)/np.sqrt(n), [q1-q0]]); ds = np.linalg.norm(dd); t = dd/ds
ds = float(sys.argv[1]) if len(sys.argv) > 1 else ds
print("tangent: tp =", t[n], " |tx| =", np.linalg.norm(t[:n]), " ds =", ds)
print("|G| at x1:", ct.rms(G(x1, q1)), " |Gp| rms:", ct.rms(Gp(x1, q1)))
pc = ct.PrecondCache(factory, rebuild_its=10**6, log=print)
t0 = time.time()
xn, qn, ok, its = ct.arclength(G, J, Gp, x1, q1, t[:n], t[n], ds, pcache=pc, log=print, forcing=1e-3, tol=1e-9, restart=100, maxiter=1)
np.save('/home/claude/rigorous-ecs/results/contRe_EQ_32x64x32/x_diag_step.npy', xn)
print(f"ok={ok} its={its} Re={100*qn:.4f} time {time.time()-t0:.0f}s")
