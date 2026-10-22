"""Pseudo-arclength continuation in Re of an (unforced) Waleffe-flow equilibrium on the graded grid.
Parameter q = Re/100.  Bordered Newton-Krylov (streak preconditioner, right-preconditioned GMRES,
inexact-Newton forcing term), secant tangents.  Detects folds (sign change of dRe/ds) and logs
invariants and spectral tails at every point.

Usage: python scripts/continue_Re_mapped.py alpha gamma Re0 a Nx Ny Nz X.npy dRe0 Re_min tag [direction=-1]
"""
import json, os, sys, time
import numpy as np
import scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner, HarmonicSGS

alpha, gamma, Re0, amap = map(float, sys.argv[1:5])
Nx, Ny, Nz = map(int, sys.argv[5:8])
X0 = sys.argv[8]; dRe0 = float(sys.argv[9]); Re_min = float(sys.argv[10]); tag = sys.argv[11]
direction = float(sys.argv[12]) if len(sys.argv) > 12 else -1.0
out = os.path.join(os.path.dirname(__file__), "..", "results", f"contRe_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")
def P(*x):
    s = " ".join(str(t) for t in x); print(s, flush=True); logf.write(s + "\n"); logf.flush()

W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, Ny, Nz, Re0, a=amap)
mask3d = W.KX != 0
def G(x, q):
    W.set_Re(100.0*q)
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + W.project(W.fh))).ravel()
def J(x, q, v):
    W.set_Re(100.0*q); return nk.dG_of(W, x, v)
def Gp(x, q):
    W.set_Re(100.0*q); return 100.0*nk.dG_dRe(W, x)
SGS_M = int(os.environ.get("PRECOND_SGS", "0"))   # 0: block-diagonal streak preconditioner; m>0: harmonic SGS over m<=SGS_M
def factory(x, q):
    W.set_Re(100.0*q)
    h = W.project(W.from_vec(x))
    M = StreakPreconditioner(W, h, log=P)
    return M if SGS_M == 0 else HarmonicSGS(M, h, mmax=SGS_M)
def inv(x, q):
    W.set_Re(100.0*q)
    h = W.project(W.from_vec(x)); d = h - W.lamh
    n_all = Nx*Ny*Nz
    Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n_all
    az = np.abs(h).max(axis=(0, 1, 2))/n_all; mz = np.rint(np.abs(sf.fftfreq(Nz)*Nz)).astype(int)
    return dict(Re=100.0*q, E=W.energy(d), E3d=0.5*W.norm(d*mask3d[None])**2,
                D=W.dissipation(h)/(np.pi**2/4), s_tail=float(Cs[Ny//2-2:Ny//2+2].max()),
                z_tail=float(az[mz == int(Nz/3)].max()))

P(f"=== Re continuation alpha={alpha} gamma={gamma} grid {Nx}x{Ny}x{Nz} a={amap} from Re={Re0}  {time.ctime()}")
pc = ct.PrecondCache(factory, rebuild_its=150, log=P)
if os.environ.get("RESUME"):
    pts = json.load(open(os.path.join(out, "branch.json")))
    x0 = np.load(os.path.join(out, "x_prev.npy")); q0 = pts[-2]["Re"]/100.0
    x1 = np.load(os.path.join(out, "x_last.npy")); q1 = pts[-1]["Re"]/100.0
    P(f"resume from Re={100*q1:.4f} (prev {100*q0:.4f}); |G| = {ct.rms(G(x1, q1)):.1e}, {ct.rms(G(x0, q0)):.1e}")
else:
    q0 = Re0/100.0
    x0, ok = ct.newton_fixed(G, J, np.load(X0), q0, tol=1e-11, maxit=10, log=P, pcache=pc, forcing=1e-4, stall=1e-9)
    q1 = (Re0 + direction*dRe0)/100.0
    x1, ok1 = ct.newton_fixed(G, J, x0, q1, tol=1e-11, maxit=12, log=P, pcache=pc, forcing=1e-4, stall=1e-9)
    if not (ok and ok1):
        P("stop reason: initial Newton failed"); sys.exit(1)
    pts = [inv(x0, q0), inv(x1, q1)]
    for p_ in pts: P(f"Re={p_['Re']:.4f} E'={p_['E']:.8e} E3d={p_['E3d']:.6e} D/Dlam={p_['D']:.8f} tails s={p_['s_tail']:.1e} z={p_['z_tail']:.1e}")
    np.save(os.path.join(out, "x_prev.npy"), x0); np.save(os.path.join(out, "x_last.npy"), x1)
n = x0.size
d = np.concatenate([(x1 - x0)/np.sqrt(n), [q1 - q0]]); ds = np.linalg.norm(d); t = d/ds
if os.environ.get("DS0"): ds = min(ds, float(os.environ["DS0"]))
x, q, tx, tp = x1, q1, t[:n], t[n]
hit = None
for step in range(500):
    # continuation tolerance 1e-8 (accept < 1e-7; grid error ~1e-4 at Ny=64); GMRES capped at 100 its per solve; polish kept states separately
    xn, qn, okc, its = ct.arclength(G, J, Gp, x, q, tx, tp, ds, pcache=pc, log=P, forcing=1e-3,
                                    tol=float(os.environ.get("CONT_TOL", "1e-8")), restart=100, maxiter=1)
    if not okc:
        ds *= 0.5; P(f"  step {step}: corrector failed; ds -> {ds:.3g}")
        if ds < 1e-5: hit = "ds too small"; break
        continue
    d = np.concatenate([(xn - x)/np.sqrt(n), [qn - q]]); tn = d/np.linalg.norm(d)
    fold = np.sign(tn[n]) != np.sign(tp) and tp != 0
    os.replace(os.path.join(out, "x_last.npy"), os.path.join(out, "x_prev.npy"))
    x, q, tx, tp = xn, qn, tn[:n], tn[n]
    np.save(os.path.join(out, "x_last.npy"), x)
    p_ = inv(x, q); pts.append(p_)
    json.dump(pts, open(os.path.join(out, "branch.json"), "w"), indent=1)
    P(f"Re={p_['Re']:.4f} E'={p_['E']:.8e} E3d={p_['E3d']:.6e} D/Dlam={p_['D']:.8f} dRe/ds={100*tp:+.3e} ds={ds:.3g} its={its} tails s={p_['s_tail']:.1e} z={p_['z_tail']:.1e}")
    if fold:
        P(f"FOLD between Re={pts[-2]['Re']:.4f} and Re={pts[-1]['Re']:.4f}")
        np.save(os.path.join(out, f"x_fold_{step}.npy"), x)
    if its <= 3: ds = min(ds*1.4, 0.2)
    if 100*q < Re_min: hit = "Re below Re_min"; break
    if fold and sum(1 for a, b in zip(pts[:-1], pts[1:]) if (b['Re'] - a['Re'])*direction < 0) > 8: hit = "8 steps past fold"; break
    if p_['E3d'] < 1e-9: hit = "collapsed onto 2D"; break
P("stop reason:", hit)
P(f"=== end {time.ctime()}")
