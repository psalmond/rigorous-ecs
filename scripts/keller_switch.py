"""Keller branch switching from a steady bifurcation of the 2D streak state onto the
3D branch, then pseudo-arclength continuation of the 3D branch in the roll-forcing
amplitude eps down to eps = 0 (an equilibrium of unforced Waleffe flow).

1. The bifurcation is bracketed by two saved 2D states (eps1 < eps2) and the
   crossing real eigenvalues lam1 < 0 < lam2.  Locate eps_c by secant on the
   critical eigenvalue (2D Newton + symmetric block eigensolver at each trial).
2. At (x_c, eps_c) the critical eigenvector phi spans the kernel.  The 2D branch
   is invariant under the half-period shift tau (x -> x + Lx/2), which maps
   phi -> -phi, so the bifurcation is a Z2 pitchfork.  The 3D branch leaves
   tangent to (phi, 0).
3. Pseudo-arclength (bordered Newton-Krylov, streak preconditioner) starting along
   (phi, 0); orientation kept by tangent continuity.  The continuation parameter
   is q = eps / EPS_SCALE, so state and parameter have comparable scales.

Usage: python scripts/keller_switch.py alpha gamma Re Nx Ny Nz a  X1.npy eps1 lam1  X2.npy eps2 lam2  tag
"""
import json, os, sys, time
import numpy as np
import scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner, block_eigs_sym, block_vec_to_field

alpha, gamma, Re = map(float, sys.argv[1:4])
Nx, Ny, Nz = map(int, sys.argv[4:7])
a = float(sys.argv[7])
X1, e1, l1 = sys.argv[8], float(sys.argv[9]), float(sys.argv[10])
X2, e2, l2 = sys.argv[11], float(sys.argv[12]), float(sys.argv[13])
tag = sys.argv[14]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"keller_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")
def P(*x):
    s = " ".join(str(t) for t in x); print(s, flush=True); logf.write(s + "\n"); logf.flush()

W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, Ny, Nz, Re, a=a)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0*X, gamma*np.cos(np.pi*Yg/2)*np.cos(gamma*Z), (np.pi/2)*np.sin(np.pi*Yg/2)*np.sin(gamma*Z)])
Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2/4) / Re
fP = W.project(W.fh)
mask3d = W.KX != 0
i1 = int(np.argmin(np.abs(W.KX[:, 0, 0] - alpha)))
EPS_SCALE = 0.01

def G(x, q):
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + q*EPS_SCALE*Frh)).ravel()
def J(x, q, v): return nk.dG_of(W, x, v)
def Gp(x, q): return EPS_SCALE * W.phys(W.stokes_solve(Frh)).ravel()
def factory(x, q): return StreakPreconditioner(W, W.project(W.from_vec(x)), log=P)
def diag(x):
    h = W.project(W.from_vec(x)); d = h - W.lamh
    return W.energy(d), 0.5*W.norm(d*mask3d[None])**2
def critical(x):
    pc = StreakPreconditioner(W, W.project(W.from_vec(x)), keep_dense=(i1,), only=(i1,))
    vals, vecs = block_eigs_sym(pc, i1)
    best = None
    for j in np.argsort(np.abs(vals.real)):
        if abs(vals[j].imag) > 1e-7: continue
        f0 = block_vec_to_field(pc, i1, vecs[:, j], 0.0); f9 = block_vec_to_field(pc, i1, vecs[:, j], np.pi/2)
        fr, th = max((W.norm(W.project_sym(np.cos(t)*f0 + np.sin(t)*f9))/W.norm(np.cos(t)*f0 + np.sin(t)*f9), t) for t in np.linspace(0, np.pi, 33))
        viscous = np.isclose(vals[j].real, -(alpha**2 + gamma**2)/Re, atol=2e-5)  # streak-uncoupled mode
        if fr > 0.99 and abs(vals[j].real) < 0.02 and not viscous:
            best = (vals[j].real, W.project(np.cos(th)*f0 + np.sin(th)*f9)); break
    return best

P(f"=== Keller switch alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz} a={a}  {time.ctime()}")
x1, x2 = np.load(X1), np.load(X2)
pcache = ct.PrecondCache(factory, rebuild_its=40, log=P)
# ---- 1. secant on the critical eigenvalue (skipped on resume: KELLER_RESUME=<eps_c>)
if os.environ.get("KELLER_RESUME"):
    ec = float(os.environ["KELLER_RESUME"])
    xc, ok = ct.newton_fixed(G, J, np.load(os.path.join(out, "x_c.npy")), ec/EPS_SCALE, tol=1e-11, maxit=10, log=P, pcache=pcache)
    lc, phi_h = critical(xc)
    P(f"resume: eps_c={ec:.7f} newton converged={ok} critical eigenvalue {lc:+.3e}")
else:
    for k in range(3):
        ec = e1 - l1*(e2 - e1)/(l2 - l1)
        xg = x1 + (x2 - x1)*(ec - e1)/(e2 - e1)
        xc, ok = ct.newton_fixed(G, J, xg, ec/EPS_SCALE, tol=1e-11, maxit=10, log=lambda s: None, pcache=pcache)
        lc, phi_h = critical(xc)
        P(f"secant {k}: eps={ec:.7f}  converged={ok}  critical eigenvalue {lc:+.3e}")
        if abs(lc) < 2e-4: break
        if lc < 0: x1, e1, l1 = xc, ec, lc
        else: x2, e2, l2 = xc, ec, lc
np.save(os.path.join(out, "x_c.npy"), xc)
phi = W.to_vec(phi_h)
np.save(os.path.join(out, "phi.npy"), phi)
json.dump(dict(eps_c=ec, lam_c=lc), open(os.path.join(out, "bifpoint.json"), "w"))
P(f"bifurcation point eps_c={ec!r}, critical eigenvalue {lc:+.3e}; |phi|_x-mean = {np.abs(W.from_vec(phi)[:, 0]).max():.1e} (should be ~0)")
# ---- 2/3. arclength along (phi, 0)
n = xc.size
tx = phi/np.linalg.norm(phi); tp = 0.0
x, q = xc, ec/EPS_SCALE
ds = float(os.environ.get("KELLER_DS", "0.01"))
# Keller second-order predictor.  G is quadratic in x, so
#   G(x_c + d phi) = d J phi + (1/2) D2G[d phi, d phi]   (G(x_c) = 0).
# The quadratic term lives in the kx = 0, +-2 alpha harmonics, where the streak preconditioner is the
# EXACT Jacobian at the 2D base and is nonsingular; so w2 = -M^-1 (non-alpha part) is exact.
Mx0 = pcache.get(xc, q)
amask = np.isclose(np.abs(W.KX), alpha)
def keller_pred(ds):
    x0 = xc + ds*np.sqrt(n)*tx
    r0 = G(x0, q)
    hr = W.from_vec(r0); hr[:, amask] = 0
    xp = x0 - Mx0(W.to_vec(hr))
    P(f"Keller predictor ds={ds:.4g}: |G| first-order {ct.rms(r0):.3e} -> second-order {ct.rms(G(xp, q)):.3e}")
    return xp
hit = None
pts = []
for step in range(400):
    xp_kw = dict(x_pred=keller_pred(ds), p_pred=q) if not pts else {}
    xn, qn, ok, its = ct.arclength(G, J, Gp, x, q, tx, tp, ds, pcache=pcache, log=P, coarse=True, **xp_kw)
    if not ok:
        ds *= 0.5; P(f"  step {step}: corrector failed; ds -> {ds:.3g}")
        if ds < 1e-4: hit = "ds too small"; break
        continue
    tnew = ct.tangent(J, Gp, xn, qn, prev=(tx, tp), pcache=pcache)
    x, q, (tx, tp) = xn, qn, tnew
    E, E3 = diag(x)
    pts.append(dict(eps=q*EPS_SCALE, E=E, E3d=E3))
    P(f"3D eps={q*EPS_SCALE:+.7f} E'={E:.6e} E3d={E3:.5e} deps/ds={tp*EPS_SCALE:+.2e} ds={ds:.3g} its={its}")
    np.save(os.path.join(out, "x3d_last.npy"), x)
    json.dump(pts, open(os.path.join(out, "branch.json"), "w"), indent=1)
    if its <= 3: ds = min(ds*1.4, 0.08)
    if q < 0: hit = "cross"; break
    if E3 < 1e-10 and step > 3: hit = "collapsed onto 2D"; break
    if q*EPS_SCALE > 3*ec: hit = "eps too large"; break
P("stop reason:", hit)
if hit == "cross":
    (pa, xa), (pb, xb) = (pts[-2]["eps"], None), (pts[-1]["eps"], x)
    xe, ok = ct.newton_fixed(G, J, x, 0.0, tol=1e-12, maxit=30, log=P, pcache=pcache)
    h = W.project(W.from_vec(xe)); E, E3 = diag(xe)
    rel = W.norm(W.rhs(h))/W.norm(h); Dr = W.dissipation(h)/Re/(np.pi**2/4/Re)
    n_all = Nx*Ny*Nz
    Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n_all; ms = np.rint(np.abs(sf.fftfreq(Ny)*Ny)).astype(int)
    az = np.abs(h).max(axis=(0, 1, 2))/n_all; mz = np.rint(np.abs(sf.fftfreq(Nz)*Nz)).astype(int)
    ax = np.abs(h).max(axis=(0, 2, 3))/n_all; mx = np.rint(np.abs(sf.fftfreq(Nx)*Nx)).astype(int)
    P(f"EQUILIBRIUM eps=0: converged={ok} |R|/|u|={rel:.2e} E'={E:.8e} E3d={E3:.8e} D/Dlam={Dr:.8f}")
    P("   s-spectrum: " + " ".join(f"{Cs[ms == m].max():.1e}" for m in range(Ny//2)))
    P("   z-spectrum: " + " ".join(f"{az[mz == m].max():.1e}" for m in range(int(Nz/3)+1)))
    P("   x-spectrum: " + " ".join(f"{ax[mx == m].max():.1e}" for m in range(int(Nx/3)+1)))
    np.save(os.path.join(out, "EQ.npy"), xe)
P(f"=== end {time.ctime()}")
