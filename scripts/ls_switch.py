"""Branch switching at a Z2 pitchfork of the 2D streak branch via the Lyapunov-Schmidt normal form,
then pseudo-arclength continuation of the 3D branch in eps down to eps = 0.

Why not Keller's (phi, 0)-tangent arclength (keller_switch.py): at a pitchfork the bordered system with
tangent (phi, 0) is singular along the symmetric-branch direction (-J^-1 gp, 1), and here |x_q| ~ 250
(lift-up) makes that direction dominate.  The normal form gives the 3D branch to O(a^3) instead:

  G quadratic  =>  D2G[u, v] = G(x+u+v) - G(x+u) - G(x+v) + G(x)  exactly (polarisation).
  v, psi : right/left singular vectors of the alpha-harmonic block of J at (x_c, q_c)  (dense SVD)
  x_q    = -J^-1 Gp            (kx = 0; the streak preconditioner is the exact inverse there)
  w2     = -J^-1 [1/2 D2G[v, v]]_{kx != alpha}   (exact block inverse)
  mu     = psi . D2G[x_q, v],   c3 = psi . D2G[v, w2],   s0 = psi . J v
  reduced equation  s0 + mu (q - q_c) + c3 a^2 = 0   =>   q(a) = q_c* - (c3/mu) a^2,  q_c* = q_c - s0/mu
  3D branch         x(a) = x_c + (q(a) - q_c) x_q + a v + a^2 w2 + O(a^3)

c3/mu must come out real (equivariance); it is logged as a check.  Then Newton at FIXED q(a), with the
preconditioner built at the guess's own mean flow (not at x_c, where it is singular along v).

Usage: python scripts/ls_switch.py alpha gamma Re Nx Ny Nz a_map  tag  [amplitude]
       reads results/keller_<tag>/x_c.npy and bifpoint.json (from keller_switch.py)
"""
import json, os, sys, time
import numpy as np
import scipy.fft as sf
from scipy.linalg import svd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner, block_vec_to_field

alpha, gamma, Re = map(float, sys.argv[1:4])
Nx, Ny, Nz = map(int, sys.argv[4:7])
amap = float(sys.argv[7])
tag = sys.argv[8]
A0 = float(sys.argv[9]) if len(sys.argv) > 9 else 0.4
src = os.path.join(os.path.dirname(__file__), "..", "results", f"keller_{tag}")
out = os.path.join(os.path.dirname(__file__), "..", "results", f"ls_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")
def P(*x):
    s = " ".join(str(t) for t in x); print(s, flush=True); logf.write(s + "\n"); logf.flush()

W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, Ny, Nz, Re, a=amap)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0*X, gamma*np.cos(np.pi*Yg/2)*np.cos(gamma*Z), (np.pi/2)*np.sin(np.pi*Yg/2)*np.sin(gamma*Z)])
Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2/4) / Re
fP = W.project(W.fh)
EPS_SCALE = 0.01
i1 = int(np.argmin(np.abs(W.KX[:, 0, 0] - alpha)))
amask = np.isclose(np.abs(W.KX), alpha)
mask3d = W.KX != 0

def G(x, q):
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + q*EPS_SCALE*Frh)).ravel()
def J(x, q, v): return nk.dG_of(W, x, v)
def Gp(x=None, q=None): return EPS_SCALE * W.phys(W.stokes_solve(Frh)).ravel()
def factory(x, q): return StreakPreconditioner(W, W.project(W.from_vec(x)), log=P)
def diag(x):
    h = W.project(W.from_vec(x)); d = h - W.lamh
    return W.energy(d), 0.5*W.norm(d*mask3d[None])**2

P(f"=== LS switch alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz} a={amap}  {time.ctime()}")
xc = np.load(os.path.join(src, "x_c.npy"))
qc = json.load(open(os.path.join(src, "bifpoint.json")))["eps_c"] / EPS_SCALE
n = xc.size
P(f"base: eps_c={qc*EPS_SCALE:.8f}  |G(x_c)|={ct.rms(G(xc, qc)):.2e}")

RESUME = os.environ.get("LS_RESUME")
FORCING = float(os.environ.get("LS_FORCING", "1e-3"))
pcache = ct.PrecondCache(factory, rebuild_its=40, log=P)
if RESUME:
    pts = json.load(open(os.path.join(out, "branch.json")))
    x2 = np.load(os.path.join(out, "x3d_last.npy")); q2 = pts[-1]["eps"]/EPS_SCALE
    x1 = np.load(os.path.join(out, "x3d_prev.npy")); q1 = pts[-2]["eps"]/EPS_SCALE
    P(f"resume from eps={q2*EPS_SCALE:.8f} (prev {q1*EPS_SCALE:.8f}); |G|={ct.rms(G(x2, q2)):.2e}, {ct.rms(G(x1, q1)):.2e}")
else:
    # ---------------- normal form
    t0 = time.time()
    Mc = StreakPreconditioner(W, W.project(W.from_vec(xc)), log=P, keep_dense=(i1,))
    def blk(v): return W.from_vec(v)[:, i1][:, :, Mc.kz_idx].reshape(-1)
    def nonalpha(v):
        h = W.from_vec(v); h[:, amask] = 0; return W.to_vec(h)
    def D2(u, v, x=xc, q=qc): return G(x+u+v, q) - G(x+u, q) - G(x+v, q) + G(x, q)
    U, S, Vh = svd(Mc.dense[i1])
    psi, vb = U[:, -1], Vh[-1].conj()
    P(f"alpha block: smallest singular values {S[-3:]}  ({time.time()-t0:.0f}s)")
    # real symmetric field from vb: choose the phase that makes it symmetric
    best = None
    for th in np.linspace(0, np.pi, 65):
        f = block_vec_to_field(Mc, i1, vb, th)
        fr = W.norm(W.project_sym(f)) / W.norm(f)
        if best is None or fr > best[0]: best = (fr, th)
    P(f"null vector: symmetric fraction {best[0]:.6f} at phase {best[1]:.4f}")
    v = W.to_vec(W.project(block_vec_to_field(Mc, i1, vb, best[1])))
    v /= np.linalg.norm(v)
    xq = -Mc(Gp())
    w2 = -Mc(nonalpha(0.5*D2(v, v)))
    s0 = np.vdot(psi, blk(J(xc, qc, v)))
    mu = np.vdot(psi, blk(D2(xq, v)))
    c3 = np.vdot(psi, blk(D2(v, w2)))
    r = c3/mu
    qcs = qc - (s0/mu).real
    P(f"s0={s0:.3e}  mu={mu:.4e}  c3={c3:.4e}  c3/mu={r:.5e} (imag/real={abs(r.imag/r.real):.1e}: should be ~0)")
    P(f"|v|=1 |x_q|={np.linalg.norm(xq):.3e} |w2|={np.linalg.norm(w2):.3e}; |J v|={np.linalg.norm(J(xc, qc, v)):.2e}")
    r = r.real
    kind = "SUBcritical (3D branch at eps < eps_c)" if r > 0 else "SUPERcritical (3D branch at eps > eps_c)"
    P(f"exact pitchfork eps_c* = {qcs*EPS_SCALE:.8f};  q - q_c* = {-r:+.5e} a^2  -> {kind}")
    json.dump(dict(eps_c_star=qcs*EPS_SCALE, c3_over_mu=r, mu=[mu.real, mu.imag], c3=[c3.real, c3.imag],
                   s0=[s0.real, s0.imag], sigma_min=float(S[-1]), sigma_next=float(S[-2])),
              open(os.path.join(out, "normal_form.json"), "w"), indent=1)
    np.save(os.path.join(out, "v.npy"), v); np.save(os.path.join(out, "w2.npy"), w2); np.save(os.path.join(out, "xq.npy"), xq)
    del Mc, U, Vh

    def ansatz(a):
        qa = qcs - r*a*a
        return xc + (qa - qc)*xq + a*v + a*a*w2, qa
    for a in (0.1, 0.2, 0.4, 0.8, 1.6):
        xa, qa = ansatz(a)
        g = G(xa, qa); h = W.from_vec(g)
        ga = h.copy(); ga[:, ~amask] = 0
        P(f"   ansatz a={a:.2f}: eps={qa*EPS_SCALE:.8f}  |G| rms {ct.rms(g):.2e} (alpha part {ct.rms(W.to_vec(ga)):.2e})")

    # ---------------- first 3D point: Newton at fixed q(a)
    pts = []
    def newton_at(a):
        xa, qa = ansatz(a)
        P(f"Newton on the 3D branch at a={a}, eps={qa*EPS_SCALE:.8f}")
        pcache.Minv = None
        x, ok = ct.newton_fixed(G, J, xa, qa, tol=1e-11, maxit=20, log=P, pcache=pcache)
        E, E3 = diag(x)
        amp = np.dot(x - xc, v)
        P(f"   -> converged={ok}  E'={E:.6e} E3d={E3:.5e}  <x-x_c, v>={amp:.4f} (target {a})")
        return x, qa, ok
    x1, q1, ok1 = newton_at(A0)
    if not ok1:
        P("stop reason: first Newton failed"); sys.exit(1)
    np.save(os.path.join(out, f"x3d_a{A0:.3f}.npy"), x1)
    x2, q2, ok2 = newton_at(1.5*A0)
    if not ok2:
        P("stop reason: second Newton failed"); sys.exit(1)
    np.save(os.path.join(out, f"x3d_a{1.5*A0:.3f}.npy"), x2)
    for (xx, qq) in ((x1, q1), (x2, q2)):
        E, E3 = diag(xx); pts.append(dict(eps=qq*EPS_SCALE, E=E, E3d=E3))
# secant tangent in the scaled norm
d = np.concatenate([(x2 - x1)/np.sqrt(n), [q2 - q1]])
ds = np.linalg.norm(d); t = d/ds
tx, tp = t[:n], t[n]
x, q = x2, q2
P(f"secant tangent: deps/ds={tp*EPS_SCALE:+.3e}, initial ds={ds:.3e}")
hit = None
for step in range(600):
    xn, qn, okc, its = ct.arclength(G, J, Gp, x, q, tx, tp, ds, pcache=pcache, log=P, forcing=FORCING)
    if not okc:
        ds *= 0.5; P(f"  step {step}: corrector failed; ds -> {ds:.3g}")
        if ds < 1e-5: hit = "ds too small"; break
        continue
    d = np.concatenate([(xn - x)/np.sqrt(n), [qn - q]])
    t = d/np.linalg.norm(d)        # secant tangent (robust near folds; avoids a near-singular tangent solve)
    x, q, tx, tp = xn, qn, t[:n], t[n]
    E, E3 = diag(x)
    pts.append(dict(eps=q*EPS_SCALE, E=E, E3d=E3))
    P(f"3D eps={q*EPS_SCALE:+.8f} E'={E:.6e} E3d={E3:.5e} deps/ds={tp*EPS_SCALE:+.2e} ds={ds:.3g} its={its}")
    if os.path.exists(os.path.join(out, "x3d_last.npy")):
        os.replace(os.path.join(out, "x3d_last.npy"), os.path.join(out, "x3d_prev.npy"))
    np.save(os.path.join(out, "x3d_last.npy"), x)
    json.dump(pts, open(os.path.join(out, "branch.json"), "w"), indent=1)
    if its <= 3: ds = min(ds*1.4, 0.08)
    if q < 0: hit = "cross"; break
    if E3 < 1e-12 and step > 3: hit = "collapsed onto 2D"; break
    if q*EPS_SCALE > 3*qc*EPS_SCALE: hit = "eps too large"; break
P("stop reason:", hit)
if hit == "cross":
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
