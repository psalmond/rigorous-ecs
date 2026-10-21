"""Self-sustaining-process route to a Waleffe-flow equilibrium on the GRADED grid,
with the streak block preconditioner.

A. 2D (x-independent) continuation in roll-forcing amplitude eps; at each eps
   the exact kx=alpha block eigenvalues locate the first REAL, SYMMETRIC
   instability of the streaky state.
B. Branch switch onto the 3D branch (Newton, preconditioned).
C. Pseudo-arclength continuation of the 3D branch in eps down to 0.
D. Newton at eps = 0 -> equilibrium of unforced Waleffe flow; diagnostics.

Usage: python scripts/ssp_mapped.py alpha gamma Re Nx Ny Nz a deps eps_max tag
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
a, deps, eps_max = map(float, sys.argv[7:10])
tag = sys.argv[10]
resume = sys.argv[11] if len(sys.argv) > 11 else None   # optional: saved 2D state x2d_epsXXXX.npy
resume_prev = sys.argv[12] if len(sys.argv) > 12 else None  # optional: previous saved 2D state (secant predictor)
out = os.path.join(os.path.dirname(__file__), "..", "results", f"sspm_{tag}")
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
i1 = int(np.argmin(np.abs(W.KX[:, 0, 0] - alpha)))  # harmonic index of kx = alpha

def G(x, eps):
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + eps*Frh)).ravel()
def J(x, eps, v): return nk.dG_of(W, x, v)
def Gp(x, eps): return W.phys(W.stokes_solve(Frh)).ravel()
def factory(x, p): return StreakPreconditioner(W, W.project(W.from_vec(x)), log=P)
def diag(x):
    h = W.project(W.from_vec(x)); d = h - W.lamh
    return W.energy(d), 0.5*W.norm(d*mask3d[None])**2
def tails(x):
    h = W.project(W.from_vec(x)); n = Nx*Ny*Nz
    Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n
    ms = np.rint(np.abs(sf.fftfreq(Ny)*Ny)).astype(int)
    ts = [Cs[ms == m].max() for m in range(Ny//2)]
    az = np.abs(h).max(axis=(0, 1, 2))/n; mz = np.rint(np.abs(sf.fftfreq(Nz)*Nz)).astype(int)
    tz = [az[mz == m].max() for m in range(int(Nz/3)+1)]
    ax = np.abs(h).max(axis=(0, 2, 3))/n; mxx = np.rint(np.abs(sf.fftfreq(Nx)*Nx)).astype(int)
    tx = [ax[mxx == m].max() for m in range(int(Nx/3)+1)]
    return ts, tz, tx

P(f"=== graded SSP alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz} a={a}  {time.ctime()}")
# ---------------- gate M9: laminar spectrum in the symmetry class must be stable and converged
def lam_top(Wg):
    pcl = StreakPreconditioner(Wg, Wg.project(Wg.lamh), keep_dense=(i1,), only=(i1,))
    v, _ = block_eigs_sym(pcl, i1)
    return v[np.argmax(v.real)]
l1 = lam_top(W)
Wf = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, int(1.5*Ny)//4*4, Nz, Re, a=a)
l2 = lam_top(Wf); del Wf
ok9 = l1.real < 0 and abs(l1 - l2) < 1e-4
P(f"M9 {'PASS' if ok9 else 'FAIL'}: laminar rightmost (sym class) {l1.real:+.6f}{l1.imag:+.5f}i ; at 1.5xNy {l2.real:+.6f}{l2.imag:+.5f}i")
if not ok9:
    sys.exit(3)
# ---------------- A: 2D continuation + exact block eigenvalues
x = W.to_vec(W.project(W.lamh)); eps = 0.0; found = None
x_prev, eps_prev = None, None
if resume:
    x = np.load(resume); eps = float(resume.split("eps")[-1].replace(".npy", ""))
    P(f"resuming from {resume} at eps={eps}")
    if resume_prev:
        x_prev = np.load(resume_prev); eps_prev = float(resume_prev.split("eps")[-1].replace(".npy", ""))
        P(f"secant history from {resume_prev} at eps={eps_prev}")
pcache2d = ct.PrecondCache(factory, rebuild_its=25, log=P)
prev_parity = int(os.environ.get("START_PARITY", "0"))   # parity at the resume point (0 = no real positive eigenvalues)   # reused across eps steps; rebuilt only if GMRES slows
while eps < eps_max:
    e_new = eps + deps
    # secant predictor (lift-up makes the streak response O(Re) sensitive to eps: zeroth-order predictors are too far)
    xg = x if x_prev is None else x + (x - x_prev) * (e_new - eps) / (eps - eps_prev)
    t0 = time.time()
    nlog = []
    xn, ok = ct.newton_fixed(G, J, xg, e_new, tol=1e-11, maxit=12, log=lambda s: nlog.append(s), pcache=pcache2d)
    x_prev, eps_prev, x, eps = x, eps, xn, e_new
    P(f"   2D Newton eps={eps:.5f}: {sum('newton p' in l for l in nlog)} its, {time.time()-t0:.0f}s; " + (nlog[-1].strip() if nlog else ""))
    if not ok:
        P(f"2D Newton failed at eps={eps}"); sys.exit(1)
    pc = StreakPreconditioner(W, W.project(W.from_vec(x)), keep_dense=(i1,), only=(i1,))
    vals, vecs = block_eigs_sym(pc, i1)
    order = np.argsort(-vals.real)
    E, _ = diag(x)
    best = []
    for j in order[:12]:
        lam = vals[j]
        if lam.real < -0.05: break
        f0 = block_vec_to_field(pc, i1, vecs[:, j], 0.0); f9 = block_vec_to_field(pc, i1, vecs[:, j], np.pi/2)
        ps = []
        for th in np.linspace(0, np.pi, 33):
            f = np.cos(th)*f0 + np.sin(th)*f9
            ps.append((W.norm(W.project_sym(f))/max(W.norm(f), 1e-300), th))
        frac, th = max(ps)
        best.append((lam, frac, th, j))
    P(f"2D eps={eps:.5f} E'={E:.4e}  rightmost block-{i1} eigs (sym fraction): " +
      "  ".join(f"{l.real:+.5f}{l.imag:+.4f}i({fr:.2f})" for l, fr, th, j in best[:5]))
    np.save(os.path.join(out, f"x2d_eps{eps:.5f}.npy"), x)
    # Steady bifurcation <=> a REAL symmetric eigenvalue crosses zero <=> the parity of the number of
    # real positive symmetric eigenvalues flips (complex-pair collisions on the real axis change it by 2).
    real_sym = [b for b in best if abs(b[0].imag) < 1e-7 and b[1] > 0.99]
    npos = sum(1 for b in real_sym if b[0].real > 0)
    P(f"   real symmetric eigenvalues: " + " ".join(f"{b[0].real:+.5f}" for b in real_sym) + f"   (#positive={npos}, parity={npos % 2})")
    if prev_parity is not None and npos % 2 != prev_parity:
        # the eigenvalue that crossed zero now has the sign that changed the count:
        # count went up -> it is the smallest POSITIVE one; count went down -> the largest NEGATIVE one
        pos = [b for b in real_sym if b[0].real > 0]
        neg = [b for b in real_sym if b[0].real <= 0]
        crossed = min(pos, key=lambda b: b[0].real) if (npos % 2 == 1 and pos) else max(neg, key=lambda b: b[0].real)
        P(f"   parity flip between eps={eps - deps:.5f} and {eps:.5f}: real eigenvalue {crossed[0].real:+.6f} crossed zero")
        found = (crossed, pc, vecs); break
    prev_parity = npos % 2
if found is None:
    P("no real symmetric instability found"); sys.exit(1)
(lam, frac, th, j), pc, vecs = found
P(f"steady symmetric bifurcation bracketed; switching at eps={eps:.5f}: lambda={lam.real:+.6f}, sym fraction {frac:.3f}")
phi = W.project(np.cos(th)*block_vec_to_field(pc, i1, vecs[:, j], 0.0) + np.sin(th)*block_vec_to_field(pc, i1, vecs[:, j], np.pi/2))
phi = W.to_vec(phi); phi /= ct.rms(phi)
# ---------------- B: branch switch
pcache = ct.PrecondCache(factory, rebuild_its=40, log=P)
x3 = None
for amp in (0.02, 0.05, 0.1, 0.01):
    for sgn in (1, -1):
        t0 = time.time()
        pcache.Minv = None
        xs, ok = ct.newton_fixed(G, J, x + sgn*amp*phi, eps, tol=1e-10, maxit=30, log=P, pcache=pcache, save=os.path.join(out, "iterate.npy"))
        E, E3 = diag(xs)
        P(f"try amp={sgn*amp:+.2f}: ok={ok} E'={E:.5e} E3d={E3:.4e} ({time.time()-t0:.0f}s)")
        if ok and E3 > 1e-8: x3 = xs; break
    if x3 is not None: break
if x3 is None:
    P("branch switch failed"); sys.exit(1)
np.save(os.path.join(out, f"x3d_eps{eps:.5f}.npy"), x3)
# ---------------- C: arclength in eps -> 0
hit = {}
def cb(p, xx, t):
    E, E3 = diag(xx); ts, tz, tx = tails(xx)
    P(f"3D eps={p:+.6f} E'={E:.6e} E3d={E3:.5e} dp/ds={t[1]:+.2e}  tail s={ts[-1]:.1e} z={tz[-1]:.1e} x={tx[-1]:.1e}")
    np.save(os.path.join(out, "x3d_last.npy"), xx)
def stop(p, xx):
    if p < 0: hit["cross"] = True; return True
    if diag(xx)[1] < 1e-9: hit["collapsed"] = True; return True
    return False
pcache = ct.PrecondCache(factory, rebuild_its=40, log=P)
branch = ct.continue_branch(G, J, Gp, x3, eps, -eps/6, 400, stop=stop, ds_max=0.05, log=P, callback=cb, pcache=pcache)
P("stop reason:", hit)
if not hit.get("cross"):
    sys.exit(2)
(p1, x1), (p2, x2b) = branch[-2], branch[-1]
w = p1/(p1 - p2)
xe, ok = ct.newton_fixed(G, J, (1-w)*x1 + w*x2b, 0.0, tol=1e-12, maxit=30, log=P, pcache=pcache)
h = W.project(W.from_vec(xe))
E, E3 = diag(xe); ts, tz, tx = tails(xe)
rel = W.norm(W.rhs(h))/W.norm(h)
Dr = W.dissipation(h)/Re/(np.pi**2/4/Re)
P(f"EQUILIBRIUM eps=0: converged={ok} |R|/|u|={rel:.2e} E'={E:.8e} E3d={E3:.8e} D/Dlam={Dr:.8f}")
P("   s-spectrum: " + " ".join(f"{v:.1e}" for v in ts))
P("   z-spectrum: " + " ".join(f"{v:.1e}" for v in tz))
P("   x-spectrum: " + " ".join(f"{v:.1e}" for v in tx))
np.save(os.path.join(out, "EQ.npy"), xe)
json.dump(dict(converged=bool(ok), rel_res=rel, E=E, E3d=E3, D_rel=Dr, grid=[Nx, Ny, Nz], a=a, Re=Re),
          open(os.path.join(out, "summary.json"), "w"), indent=1)
P(f"=== end {time.ctime()}")
