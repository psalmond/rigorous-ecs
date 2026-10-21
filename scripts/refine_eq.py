"""Refinement check of an equilibrium of (forced) Waleffe flow on the graded grid.

Interpolate the state from grid A to grid B (exact spectral interpolation), re-converge with Newton on
grid B at the same eps, and compare invariants.  A state is accepted as resolved only if the invariants
agree to the registered tolerance and the spectra of the refined state decay.

Usage: python scripts/refine_eq.py alpha gamma Re a  NxA NyA NzA  NxB NyB NzB  X.npy eps  tag
"""
import json, os, sys, time
import numpy as np
import scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct
from ecs import newton as nk
from ecs.mapped import WaleffeMapped, refine_mapped
from ecs.precond import StreakPreconditioner

alpha, gamma, Re, amap = map(float, sys.argv[1:5])
NA = tuple(map(int, sys.argv[5:8])); NB = tuple(map(int, sys.argv[8:11]))
X0, eps, tag = sys.argv[11], float(sys.argv[12]), sys.argv[13]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"refine_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")
def P(*x):
    s = " ".join(str(t) for t in x); print(s, flush=True); logf.write(s + "\n"); logf.flush()

def setup(N):
    W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, *N, Re, a=amap)
    X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
    roll = np.stack([0*X, gamma*np.cos(np.pi*Yg/2)*np.cos(gamma*Z), (np.pi/2)*np.sin(np.pi*Yg/2)*np.sin(gamma*Z)])
    Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2/4) / Re
    fP = W.project(W.fh)
    def G(x, q):
        h = W.project(W.from_vec(x))
        return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + q*Frh)).ravel()
    return W, G

def invariants(W, x):
    h = W.project(W.from_vec(x)); d = h - W.lamh
    mask3d = W.KX != 0
    n_all = W.Nx*W.Ny*W.Nz
    Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n_all; ms = np.rint(np.abs(sf.fftfreq(W.Ny)*W.Ny)).astype(int)
    az = np.abs(h).max(axis=(0, 1, 2))/n_all; mz = np.rint(np.abs(sf.fftfreq(W.Nz)*W.Nz)).astype(int)
    ax = np.abs(h).max(axis=(0, 2, 3))/n_all; mx = np.rint(np.abs(sf.fftfreq(W.Nx)*W.Nx)).astype(int)
    return dict(E=W.energy(d), E3d=0.5*W.norm(d*mask3d[None])**2,
                D=W.dissipation(h)/Re/(np.pi**2/4/Re), I=W.input_power(h),
                s_spec=[float(Cs[ms == m].max()) for m in range(W.Ny//2)],
                z_spec=[float(az[mz == m].max()) for m in range(int(W.Nz/3)+1)],
                x_spec=[float(ax[mx == m].max()) for m in range(int(W.Nx/3)+1)])

P(f"=== refine {NA} -> {NB}  alpha={alpha} gamma={gamma} Re={Re} a={amap} eps={eps}  {time.ctime()}")
WA, GA = setup(NA)
xA = np.load(X0)
rA = ct.rms(GA(xA, eps))
iA = invariants(WA, xA)
P(f"grid A: |G|={rA:.2e}  E'={iA['E']:.10e} E3d={iA['E3d']:.10e} D/Dlam={iA['D']:.10f}")
WB, GB = setup(NB)
xB0 = WB.to_vec(refine_mapped(WA, WA.project(WA.from_vec(xA)), WB))
P(f"interpolated to B: |G_B|={ct.rms(GB(xB0, eps)):.2e}")
del WA
SINGLE = os.environ.get("PRECOND_SINGLE") == "1"
pc = ct.PrecondCache(lambda x, q: StreakPreconditioner(WB, WB.project(WB.from_vec(x)), log=P, single=SINGLE), rebuild_its=40, log=P)
xB, ok = ct.newton_fixed(GB, lambda x, q, v: nk.dG_of(WB, x, v), xB0, eps, tol=1e-12, maxit=20, log=P, pcache=pc,
                         forcing=1e-4, stall=1e-9, save=os.path.join(out, "xB.npy"))
iB = invariants(WB, xB)
P(f"grid B: converged={ok}  E'={iB['E']:.10e} E3d={iB['E3d']:.10e} D/Dlam={iB['D']:.10f}")
for k in ("E", "E3d", "D"):
    P(f"   rel change {k}: {abs(iB[k]-iA[k])/abs(iA[k]):.2e}")
P(f"   |x_B - interp(x_A)| / |x_B| = {np.linalg.norm(xB - xB0)/np.linalg.norm(xB):.2e}")
for k in ("s_spec", "z_spec", "x_spec"):
    P(f"   B {k}: " + " ".join(f"{v:.1e}" for v in iB[k]))
np.save(os.path.join(out, "xB.npy"), xB)
json.dump(dict(A=NA, B=NB, eps=eps, inv_A={k: iA[k] for k in ("E", "E3d", "D", "I")},
               inv_B={k: iB[k] for k in ("E", "E3d", "D", "I")}, converged=bool(ok)),
          open(os.path.join(out, "summary.json"), "w"), indent=1)
P(f"=== end {time.ctime()}")
