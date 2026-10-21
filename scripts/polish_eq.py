"""Newton-polish a state at fixed forcing eps on the graded grid and print equilibrium diagnostics.

Usage: python scripts/polish_eq.py alpha gamma Re a Nx Ny Nz X.npy eps OUT.npy
"""
import json, os, sys, time
import numpy as np
import scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner

alpha, gamma, Re, amap = map(float, sys.argv[1:5])
Nx, Ny, Nz = map(int, sys.argv[5:8])
X0, eps, OUT = sys.argv[8], float(sys.argv[9]), sys.argv[10]
def P(*x): print(" ".join(str(t) for t in x), flush=True)

W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, Nx, Ny, Nz, Re, a=amap)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0*X, gamma*np.cos(np.pi*Yg/2)*np.cos(gamma*Z), (np.pi/2)*np.sin(np.pi*Yg/2)*np.sin(gamma*Z)])
Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2/4) / Re
fP = W.project(W.fh)
def G(x, q):
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + q*Frh)).ravel()

P(f"=== polish eps={eps} grid {Nx}x{Ny}x{Nz} a={amap} from {X0}  {time.ctime()}")
pc = ct.PrecondCache(lambda x, q: StreakPreconditioner(W, W.project(W.from_vec(x)), log=P), rebuild_its=200, log=P)
x, ok = ct.newton_fixed(G, lambda x, q, v: nk.dG_of(W, x, v), np.load(X0), eps, tol=1e-12, maxit=15, log=P,
                        save=OUT, pcache=pc, forcing=1e-4, stall=1e-9)
np.save(OUT, x)
h = W.project(W.from_vec(x)); d = h - W.lamh
mask3d = W.KX != 0
E, E3 = W.energy(d), 0.5*W.norm(d*mask3d[None])**2
rel = W.norm(W.rhs(h))/W.norm(h)
Dv = W.dissipation(h)/Re; Ip = W.input_power(h); Dlam = np.pi**2/4/Re
symdef = W.norm(h - W.project_sym(h))/W.norm(h)
n_all = Nx*Ny*Nz
Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n_all; ms = np.rint(np.abs(sf.fftfreq(Ny)*Ny)).astype(int)
az = np.abs(h).max(axis=(0, 1, 2))/n_all; mz = np.rint(np.abs(sf.fftfreq(Nz)*Nz)).astype(int)
ax = np.abs(h).max(axis=(0, 2, 3))/n_all; mx = np.rint(np.abs(sf.fftfreq(Nx)*Nx)).astype(int)
P(f"EQUILIBRIUM eps={eps}: converged={ok} |G|={ct.rms(G(x, eps)):.2e} |R|/|u|={rel:.2e}")
P(f"   E'={E:.10e}  E3d={E3:.10e}  D/Dlam={Dv/Dlam:.10f}  I/Dlam={Ip/Dlam:.10f}  (I-D)/D={(Ip-Dv)/Dv:+.2e}  sym defect={symdef:.1e}")
P("   s-spectrum: " + " ".join(f"{Cs[ms == m].max():.1e}" for m in range(Ny//2)))
P("   z-spectrum: " + " ".join(f"{az[mz == m].max():.1e}" for m in range(int(Nz/3)+1)))
P("   x-spectrum: " + " ".join(f"{ax[mx == m].max():.1e}" for m in range(int(Nx/3)+1)))
json.dump(dict(eps=eps, grid=[Nx, Ny, Nz], a=amap, converged=bool(ok), G=float(ct.rms(G(x, eps))), rel_rhs=float(rel),
               E=float(E), E3d=float(E3), D_over_Dlam=float(Dv/Dlam), I_over_Dlam=float(Ip/Dlam),
               s_spec=[float(Cs[ms == m].max()) for m in range(Ny//2)]),
          open(OUT.replace(".npy", ".json"), "w"), indent=1)
P(f"=== end {time.ctime()}")
