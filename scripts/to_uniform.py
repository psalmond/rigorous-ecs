"""Move a graded-grid equilibrium onto a uniform (a = 0) proof grid and Newton-polish it there.
Usage: python scripts/to_uniform.py X.npy Re a_src NxA NyA NzA  NxB NyB NzB  OUT.npy"""
import sys, os, time; import numpy as np, scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct, newton as nk
from ecs.mapped import WaleffeMapped, remap
from ecs.precond import StreakPreconditioner
X, Re, a_src = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
NA = tuple(map(int, sys.argv[4:7])); NB = tuple(map(int, sys.argv[7:10])); OUT = sys.argv[10]
def P(*s): print(*s, flush=True)
WA = WaleffeMapped(4*np.pi, np.pi, *NA, Re, a=a_src)
WB = WaleffeMapped(4*np.pi, np.pi, *NB, Re, a=0.0)
xB = WB.to_vec(remap(WA, WA.project(WA.from_vec(np.load(X))), WB)); del WA
def G(x, q):
    h = WB.project(WB.from_vec(x)); return WB.phys(WB.from_vec(x) + WB.stokes_solve(WB.nonlin(h) + WB.project(WB.fh))).ravel()
P(f"=== to_uniform Re={Re} {NA} a={a_src} -> {NB} a=0;  interpolated |G| = {ct.rms(G(xB, 0)):.2e}")
pc = ct.PrecondCache(lambda x, q: StreakPreconditioner(WB, WB.project(WB.from_vec(x)), log=P, single=True), rebuild_its=150, log=P)
x, ok = ct.newton_fixed(G, lambda x, q, v: nk.dG_of(WB, x, v), xB, 0.0, tol=1e-13, maxit=15, log=P, pcache=pc,
                        forcing=1e-6, stall=1e-11, save=OUT, restart=int(os.environ.get("RESTART", "300")), maxiter=int(os.environ.get("MAXITER", "3")))
np.save(OUT, x)
h = WB.project(WB.from_vec(x)); n_all = np.prod(NB)
Cs = np.abs(sf.fft(h, axis=2)).max(axis=(0, 1, 3))/n_all; ms = np.rint(np.abs(sf.fftfreq(NB[1])*NB[1])).astype(int)
az = np.abs(h).max(axis=(0, 1, 2))/n_all; mz = np.rint(np.abs(sf.fftfreq(NB[2])*NB[2])).astype(int)
ax = np.abs(h).max(axis=(0, 2, 3))/n_all; mx = np.rint(np.abs(sf.fftfreq(NB[0])*NB[0])).astype(int)
P(f"converged={ok} |G|={ct.rms(G(x,0)):.2e}  |rhs|/|u|={WB.norm(WB.rhs(h))/WB.norm(h):.2e}")
P("   y-spectrum: " + " ".join(f"{Cs[ms == m].max():.1e}" for m in range(0, NB[1]//2, 2)))
P("   z-spectrum: " + " ".join(f"{az[mz == m].max():.1e}" for m in range(int(NB[2]/3)+1)))
P("   x-spectrum: " + " ".join(f"{ax[mx == m].max():.1e}" for m in range(int(NB[0]/3)+1)))
