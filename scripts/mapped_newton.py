"""Transport a uniform-grid Waleffe state onto a graded (mapped) grid and
re-solve with Newton-Krylov (unrestarted GMRES, convergence logged).
Reports invariants and the s-spectrum tail, to decide whether the state
persists under graded refinement.

Usage: python scripts/mapped_newton.py STATE.npy alpha gamma Re NX NY NZ  a  NXm NYm NZm  tag
"""

import json
import os
import sys
import time

import numpy as np
import scipy.fft as sf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct  # noqa: E402
from ecs import newton as nk  # noqa: E402
from ecs.mapped import WaleffeMapped, from_uniform  # noqa: E402
from ecs.waleffe import Waleffe  # noqa: E402

path = sys.argv[1]
alpha, gamma, Re = map(float, sys.argv[2:5])
NX, NY, NZ = map(int, sys.argv[5:8])
a = float(sys.argv[8])
Nxm, Nym, Nzm = map(int, sys.argv[9:12])
tag = sys.argv[12]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"mapped_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")


def P(*x):
    s = " ".join(str(t) for t in x)
    print(s, flush=True)
    logf.write(s + "\n")
    logf.flush()


Lx, Lz = 2 * np.pi / alpha, 2 * np.pi / gamma
Wu = Waleffe(Lx, Lz, NX, NY, NZ, Re)
uu = Wu.project(Wu.from_vec(np.load(path)))
Wm = WaleffeMapped(Lx, Lz, Nxm, Nym, Nzm, Re, a=a)
h0 = from_uniform(Wu, uu, Wm) if path.find("mapped_") < 0 else None


def invariants(W, h):
    d = h - W.lamh
    E = W.energy(d)
    mask3d = W.KX != 0
    E3 = 0.5 * W.norm(d * mask3d[None]) ** 2
    D = W.dissipation(h) / W.Re / (np.pi**2 / 4 / W.Re)
    return E, E3, D


def s_tail(W, h):
    C = np.abs(sf.fft(h, axis=2))
    ms = np.rint(np.abs(sf.fftfreq(W.Ny) * W.Ny)).astype(int)
    n = W.Nx * W.Ny * W.Nz
    return [C[:, :, ms == m, :].max() / n for m in range(W.Ny // 2 + 1)]


E, E3, D = invariants(Wu, uu)
P(f"=== mapped re-solve {path}  uniform {NX}x{NY}x{NZ} -> mapped {Nxm}x{Nym}x{Nzm} a={a}  Re={Re}  {time.ctime()}")
P(f"uniform state:   E'={E:.8e}  E3d={E3:.8e}  D/Dlam={D:.8f}")
x0 = Wm.to_vec(h0)
P(f"transported:     |G|={ct.rms(nk.G_of(Wm, x0)):.3e}")


def G(x, p):
    return nk.G_of(Wm, x)


def J(x, p, v):
    return nk.dG_of(Wm, x, v)


t0 = time.time()
x, ok = ct.newton_fixed(G, J, x0, 0.0, tol=1e-11, maxit=30, log=P, save=os.path.join(out, "iterate.npy"))
h = Wm.project(Wm.from_vec(x))
E, E3, D = invariants(Wm, h)
rel = Wm.norm(Wm.rhs(h)) / Wm.norm(h)
P(f"mapped solution: converged={ok} ({time.time() - t0:.0f}s)  |R|/|u|={rel:.2e}  E'={E:.8e}  E3d={E3:.8e}  D/Dlam={D:.8f}")
P("   s-spectrum max|coef| vs |m|: " + " ".join(f"{v:.1e}" for v in s_tail(Wm, h)))
np.save(os.path.join(out, "EQ_mapped.npy"), x)
json.dump(dict(converged=bool(ok), rel_res=rel, E=E, E3d=E3, D_rel=D, a=a, grid=[Nxm, Nym, Nzm]),
          open(os.path.join(out, "summary.json"), "w"), indent=1)
P(f"=== end {time.ctime()}")
