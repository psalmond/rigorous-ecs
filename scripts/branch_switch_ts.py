"""Branch switch from a forced 2D streaky state onto the 3D branch, using the
time-stepper Newton.  Then continue the 3D branch in the roll-forcing
amplitude eps down to 0 (natural continuation with secant predictor and
adaptive steps), giving an equilibrium of unforced Waleffe flow.

Usage: python scripts/branch_switch_ts.py alpha gamma Re Nx Ny Nz eps STATE2D.npy tag
"""

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import newton as nk  # noqa: E402
from ecs.tsnewton import TSMap, newton_ts, rms  # noqa: E402
from ecs.waleffe import Waleffe  # noqa: E402

alpha, gamma, Re = map(float, sys.argv[1:4])
Nx, Ny, Nz = map(int, sys.argv[4:7])
eps0 = float(sys.argv[7])
state2d = sys.argv[8]
tag = sys.argv[9]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"ts_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")


def P(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    logf.write(s + "\n")
    logf.flush()


W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, Nx, Ny, Nz, Re)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0 * X, gamma * np.cos(np.pi * Yg / 2) * np.cos(gamma * Z), (np.pi / 2) * np.sin(np.pi * Yg / 2) * np.sin(gamma * Z)])
Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2 / 4) / Re
mask3d = W.KX != 0


def set_eps(e):
    W.gh = e * Frh


def diag(x):
    d = W.project(W.from_vec(x)) - W.lamh
    return W.energy(d), 0.5 * W.norm(d * mask3d[None]) ** 2


T_MAP = float(os.environ.get("TS_T", "15"))
M = TSMap(W, T=T_MAP, dt=0.025)
P(f"=== ts branch switch T={T_MAP} alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz} eps={eps0}  {time.ctime()}")
set_eps(eps0)
x2 = np.load(state2d)
P(f"sanity: |G(x2d)|/|x| = {rms(M.G(x2)) / rms(x2):.2e}  (2D state must be a fixed point)")

evs = nk.eigs_timestepper(W, x2, k=4, T=4.0, dt=0.02, kx_abs=alpha, return_vecs=True)
real_pos = [e for e in evs if abs(e[0].imag) < 1e-6 and e[0].real > 0]
lam, res, vec = real_pos[0]
P(f"real unstable eigenvalue {lam.real:+.5f} (residual {res:.1e})")
phi = W.to_vec(W.project(W.from_vec(vec.real)))
phi /= rms(phi)

x3 = None
for amp in (0.02, 0.05, 0.1, 0.2):
    for sgn in (1, -1):
        P(f"try amp={sgn * amp:+.2f}")
        xs, ok = newton_ts(M, x2 + sgn * amp * phi, tol=1e-10, maxit=40, log=P, save=os.path.join(out, "iterate.npy"))
        E, E3 = diag(xs)
        P(f"  -> ok={ok}  E'={E:.4e}  E3d={E3:.3e}")
        if ok and E3 > 1e-8:
            x3 = xs
            break
    if x3 is not None:
        break
if x3 is None:
    P("branch switch failed")
    sys.exit(1)
np.save(os.path.join(out, f"x3d_eps{eps0:.5f}.npy"), x3)

# ---- natural continuation in eps -> 0 with secant predictor
eps, x, x_prev, eps_prev = eps0, x3, None, None
de = -eps0 / 8
while eps > 0:
    e_new = max(eps + de, 0.0)
    if x_prev is not None:
        xg = x + (x - x_prev) * (e_new - eps) / (eps - eps_prev)
    else:
        xg = x
    set_eps(e_new)
    xn, ok = newton_ts(M, xg, tol=1e-10, maxit=25, log=lambda s: None)
    E, E3 = diag(xn)
    if not ok or E3 < 1e-8:
        P(f"  eps={e_new:.6f}: failed (ok={ok}, E3d={E3:.2e}); halving step")
        de /= 2
        if abs(de) < 1e-7:
            P("step too small; the 3D branch probably folds before eps=0 (needs arclength)")
            np.save(os.path.join(out, "x3d_last.npy"), x)
            json.dump(dict(eps=eps), open(os.path.join(out, "last.json"), "w"))
            sys.exit(2)
        continue
    x_prev, eps_prev, x, eps = x, eps, xn, e_new
    P(f"3D eps={eps:.6f}  E'={E:.5e}  E3d={E3:.4e}")
    np.save(os.path.join(out, f"x3d_eps{eps:.6f}.npy"), x)
    de = max(de * 1.3, -eps0 / 3)

set_eps(0.0)
x, ok = newton_ts(M, x, tol=1e-12, maxit=30, log=P)
E, E3 = diag(x)
rel, _ = nk.true_residual(W, x)
P(f"EQUILIBRIUM eps=0: converged={ok}  E'={E:.6e}  E3d={E3:.6e}  |R|/|u|={rel:.2e}")
np.save(os.path.join(out, "EQ.npy"), x)
P(f"=== end {time.ctime()}")
