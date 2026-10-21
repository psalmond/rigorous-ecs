"""Branch switch from a forced 2D streaky state onto the 3D branch with the
Stokes-preconditioned Newton (unrestarted GMRES), then pseudo-arclength
continuation of the 3D branch in the roll-forcing amplitude eps down to 0.

Usage: python scripts/branch_switch_stokes.py alpha gamma Re Nx Ny Nz eps STATE2D.npy tag
"""

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct  # noqa: E402
from ecs import newton as nk  # noqa: E402
from ecs.waleffe import Waleffe  # noqa: E402

alpha, gamma, Re = map(float, sys.argv[1:4])
Nx, Ny, Nz = map(int, sys.argv[4:7])
eps0 = float(sys.argv[7])
state2d = sys.argv[8]
tag = sys.argv[9]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"bs_{tag}")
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
Linv = -Re * W.K2inv
fP = W.project(W.fh)
mask3d = W.KX != 0


def G(x, eps):
    uh = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + Linv[None] * (W.nonlin(uh) + fP + eps * Frh)).ravel()


def J(x, eps, v):
    return nk.dG_of(W, x, v)


def Gp(x, eps):
    return W.phys(Linv[None] * Frh).ravel()


def diag(x):
    d = W.project(W.from_vec(x)) - W.lamh
    return W.energy(d), 0.5 * W.norm(d * mask3d[None]) ** 2


P(f"=== stokes branch switch alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz} eps={eps0}  {time.ctime()}")
x2 = np.load(state2d)
P(f"sanity |G(x2d)| = {ct.rms(G(x2, eps0)):.2e}")
evs = nk.eigs_timestepper(W, x2, k=4, T=4.0, dt=0.02, kx_abs=alpha, return_vecs=True)
lam, res, vec = [e for e in evs if abs(e[0].imag) < 1e-6 and e[0].real > 0][0]
P(f"real unstable eigenvalue {lam.real:+.5f} (residual {res:.1e})")
phi = W.to_vec(W.project(W.from_vec(vec.real)))
phi /= ct.rms(phi)

x3 = None
for amp in (0.02, 0.05, 0.1, 0.2, 0.01):
    for sgn in (1, -1):
        t0 = time.time()
        xs, ok = ct.newton_fixed(G, J, x2 + sgn * amp * phi, eps0, tol=1e-10, maxit=40, log=P,
                                 save=os.path.join(out, "iterate.npy"))
        E, E3 = diag(xs)
        P(f"try amp={sgn * amp:+.2f}: ok={ok}  E'={E:.4e}  E3d={E3:.3e}  ({time.time() - t0:.0f}s)")
        if ok and E3 > 1e-8:
            x3 = xs
            break
    if x3 is not None:
        break
if x3 is None:
    P("branch switch failed")
    sys.exit(1)
np.save(os.path.join(out, f"x3d_eps{eps0:.5f}.npy"), x3)

hit = {}


def cb(p, xx, t):
    E, E3 = diag(xx)
    P(f"3D  eps={p:+.6f}  E'={E:.5e}  E3d={E3:.4e}  dp/ds={t[1]:+.2e}")
    np.save(os.path.join(out, "x3d_last.npy"), xx)
    json.dump(dict(eps=p, E=E, E3=E3), open(os.path.join(out, "last.json"), "w"))


def stop(p, xx):
    E, E3 = diag(xx)
    if p < 0:
        hit["cross"] = True
        return True
    if E3 < 1e-9:
        hit["collapsed"] = True
        return True
    return False


branch = ct.continue_branch(G, J, Gp, x3, eps0, -eps0 / 6, 300, stop=stop, ds_max=0.05, log=P, callback=cb)
P("stop reason:", hit)
if hit.get("cross"):
    (p1, x1), (p2, x2b) = branch[-2], branch[-1]
    w = p1 / (p1 - p2)
    xg = (1 - w) * x1 + w * x2b
    xe, ok = ct.newton_fixed(G, J, xg, 0.0, tol=1e-12, maxit=30, log=P)
    E, E3 = diag(xe)
    rel, _ = nk.true_residual(W, xe)
    P(f"EQUILIBRIUM eps=0: converged={ok}  E'={E:.6e}  E3d={E3:.6e}  |R|/|u|={rel:.2e}")
    np.save(os.path.join(out, "EQ.npy"), xe)
P(f"=== end {time.ctime()}")
