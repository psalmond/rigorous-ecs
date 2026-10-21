"""Waleffe self-sustaining-process homotopy to a 3D equilibrium of Waleffe flow.

1. Add a body force eps * F_r driving streamwise rolls
       psi = cos(pi y/2) sin(gamma z),  (v, w) = (psi_z, -psi_y),
   scaled so that the rolls alone are an exact Stokes steady state (eps = roll
   amplitude in the linear limit).  The rolls lift streaks.
2. Continue the x-independent (2D) state in eps from 0 and monitor the
   leading eigenvalue; locate the 3D (wavy-streak) instability eps_c.
3. Branch-switch onto the bifurcating 3D branch.
4. Pseudo-arclength continuation of the 3D branch in eps back to eps = 0.
   Any state reached at eps = 0 is an equilibrium of Waleffe flow.

Usage: python scripts/homotopy_ssp.py alpha gamma Re Nx Ny Nz eps_max deps tag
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
eps_max, deps = map(float, sys.argv[7:9])
tag = sys.argv[9]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"homotopy_{tag}")
os.makedirs(out, exist_ok=True)

W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, Nx, Ny, Nz, Re)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0 * X, gamma * np.cos(np.pi * Yg / 2) * np.cos(gamma * Z), (np.pi / 2) * np.sin(np.pi * Yg / 2) * np.sin(gamma * Z)])
Frh = W.project(W.spec(roll)) * (gamma**2 + np.pi**2 / 4) / Re
Linv = -Re * W.K2inv
fP = W.project(W.fh)
mask3d = (W.KX != 0)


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


def lead_eigs(x, k=4):
    # time-stepper Arnoldi restricted to |kx| = alpha (exact decoupling for the x-independent 2D state)
    return [l for l, r in nk.eigs_timestepper(W, x, k=k, T=4.0, dt=0.02, kx_abs=alpha)]


log = open(os.path.join(out, "log.txt"), "a")


def P(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    log.write(s + "\n")
    log.flush()


P(f"=== homotopy alpha={alpha} gamma={gamma} Re={Re} grid {Nx}x{Ny}x{Nz}  start {time.ctime()}")
# ---- stage 2: 2D continuation in eps with eigenvalue monitoring
x = W.to_vec(W.lamh)
eps = 0.0
prev_lam = None
eps_c = None
while eps < eps_max:
    eps_new = eps + deps
    x_new, ok = ct.newton_fixed(G, J, x, eps_new, tol=1e-10, log=lambda s: None)
    if not ok:
        P(f"2D newton failed at eps={eps_new}")
        break
    x, eps = x_new, eps_new
    lams = lead_eigs(x)
    E, E3 = diag(x)
    P(f"2D eps={eps:.5f}  E'={E:.4e}  " + "  ".join(f"{l.real:+.5f}{l.imag:+.4f}i" for l in lams))
    np.save(os.path.join(out, f"x2d_eps{eps:.5f}.npy"), x)
    # look for a REAL eigenvalue crossing zero (steady bifurcation -> equilibria)
    real_pos = [l for l in lams if abs(l.imag) < 1e-6 and l.real > 0]
    if real_pos:
        eps_c = eps
        break
if eps_c is None:
    P("no 3D instability up to eps_max; stop")
    sys.exit(0)

# ---- stage 3: branch switch (just above eps_c) using the leading REAL eigenvector
evs = nk.eigs_timestepper(W, x, k=4, T=4.0, dt=0.02, kx_abs=alpha, return_vecs=True)
lam, res, vec = [e for e in evs if abs(e[0].imag) < 1e-6 and e[0].real > 0][0]
phi = W.to_vec(W.project(W.from_vec(vec.real)))
phi /= ct.rms(phi)
P(f"branch switch at eps={eps:.5f}: eigenvalue {lam} (residual {res:.1e})")
x3 = None
for amp in (0.05, 0.1, 0.2, 0.02):
    for sgn in (1, -1):
        xs, ok = ct.newton_fixed(G, J, x + sgn * amp * phi, eps, tol=1e-10, maxit=40, log=lambda s: None)
        E, E3 = diag(xs)
        P(f"  try amp={sgn*amp:+.2f}: ok={ok}  E3d={E3:.3e}")
        if ok and E3 > 1e-8:
            x3 = xs
            break
    if x3 is not None:
        break
if x3 is None:
    P("branch switch failed")
    sys.exit(0)
np.save(os.path.join(out, f"x3d_eps{eps:.4f}.npy"), x3)

# ---- stage 4: arclength in eps toward 0
hit = {}


def cb(p, xx, t):
    E, E3 = diag(xx)
    P(f"3D  eps={p:+.5f}  E'={E:.4e}  E3d={E3:.3e}  dp/ds={t[1]:+.2e}")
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


branch = ct.continue_branch(G, J, Gp, x3, eps, -deps, 400, stop=stop, ds_max=4 * deps, log=P, callback=cb)
P("stop reason:", hit)
if hit.get("cross"):
    # bracket eps=0 between the last two points; Newton at eps=0 from linear interpolation
    (p1, x1), (p2, x2) = branch[-2], branch[-1]
    w = p1 / (p1 - p2)
    xg = (1 - w) * x1 + w * x2
    xe, ok = ct.newton_fixed(G, J, xg, 0.0, tol=1e-12, maxit=30, log=P)
    E, E3 = diag(xe)
    P(f"EQUILIBRIUM at eps=0: converged={ok}  E'={E:.6e}  E3d={E3:.6e}  rel residual={nk.true_residual(W, xe)[0]:.2e}")
    np.save(os.path.join(out, "EQ_eps0.npy"), xe)
P(f"=== end {time.ctime()}")
