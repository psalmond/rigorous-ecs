"""Pseudo-arclength continuation of a Waleffe-flow equilibrium in Re.

At every point it logs E', E3d, D/D_lam and the y- and z-spectral tails
(max |coef| in the last two retained mode shells), so resolution adequacy is
visible along the branch.  Saves every point.

Usage: python scripts/continue_Re.py STATE.npy alpha gamma Re0 Nx Ny Nz dRe nsteps tag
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

path = sys.argv[1]
alpha, gamma, Re0 = map(float, sys.argv[2:5])
Nx, Ny, Nz = map(int, sys.argv[5:8])
dRe = float(sys.argv[8])
nsteps = int(sys.argv[9])
tag = sys.argv[10]
out = os.path.join(os.path.dirname(__file__), "..", "results", f"cont_{tag}")
os.makedirs(out, exist_ok=True)
logf = open(os.path.join(out, "log.txt"), "a")


def P(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    logf.write(s + "\n")
    logf.flush()


W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, Nx, Ny, Nz, Re0)
mask3d = W.KX != 0
my = np.abs(np.fft.fftfreq(Ny) * Ny)[None, :, None] * np.ones_like(W.KX)
mz = np.abs(np.fft.fftfreq(Nz) * Nz)[None, None, :] * np.ones_like(W.KX)
my_max = int(np.max(my[W.mask]))
mz_max = int(np.max(mz[W.mask]))
n_all = Nx * Ny * Nz


# continuation parameter q = Re / SCALE keeps the state and parameter on comparable scales
SCALE = 100.0


def G(x, q):
    W.set_Re(q * SCALE)
    return nk.G_of(W, x)


def J(x, q, v):
    W.set_Re(q * SCALE)
    return nk.dG_of(W, x, v)


def Gp(x, q):
    W.set_Re(q * SCALE)
    return SCALE * nk.dG_dRe(W, x)


def diag(Re, x):
    W.set_Re(Re)
    uh = W.project(W.from_vec(x))
    d = uh - W.lamh
    a = np.abs(uh).max(axis=0) / n_all
    ty = a[(my >= my_max - 1) & W.mask].max()
    tz = a[(mz >= mz_max - 1) & W.mask].max()
    return dict(Re=Re, E=W.energy(d), E3d=0.5 * W.norm(d * mask3d[None]) ** 2,
                D_rel=W.dissipation(uh) / Re / (np.pi**2 / 4 / Re), tail_y=ty, tail_z=tz)


x0 = np.load(path)
P(f"=== Re continuation from {path}: alpha={alpha} gamma={gamma} Re0={Re0} grid {Nx}x{Ny}x{Nz} dRe={dRe}  {time.ctime()}")
d0 = diag(Re0, x0)
P(json.dumps(d0, default=float))
pts = [d0]


def cb(q, xx, t):
    p = q * SCALE
    d = diag(p, xx)
    d["dRe_ds"] = float(t[1])
    pts.append(d)
    P(f"Re={p:9.3f}  E'={d['E']:.5e}  E3d={d['E3d']:.4e}  D/Dlam={d['D_rel']:.5f}  tail_y={d['tail_y']:.1e}  tail_z={d['tail_z']:.1e}  dRe/ds={t[1]:+.3e}")
    np.save(os.path.join(out, f"x_Re{p:09.3f}.npy"), xx)
    json.dump(pts, open(os.path.join(out, "branch.json"), "w"), indent=1, default=float)


def stop(q, xx):
    return q * SCALE < 50 or diag(q * SCALE, xx)["E3d"] < 1e-9


# arclength parameter: Re is O(100) while |x| is O(1); scale ds accordingly
ct.continue_branch(G, J, Gp, x0, Re0 / SCALE, dRe / SCALE, nsteps, stop=stop, ds_max=4 * abs(dRe) / SCALE, log=P, callback=cb)
P(f"=== end {time.ctime()}")
