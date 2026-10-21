"""DNS survey: does a finite perturbation of Waleffe flow stay turbulent?

Usage: python scripts/explore_dns.py alpha gamma Re amp T [Nx Ny Nz] [seed]
Prints the perturbation energy E' = |u - laminar|^2/2 and the 3D (x-dependent)
energy every 10 time units.
"""

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.waleffe import Waleffe  # noqa: E402

alpha, gamma, Re, amp, T = map(float, sys.argv[1:6])
Nx, Ny, Nz = (int(a) for a in sys.argv[6:9]) if len(sys.argv) > 8 else (16, 32, 16)
seed = int(sys.argv[9]) if len(sys.argv) > 9 else 1
W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, Nx, Ny, Nz, Re)
rng = np.random.default_rng(seed)
# smooth random perturbation: weight modes by exp(-|k|^2/8)
ph = W.spec(rng.standard_normal((3, Nx, Ny, Nz))) * np.exp(-W.K2 / 8.0)[None]
ph = W.project(ph)
ph *= amp / W.norm(ph)
uh = W.project(W.lamh + ph)
dt = 0.02
Nm = None
t0 = time.time()
mask3d = (W.KX != 0)
for k in range(int(T / 10) + 1):
    d = uh - W.lamh
    E = W.energy(d)
    E3 = 0.5 * W.norm(d * mask3d[None]) ** 2
    print(f"t={10*k:6.0f}  E'={E:.4e}  E3d={E3:.4e}", flush=True)
    if E < 1e-10:
        print("relaminarised")
        break
    uh, Nm = W.step(uh, dt, 500, Nm)
print(f"wall {time.time()-t0:.0f}s")
np.save(os.path.join(os.path.dirname(__file__), "..", "results", f"dns_a{alpha}_g{gamma}_Re{Re:.0f}_{Nx}x{Ny}x{Nz}_s{seed}.npy"), uh)
