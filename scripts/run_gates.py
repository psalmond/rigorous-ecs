"""Solver gates G1-G6 for the Waleffe-flow spectral solver.

Each gate prints PASS/FAIL against the criterion registered in
docs/GATES_IX1.md.  Run:  python scripts/run_gates.py  (log -> logs/gates_IX1.log)
"""

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.waleffe import SYMS, Waleffe  # noqa: E402

rng = np.random.default_rng(12345)
results = []


def report(name, value, crit, ok):
    line = f"{name:4s} {'PASS' if ok else 'FAIL'}  value={value:.3e}  criterion: {crit}"
    print(line, flush=True)
    results.append((name, ok, value))


def random_field(W, amp=1.0):
    u = rng.standard_normal((3, W.Nx, W.Ny, W.Nz))
    return amp * W.spec(u)


t0 = time.time()

# ---------------------------------------------------------------- G1 laminar is steady
W = Waleffe(Lx=2 * np.pi / 1.0, Lz=np.pi, Nx=16, Ny=32, Nz=16, Re=200.0)
r = W.rhs(W.project(W.lamh))
g1 = W.norm(r) / W.norm(W.lamh)
report("G1", g1, "||rhs(laminar)||/||laminar|| <= 1e-13", g1 <= 1e-13)

# ---------------------------------------------------------------- G2 2D Taylor-Green exact decay, order 2 in dt
Wt = Waleffe(Lx=2 * np.pi, Lz=2 * np.pi, Nx=16, Ny=16, Nz=16, Re=10.0, syms=("wall",))
Wt.fh[:] = 0.0  # unforced
X, Yg, Z = np.meshgrid(Wt.x, Wt.y, Wt.z, indexing="ij")
A0 = 1.0
tg = np.stack([A0 * np.sin(X) * np.cos(Z), 0 * X, -A0 * np.cos(X) * np.sin(Z)])
T = 1.0
errs = []
for nsteps in (50, 100, 200):
    dt = T / nsteps
    uh, _ = Wt.step(Wt.spec(tg), dt, nsteps)
    exact = tg * np.exp(-2.0 * T / Wt.Re)
    errs.append(np.max(np.abs(Wt.phys(uh) - exact)))
order = np.log2(errs[0] / errs[1]), np.log2(errs[1] / errs[2])
report("G2a", errs[-1], "max err vs exact TG decay at dt=T/200 <= 1e-6", errs[-1] <= 1e-6)
report("G2b", min(order), "observed dt-order >= 1.8 (CN on linear part; nonlinear term is a pure gradient)", min(order) >= 1.8 or errs[-1] < 1e-12)

# ---------------------------------------------------------------- G3 projection: idempotent, div-free, symmetric
uh = random_field(W)
p1 = W.project(uh)
p2 = W.project(p1)
idem = W.norm(p2 - p1) / W.norm(p1)
div = np.max(np.abs(np.einsum("i...,i...->...", W.K, p1)))
symdev = max(W.norm(W.apply_sym(p1, s) - p1) for s in W.syms) / W.norm(p1)
g3 = max(idem, div / np.max(np.abs(p1)), symdev)
report("G3", g3, "idempotence, |k.u|, symmetry deviation all <= 1e-13", g3 <= 1e-13)

# commuting generators (needed for sequential-average projection)
comm = 0.0
names = list(SYMS)
for i in range(3):
    for j in range(i + 1, 3):
        a = W.apply_sym(W.apply_sym(uh, names[i]), names[j])
        b = W.apply_sym(W.apply_sym(uh, names[j]), names[i])
        comm = max(comm, W.norm(a - b) / W.norm(uh))
report("G3c", comm, "symmetry generators commute: <= 1e-13", comm <= 1e-13)

# ---------------------------------------------------------------- G6 equivariance: each symmetry is a symmetry of NS
Wn = Waleffe(Lx=2 * np.pi / 1.0, Lz=np.pi, Nx=16, Ny=32, Nz=16, Re=200.0, syms=())
uh = Wn.project(random_field(Wn, 0.3) + Wn.lamh)  # dealiased, div-free, NOT symmetric
worst = 0.0
for s in SYMS:
    lhs = Wn.rhs(Wn.apply_sym(uh, s))
    rhs_ = Wn.apply_sym(Wn.rhs(uh), s)
    worst = max(worst, Wn.norm(lhs - rhs_) / Wn.norm(rhs_))
report("G6", worst, "rhs(S u) = S rhs(u) for wall, s1, s2: rel <= 1e-12", worst <= 1e-12)

# ---------------------------------------------------------------- G5 Jacobian (analytic dnonlin) vs central FD
uh = W.project(W.lamh + random_field(W, 0.1))
vh = W.project(random_field(W, 0.1))
J = W.dnonlin(uh, vh)
errs5 = []
for eps in (1e-2, 1e-3):
    fd = (W.nonlin(uh + eps * vh) - W.nonlin(uh - eps * vh)) / (2 * eps)
    errs5.append(W.norm(fd - J) / W.norm(J))
report("G5", errs5[-1], "central-FD Jacobian agreement <= 1e-9 (quadratic N: FD exact up to roundoff)", errs5[-1] <= 1e-9)

# ---------------------------------------------------------------- G4 energy budget along a DNS trajectory
W4 = Waleffe(Lx=2 * np.pi / 1.0, Lz=np.pi, Nx=16, Ny=32, Nz=16, Re=150.0)
uh = W4.project(W4.lamh + random_field(W4, 0.05))
dt = 0.01
uh, Nm = W4.step(uh, dt, 50)
E0 = W4.energy(uh)
P_in, D = [], []
nst = 200
for k in range(nst):
    P_in.append(W4.input_power(uh))
    D.append(W4.dissipation(uh) / W4.Re)
    # run-1 bug (kept in logs/gates_IX1_run1.log): Nm was not passed back, so every
    # single-step call restarted the AB2 part with forward Euler -> first order.
    uh, Nm = W4.step(uh, dt, 1, Nm)
P_in.append(W4.input_power(uh))
D.append(W4.dissipation(uh) / W4.Re)
E1 = W4.energy(uh)
# trapezoid in time
dE_pred = dt * (np.sum(P_in) - 0.5 * (P_in[0] + P_in[-1]) - (np.sum(D) - 0.5 * (D[0] + D[-1])))
g4 = abs((E1 - E0) - dE_pred) / max(abs(dE_pred), 1e-300)
scale = abs(dt * np.mean(D) * nst)
g4b = abs((E1 - E0) - dE_pred) / scale
report("G4", g4b, "energy budget dE = int(P_in - D) dt, mismatch / int(D)dt <= 1e-4", g4b <= 1e-4)

print(f"elapsed {time.time() - t0:.1f}s")
print("ALL PASS" if all(ok for _, ok, _ in results) else "SOME FAIL")
