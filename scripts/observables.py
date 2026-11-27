"""Rigorous observables of the proved steady state (paper v2; conditional on Theorem 1).

    python scripts/observables.py [target]            default targetA; needs the run's r* (argument 2, or run 2's result.json)

Everything is computed in Arb directly from the state file psi1.npy; cap/ball.py is not used.
With u = ubar + w, ||w||_H <= r*, per unit volume of the torus (|T| = 16 pi^2):
    D/D_lam = ||grad u||^2 / ||grad U_lam||^2,        ||grad u|| in ||grad ubar|| +- r*
    D/D_lam = (U_lam, u)/|T|  (energy balance of the exact solution),  |(U_lam, w)|/|T| <= 2 r*/(pi |T|^(1/2))
    E/E_lam = ||u||^2/|T|,                             ||u||_L2 in ||ubar||_L2 +- 2 r*   (smallest wavenumber of H: 1/2)
"""
import sys, os, json
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from flint import arb, acb, ctx
ctx.prec = 160
name = sys.argv[1] if len(sys.argv) > 1 else "targetA"
R = os.path.join(ROOT, "results", f"cap_{name}")
if len(sys.argv) > 2:
    rstar = float(sys.argv[2])
else:
    rstar = json.load(open(os.path.join(ROOT, "results", "targetA_run_2026-11-17", "result.json")))["r_star"]
Re = json.load(open(os.path.join(R, "scalars.json")))["Re"]
psi = np.load(os.path.join(R, "psi1.npy"))
M, N, L = ((s - 1) // 2 for s in psi.shape[1:])
pi = arb.pi(); I = acb(0, 1)
z = lambda c: acb(float(c.real), float(c.imag))
A2 = arb(0); B2 = arb(0); P2 = arb(0); E3 = arb(0)
ulam = {}
nz = np.argwhere(np.abs(psi).sum(axis=0) > 0)
have = {(int(i) - M, int(j) - N, int(k) - L) for i, j, k in nz} | {(0, 1, 0), (0, -1, 0)}
for (m, n, l) in sorted(have):
    kx, ky, kz = arb(m) / 2, pi * n / 2, arb(2 * l)
    p = [z(psi[d, m + M, n + N, l + L]) for d in range(3)]
    u = [I * (ky * p[2] - kz * p[1]), I * (kz * p[0] - kx * p[2]), I * (kx * p[1] - ky * p[0])]
    if (m, n, l) in ((0, 1, 0), (0, -1, 0)):
        ulam[(m, n, l)] = u[0] - arb(2).sqrt() / 2
        u[0] = ulam[(m, n, l)]
    k2 = kx * kx + ky * ky + kz * kz
    s = sum(((c.real * c.real + c.imag * c.imag) for c in u), arb(0))
    A2 += k2 * s; B2 += s
    if m != 0:
        E3 += s
T12 = 4 * pi                                                       # |T|^(1/2)
r = arb(rstar)
g = A2.sqrt(); b = B2.sqrt()
glo, ghi = g - r / T12, g + r / T12
D1lo, D1hi = (glo * glo) / (pi * pi / 4), (ghi * ghi) / (pi * pi / 4)
Lp = -(arb(2).sqrt() / 2) * (ulam[(0, 1, 0)].real + ulam[(0, -1, 0)].real)
dL = 2 * r / (pi * T12)
D2lo, D2hi = Lp - dL, Lp + dL
blo, bhi = b - 2 * r / T12, b + 2 * r / T12
Elo, Ehi = blo * blo, bhi * bhi
f = lambda x: x.str(16, radius=False)
inter = (D1lo.lower() <= D2hi.upper()) and (D2lo.lower() <= D1hi.upper())
print(f"target {name}: Re = {Re:g}, state indices ({M},{N},{L}), r* = {rstar:.6e}")
print(f"  ||grad ubar||^2 / ||grad U_lam||^2 = {f(A2 / (pi * pi / 4))}      (U_lam, ubar)/|T| = {f(Lp)}     difference {float((A2 / (pi * pi / 4) - Lp).mid()):.3e}")
print(f"  D/D_lam of the solution, gradient form:  [{f(arb(D1lo.lower()))}, {f(arb(D1hi.upper()))}]   width {float((D1hi - D1lo).upper()):.2e}")
print(f"  D/D_lam of the solution, forcing form:   [{f(arb(D2lo.lower()))}, {f(arb(D2hi.upper()))}]   width {float((D2hi - D2lo).upper()):.2e}")
print(f"  the two enclosures intersect: {bool(inter)}")
lo = max(float(D1lo.lower()), float(D2lo.lower())); hi = min(float(D1hi.upper()), float(D2hi.upper()))
print(f"  intersection: D/D_lam in [{lo:.12f}, {hi:.12f}]")
print(f"  E/E_lam of the solution:                 [{f(arb(Elo.lower()))}, {f(arb(Ehi.upper()))}]   width {float((Ehi - Elo).upper()):.2e}")
print(f"  (float) energy fraction in streamwise-varying modes of ubar: {float((E3 / B2).mid()):.6f}")
json.dump(dict(target=name, Re=Re, r_star=rstar, D_grad=[float(D1lo.lower()), float(D1hi.upper())], D_force=[float(D2lo.lower()), float(D2hi.upper())],
               intersect=bool(inter), E=[float(Elo.lower()), float(Ehi.upper())], E3d_fraction_float=float((E3 / B2).mid())),
          open(os.path.join(R, "observables.json"), "w"), indent=1)
