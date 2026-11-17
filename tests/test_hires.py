"""Tests of cap.hires (extended-precision residual).  Run:  python tests/test_hires.py   (about 20 s)

 T1  Kronecker-substitution convolution against a direct triple-loop convolution (exact rational data).
 T2  Laminar state (psi = 0): the residual is exactly zero, so the enclosure must contain 0 with a tiny radius.
 T3  Random invariant state: the extended-precision enclosure and the double-precision enclosure of
     cap.state.residual_functional must intersect on every coefficient (they enclose the same exact field), the new
     radii must be at the rounding level of their own midpoints, and the new delta must not exceed the old one.
 T4  The same state, non-divergence form sum_j u_j d_j u_i by direct convolution in Arb (independent of both the
     Kronecker packing and the divergence form): its Leray projection must lie in the cap.hires enclosure.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from flint import acb, arb, ctx
from cap.fourier import Space
from cap.ball import Ball
from cap import state as st, hires

ok_all = True
def report(name, ok, msg):
    global ok_all
    ok_all &= bool(ok)
    print(f"   {name}: {'PASS' if ok else 'FAIL'}  {msg}")

# ---- T1
ctx.prec = 256
rng = np.random.default_rng(1)
shape = (3, 4, 2)
a = rng.integers(-9, 9, shape) + 1j * rng.integers(-9, 9, shape)
b = rng.integers(-9, 9, shape) + 1j * rng.integers(-9, 9, shape)
ref = np.zeros((5, 7, 3), complex)
for i in np.ndindex(shape):
    for j in np.ndindex(shape):
        ref[tuple(np.add(i, j))] += a[i] * b[j]
la = [acb(complex(z)) for z in a.ravel()]; lb = [acb(complex(z)) for z in b.ravel()]
got = hires._conv3(hires._pack(la, shape), hires._pack(lb, shape), shape)
err = max(float((g - acb(complex(r))).abs_upper()) for g, r in zip(got, ref.ravel()))
report("T1 convolution", err < 1e-60, f"max error {err:.1e}")

# ---- T2
Su = Space(0.5, 2.0, (2, 3, 2)); S2 = Space(0.5, 2.0, (4, 6, 4))
Pe = hires.residual_functional_arb(np.zeros((3,) + Su.shape, complex), Su, 10.0, S2)
big = float((np.abs(Pe.mid) + Pe.rad).max())
report("T2 laminar residual", big < 1e-60, f"max |mid| + rad = {big:.1e}")

# ---- T3
p = (rng.standard_normal((3,) + Su.shape) + 1j * rng.standard_normal((3,) + Su.shape)) * np.exp(-np.sqrt(Su.k2.mid.real))[None]
p = Su.make_invariant(p + np.conj(p[:, ::-1, ::-1, ::-1]), pseudo=True)
p *= 0.3 / np.sqrt(Su.H_norm_sq_upper(Su.curl(Ball.exact(p))))
psi = Su.make_invariant(p, pseudo=True)
ub = st.ubar_from_potential(psi, Su)
Re = 40.0
Pe_lo, _ = st.residual_functional(ub, Su, Re, S2)
Pe_hi = hires.residual_functional_arb(psi, Su, Re, S2)
ok, worst = hires.check_containment(Pe_hi, Pe_lo)
d_lo = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe_lo))); d_hi = float(np.sqrt(S2.Hstar_norm_sq_upper(S2.sym_project(Pe_hi))))
tight = bool(np.all(Pe_hi.rad <= 2.0 ** -51 * np.abs(Pe_hi.mid) + 1e-60))     # radius = rounding of the midpoint only
report("T3 containment", ok and tight and d_hi <= d_lo * (1 + 1e-12),
       f"worst |mid_hi - mid_lo|/(rad_hi + rad_lo) = {worst:.3f} (must be <= 1); new radii at midpoint-rounding level: {tight}; "
       f"largest radius {Pe_lo.rad.max():.1e} -> {Pe_hi.rad.max():.1e}; delta {d_lo:.6e} -> {d_hi:.6e}")

# ---- T4
ctx.prec = 256
u = hires.velocity_arb(psi, Su)
M, N, L = Su.M, Su.N, Su.L
pi = arb.pi(); I = acb(0, 1)
def kvec(m, n, l):
    return (arb(0.5) * m, pi * n / 2, arb(2.0) * l)
idx = lambda m, n, l: ((m + M) * (2 * N + 1) + (n + N)) * (2 * L + 1) + (l + L)
modes = [(m, n, l) for m in range(-M, M + 1) for n in range(-N, N + 1) for l in range(-L, L + 1)]
nl = {}
for q in modes:
    for r in modes:
        kr = kvec(*r)
        s = tuple(np.add(q, r))
        acc = nl.setdefault(s, [acb(0), acb(0), acb(0)])
        for i in range(3):
            for j in range(3):
                acc[i] = acc[i] + u[j][idx(*q)] * (I * kr[j] * u[i][idx(*r)])
worst4 = 0.0
famp = -arb(2).sqrt() * pi * pi / (8 * arb(Re))
for (m, n, l), e in nl.items():
    k = kvec(m, n, l); k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2]
    e = list(e)
    if abs(m) <= M and abs(n) <= N and abs(l) <= L:
        for i in range(3):
            e[i] = e[i] + k2 * u[i][idx(m, n, l)] / arb(Re)
    if m == 0 and l == 0 and abs(n) == 1:
        e[0] = e[0] - famp
    if m or n or l:
        kc = (k[0] * e[0] + k[1] * e[1] + k[2] * e[2]) / k2
        e = [e[i] - k[i] * kc for i in range(3)]
    for i in range(3):
        mid = Pe_hi.mid[i, m + 2 * M, n + 2 * N, l + 2 * L]; rad = Pe_hi.rad[i, m + 2 * M, n + 2 * N, l + 2 * L]
        d = float((e[i] - acb(complex(mid))).abs_lower())       # the two enclosures must intersect
        worst4 = max(worst4, d / rad)
report("T4 direct non-divergence form", worst4 <= 1.0 + 1e-9, f"worst (distance of the direct enclosure from the midpoint) / radius = {worst4:.3f} (must be <= 1)")

print(f"TEST hires: {'PASS' if ok_all else 'FAIL'}")
sys.exit(0 if ok_all else 1)
