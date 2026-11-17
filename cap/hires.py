"""Extended-precision enclosure of the residual functional E = F(ubar)  (Arb, 256 bits by default).

Why.  cap.state.residual_functional evaluates  e = (u.grad)u - Lap u/Re - f  in double-precision balls.  e contains
the O(1) pressure-gradient part, so every coefficient of the projected residual Pi e carries a radius near 1e-15,
although the true coefficients inside the state band are far smaller.  In the run of 2026-11-16 that radius, paired
with the adjoint columns, made up 94% of the certified eta (docs/RESULTS_IX2_targetA.md).  Here the same quantity is
evaluated in Arb and only then stored as a double-precision Ball; its radius is then about 1e-16 RELATIVE to each
coefficient.

What is computed.  Exactly the object of cap.state: with psi the given float array (its entries are exact dyadic
numbers) and k = (alpha m, pi n/2, gamma l),
    u_k    = i k x psi_k,  plus  -sqrt2/2 e_x  at (m, n, l) = (0, +-1, 0)                 [ubar = U_lam + curl psi]
    nl_i   = sum_j  i k_j (u_j * u_i)_k                                                    [* = convolution]
    e      = nl + |k|^2 u / Re - f,     f = -(sqrt2 pi^2 / (8 Re)) e_x  at (0, +-1, 0)
    Pi e   = e - k (k.e)/|k|^2   (k != 0;  the k = 0 entry is returned as is and is ignored by every user).
Two remarks for the reviewer.
  * nl is written in divergence form, (u.grad)u_i = div(u u_i).  This is an identity because k.u_k = 0 holds exactly
    (u is a curl plus the laminar profile).  cap.state uses sum_j u_j d_j u_i; both are enclosures of the same
    exact field, and `check_containment` below verifies on every coefficient that the two enclosures intersect.
  * The convolutions are exact polynomial products: a 3D array a[i,j,l] (shape A0 x A1 x A2) is packed as the
    polynomial sum a[i,j,l] X^((i P1 + j) P2 + l) with P1 = 2 A1 - 1, P2 = 2 A2 - 1 (Kronecker substitution).
    The product of two such polynomials has the coefficient of X^((p P1 + q) P2 + r) equal to the convolution at
    (p, q, r), because 0 <= q < P1 and 0 <= r < P2 for all index sums (no carries).  Arb's acb_poly product returns
    rigorous enclosures of the coefficients.
No symmetrisation is applied in Arb: the exact e is G-equivariant because ubar is exactly G-invariant, so the
enclosure already contains the symmetric field.  The caller may apply Space.sym_project to the returned Ball; this
keeps the enclosure valid (the true field is a fixed point of the average) and makes the midpoints symmetric.
"""
from __future__ import annotations

import numpy as np
from flint import acb, acb_poly, arb, ctx

from .ball import Ball, U, ETA
from .fourier import Space


def _conv3(pa, pb, shape):
    """Coefficient list (C order, shape (2A0-1, 2A1-1, 2A2-1)) of the convolution of two packed arrays."""
    A0, A1, A2 = shape
    n = (2 * A0 - 1) * (2 * A1 - 1) * (2 * A2 - 1)
    prod = pa * pb
    assert prod.length() <= n
    return [prod[t] for t in range(n)]


def _pack(x, shape):
    """acb_poly of a C-ordered list x of shape (A0, A1, A2) under the Kronecker substitution of the module doc."""
    A0, A1, A2 = shape
    P1, P2 = 2 * A1 - 1, 2 * A2 - 1
    zero = acb(0)
    out = [zero] * ((A0 - 1) * P1 * P2 + (A1 - 1) * P2 + A2)
    for i in range(A0):
        for j in range(A1):
            base = (i * P1 + j) * P2
            src = (i * A1 + j) * A2
            out[base:base + A2] = x[src:src + A2]
    return acb_poly(out)


def _to_ball(z):
    """(mid, rad): a double-precision complex midpoint and a radius with |z - mid| <= rad for every z in the acb."""
    re, im = float(z.real.mid()), float(z.imag.mid())
    r = float((z - acb(re, im)).abs_upper())            # exact difference at the working precision, upper bound
    return complex(re, im), r * (1 + 4 * U) + ETA


def velocity_arb(psi, S: Space):
    """ubar = U_lam + curl psi as three C-ordered lists of acb over S's band."""
    assert psi.shape == (3,) + S.shape
    pi = arb.pi()
    M, N, L = S.M, S.N, S.L
    a, g = arb(S.alpha), arb(S.gamma)
    I = acb(0, 1)
    lam = -arb(2).sqrt() / 2
    u = [[], [], []]
    p0, p1, p2 = (psi[d].ravel().tolist() for d in range(3))
    t = 0
    for m in range(-M, M + 1):
        kx = a * m
        for n in range(-N, N + 1):
            ky = pi * n / 2
            for l in range(-L, L + 1):
                kz = g * l
                q0, q1, q2 = acb(p0[t]), acb(p1[t]), acb(p2[t]); t += 1
                u0 = I * (ky * q2 - kz * q1)
                if m == 0 and l == 0 and abs(n) == 1:
                    u0 = u0 + lam
                u[0].append(u0)
                u[1].append(I * (kz * q0 - kx * q2))
                u[2].append(I * (kx * q1 - ky * q0))
    return u


def residual_functional_arb(psi, S: Space, Re, prod_space: Space, prec=256, log=None):
    """Ball enclosure, on prod_space (band 2 x S's band), of the Leray-projected representer Pi e of E = F(ubar),
    ubar = U_lam + curl psi.  See the module doc.  Returns a Ball of shape (3,) + prod_space.shape."""
    assert (prod_space.M, prod_space.N, prod_space.L) == (2 * S.M, 2 * S.N, 2 * S.L)
    assert float(Re) == Re
    old = ctx.prec
    ctx.prec = prec
    try:
        pi = arb.pi()
        M, N, L = S.M, S.N, S.L
        a, g = arb(S.alpha), arb(S.gamma)
        ReA = arb(float(Re))
        I = acb(0, 1)
        u = velocity_arb(psi, S)
        polys = [_pack(c, S.shape) for c in u]
        prods = {}
        for i in range(3):
            for j in range(i, 3):
                prods[(i, j)] = prods[(j, i)] = _conv3(polys[i], polys[j], S.shape)
                if log:
                    log(f"   extended precision: product u_{i} * u_{j} done")
        famp = -arb(2).sqrt() * pi * pi / (8 * ReA)
        shape = prod_space.shape
        size = shape[0] * shape[1] * shape[2]
        mid = np.zeros((3, size), complex); rad = np.zeros((3, size))
        A1, A2 = S.shape[1], S.shape[2]
        t = 0
        for m in range(-2 * M, 2 * M + 1):
            kx = a * m
            inx = abs(m) <= M
            for n in range(-2 * N, 2 * N + 1):
                ky = pi * n / 2
                inxy = inx and abs(n) <= N
                for l in range(-2 * L, 2 * L + 1):
                    kz = g * l
                    k = (kx, ky, kz)
                    k2 = kx * kx + ky * ky + kz * kz
                    e = [I * (kx * prods[(0, i)][t] + ky * prods[(1, i)][t] + kz * prods[(2, i)][t]) for i in range(3)]
                    if inxy and abs(l) <= L:                      # viscous term: only inside the state band
                        s = ((m + M) * A1 + (n + N)) * A2 + (l + L)
                        for i in range(3):
                            e[i] = e[i] + k2 * u[i][s] / ReA
                    if m == 0 and l == 0 and abs(n) == 1:
                        e[0] = e[0] - famp
                    if m or n or l:
                        kc = (kx * e[0] + ky * e[1] + kz * e[2]) / k2
                        e = [e[i] - k[i] * kc for i in range(3)]
                    for i in range(3):
                        mid[i, t], rad[i, t] = _to_ball(e[i])
                    t += 1
        return Ball(mid.reshape((3,) + shape), rad.reshape((3,) + shape))
    finally:
        ctx.prec = old


def check_containment(Pe_hi: Ball, Pe_lo: Ball):
    """Both balls enclose the same exact field, so they must intersect entry by entry:
    |mid_hi - mid_lo| <= rad_hi + rad_lo.  Returns (ok, worst ratio |mid_hi - mid_lo| / (rad_hi + rad_lo))."""
    d = np.abs(Pe_hi.mid - Pe_lo.mid)
    r = (Pe_hi.rad + Pe_lo.rad) * (1 + 8 * U) + 4 * U * (np.abs(Pe_hi.mid) + np.abs(Pe_lo.mid)) + ETA
    return bool(np.all(d <= r)), float((d / r).max())
