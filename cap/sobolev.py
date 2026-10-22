"""Rigorous Sobolev (L4) constant on the torus T = [0,Lx) x [0,4) x [0,Lz) for mean-zero functions.

Lemma (to be checked by a human, see docs/CAP_PLAN_IX2_v3.md section 3):
  phi(x) = sum_{k != 0} c_k e^{i k.x},  k in Lambda* = {(alpha m, pi n/2, gamma l)}.
  Hausdorff-Young on the torus with normalised measure:  ||phi||_{L4(dx/|T|)} <= ||c||_{l^{4/3}}.
  Hoelder:  sum |c_k|^{4/3} = sum (|k||c_k|)^{4/3} |k|^{-4/3} <= (sum |k|^2|c_k|^2)^{2/3} (sum |k|^{-4})^{1/3}.
  With ||grad phi||^2_{L2(dx)} = |T| sum |k|^2 |c_k|^2 and ||phi||_{L4(dx)} = |T|^{1/4} ||phi||_{L4(dx/|T|)}:
      ||phi||_{L4(dx)} <= C4 ||grad phi||_{L2(dx)},   C4 = |T|^{-1/4} Z^{1/4},   Z = sum_{k != 0} |k|^{-4}.
  Vector fields (Euclidean |v|): || |v| ||_{L4}^2 = || sum v_i^2 ||_{L2} <= sum ||v_i||_{L4}^2 <= C4^2 ||grad v||^2.

Z is computed as an exact Arb sum over |k| <= R plus a rigorous tail bound:
  for |k| > R every lattice cell C_k = k + [-a/2,a/2]x[-b/2,b/2]x[-c/2,c/2] (a = alpha, b = pi/2, c = gamma)
  satisfies |xi| >= |k| - d for xi in C_k (d = half-diagonal), and |xi|^-4 is radially decreasing, so
      |k|^-4 <= (|xi| + d)^4 ... (we use the cleaner) |k|^{-4} <= (1/|C|) int_{C_k} (|xi| - d)^{-4} dxi,
  valid when |k| - d > 0 because |xi| - d <= |k| on C_k.  Summing over |k| > R (cells contained in
  |xi| >= R - d):  tail <= (1/|C|) int_{|xi| >= R-d} (|xi| - d)^{-4} dxi
                        = (4 pi/|C|) int_{R-d}^inf r^2 (r - d)^{-4} dr  (computed in closed form below).
"""
from flint import arb, ctx
import math


def lattice_Z(alpha, gamma, R):
    """Return an arb enclosure of Z = sum_{k != 0} |k|^-4 over k = (alpha m, pi n/2, gamma l)."""
    ctx.prec = 80
    pi = arb.pi()
    a, b, c = arb(alpha), pi / 2, arb(gamma)
    # exact part: all lattice points with |k| <= R (we sum a superset box and filter rigorously)
    mmax = int(R / alpha) + 1; nmax = int(R / (math.pi / 2)) + 1; lmax = int(R / gamma) + 1
    S = arb(0)
    R2 = arb(R) ** 2
    count = 0
    for m in range(-mmax, mmax + 1):
        km2 = (a * m) ** 2
        for n in range(-nmax, nmax + 1):
            kn2 = (b * n) ** 2
            for l in range(-lmax, lmax + 1):
                if m == 0 and n == 0 and l == 0:
                    continue
                k2 = km2 + kn2 + (c * l) ** 2
                # include the point iff certainly |k| <= R; undecidable points (overlapping) are put in the
                # exact sum too (the tail bound below covers all |k| > R - d anyway, so overlap only adds safety)
                if k2 <= R2 or k2.overlaps(R2):
                    S += 1 / (k2 * k2)
                    count += 1
    # tail over |k| > R:  (4 pi / |C|) * int_{R-d}^inf r^2 (r-d)^-4 dr
    d = (a * a + b * b + c * c).sqrt() / 2
    C = a * b * c
    r0 = arb(R) - d
    # int_{r0}^inf r^2 (r-d)^-4 dr with s = r - d (s from s0 = r0 - d = R - 2d):
    #   int s^-4 (s+d)^2 ds = int (s^-2 + 2 d s^-3 + d^2 s^-4) ds = 1/s0 + d/s0^2 + d^2/(3 s0^3)
    s0 = r0 - d
    assert s0 > 0, "R too small for the tail bound"
    tail = 4 * pi / C * (1 / s0 + d / s0 ** 2 + d * d / (3 * s0 ** 3))
    return S + tail, S, tail, count


def C4(alpha, gamma, Lx, Lz, R=60.0):
    Z, S, tail, count = lattice_Z(alpha, gamma, R)
    pi = arb.pi()
    vol = arb(Lx) * 4 * arb(Lz) if not isinstance(Lx, arb) else Lx * 4 * Lz
    c4 = (Z / vol) ** (arb(1) / 4)
    return c4, Z, S, tail, count


if __name__ == "__main__":
    import sys
    alpha, gamma = 0.5, 2.0
    pi = arb.pi()
    for R in (40.0, 80.0):
        c4, Z, S, tail, count = C4(alpha, gamma, 4 * pi, pi, R)
        print(f"R={R}: {count} lattice points, partial sum {S.str(10)}, tail bound {tail.str(5)}")
        print(f"   Z in {Z.str(10)};  C4 = |T|^(-1/4) Z^(1/4) in {c4.str(10)};  C_B = C4^2 in {(c4*c4).str(10)}")
