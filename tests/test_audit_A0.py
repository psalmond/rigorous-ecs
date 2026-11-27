"""Cold audit of the proof code (step A0 of handoff v10): numerical attacks on the rounding model and on the
pieces the handoff names.  Error-hunting, not validation: a pass means "this attack found nothing".

    python tests/test_audit_A0.py [T1 T2 ...]        (default: all)

T1  rounding model: does numpy's complex multiply use FMA here; largest observed error of complex multiply,
    np.abs(complex) and np.exp(1j t) against exact / 50-digit references, in units of u = 2^-53
T2  wavenumber bounds: k2_lo <= |k|^2 <= k2_hi against Arb on every lattice point of the largest band in use
T3  completeness of the basis: dimension of the G-invariant divergence-free real fields on every sign-orbit,
    counted independently of cap/ (trace of commuting projectors, group coded from the paper), against the
    number of basis functions cap.scale.build_basis produces; totals against the logged nb and N of both runs
T4  ball FFT against a direct DFT in Arb (containment), all three axes, forward and inverse
T5  rig_matmul against exact rational arithmetic, including heavy cancellation and interval inputs
T6  dual norm: |(e, v)| <= ||e||_H* ||v||_H with the code's normalisations, random e and random v in H;
    and the Leray projection leaves pairings with H unchanged
T7  extended-precision convolution (cap/hires.py Kronecker packing) against a brute-force convolution
"""
import math, os, sys, time
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from flint import arb, acb, ctx

U = 2.0 ** -53
RESULTS = {}


def report(name, ok, msg):
    RESULTS[name] = ok
    print(f"{name} {'PASS' if ok else '**FAIL**'}  {msg}", flush=True)


# ------------------------------------------------------------------------------------------------ T1
def T1():
    rng = np.random.default_rng(1)
    n = 100003
    def rnd(n):
        return (rng.standard_normal(n) * 2.0 ** rng.integers(-8, 9, n))
    a, b, c, d = rnd(n), rnd(n), rnd(n), rnd(n)
    z = a + 1j * b; w = c + 1j * d
    fma = math.fma
    models = {
        "no FMA": (lambda a, b, c, d: (a * c - b * d, a * d + b * c)),
        "FMA on the first product": (lambda a, b, c, d: (fma(a, c, -(b * d)), fma(a, d, b * c))),
        "FMA on the second product": (lambda a, b, c, d: (fma(-b, d, a * c), fma(b, c, a * d))),
    }
    paths = {"contiguous": z * w, "strided": (np.repeat(z, 2)[::2] * np.repeat(w, 2)[::2]),
             "scalar": np.array([zz * ww for zz, ww in zip(z[:2000], w[:2000])]),
             "unaligned": (np.concatenate([[0], z])[1:] * np.concatenate([[0], w])[1:])}
    lines = []
    for pname, res in paths.items():
        m = len(res)
        cnt = {k: 0 for k in models}
        for i in range(0, m, max(1, m // 4000)):
            for k, f in models.items():
                re, im = f(float(a[i]), float(b[i]), float(c[i]), float(d[i]))
                cnt[k] += (re == res[i].real and im == res[i].imag)
        tot = len(range(0, m, max(1, m // 4000)))
        lines.append(f"{pname}: " + ", ".join(f"{k} {v}/{tot}" for k, v in cnt.items()))
    # exact error of the product actually returned
    worst = 0.0
    P = z * w
    for i in range(0, n, 5):
        A, B, C, D = (Fraction(float(x)) for x in (a[i], b[i], c[i], d[i]))
        er = Fraction(float(P[i].real)) - (A * C - B * D); ei = Fraction(float(P[i].imag)) - (A * D + B * C)
        den = (A * A + B * B) * (C * C + D * D)
        worst = max(worst, float((er * er + ei * ei) / den) ** 0.5 / U)
    # np.abs of complex against exact (integer square root on scaled rationals)
    from mpmath import mp, mpf, sqrt as msqrt, cos as mcos, sin as msin
    mp.prec = 200
    wa = 0.0
    ab = np.abs(z)
    for i in range(0, n, 25):
        ex = msqrt(mpf(float(a[i])) ** 2 + mpf(float(b[i])) ** 2)
        wa = max(wa, float(abs(mpf(float(ab[i])) - ex) / ex) / U)
    t = rng.uniform(-700, 700, 20000)
    e = np.exp(1j * t)
    we = 0.0
    for i in range(0, len(t), 5):
        tt = mpf(float(t[i]))
        we = max(we, float(abs(mpf(float(e[i].real)) - mcos(tt)) + abs(mpf(float(e[i].imag)) - msin(tt))) / U)
    ok = worst <= 4.0 and wa <= 4.0 and we <= 4.0
    report("T1", ok, "complex multiply paths: " + "; ".join(lines) +
           f".  Largest observed error: complex multiply {worst:.3f} u|z||w| (code assumes 4), np.abs(complex) {wa:.3f} u (slack needed < 4), "
           f"np.exp(1j t), |t| <= 700: {we:.3f} u (code assumes 4)")


# ------------------------------------------------------------------------------------------------ T2
def T2():
    from cap.fourier import Space
    ctx.prec = 120
    band = (61, 63, 42)                       # solve band (48,35,24) + state band (13,28,18): the largest in use
    S = Space(0.5, 2.0, band)
    pi = arb.pi()
    M, N, L = band
    x2 = [(arb(m) / 2) ** 2 for m in range(-M, M + 1)]
    y2 = [(pi * n / 2) ** 2 for n in range(-N, N + 1)]
    z2 = [(arb(2) * l) ** 2 for l in range(-L, L + 1)]
    bad = 0; slack_lo = 1e9; slack_hi = 1e9; cnt = 0
    lo, hi, mid = S.k2_lo, S.k2_hi, S.k2.mid.real
    for i in range(0, 2 * M + 1):
        for j in range(0, 2 * N + 1):
            xy = x2[i] + y2[j]
            for k in range(0, 2 * L + 1, 1):
                ex = xy + z2[k]
                l_, h_ = float(lo[i, j, k]), float(hi[i, j, k])
                if not (arb(l_) <= ex and ex <= arb(h_)):
                    bad += 1
                if mid[i, j, k] > 0:
                    exf = float(ex.mid())
                    slack_lo = min(slack_lo, (exf - l_) / (U * exf)); slack_hi = min(slack_hi, (h_ - exf) / (U * exf))
                cnt += 1
    # ky itself
    badk = sum(1 for n in range(-N, N + 1)
               if not (abs(pi * n / 2 - float(S.ky.mid.real[0, n + N, 0])) <= arb(float(S.ky.rad[0, n + N, 0]))))
    report("T2", bad == 0 and badk == 0, f"{cnt} lattice points of band {band}: {bad} violations of k2_lo <= |k|^2 <= k2_hi, "
           f"{badk} of the ky balls; smallest margins {slack_lo:.2f} u|k|^2 (lower) and {slack_hi:.2f} u|k|^2 (upper)")


# ------------------------------------------------------------------------------------------------ T3
def _orbit_dim(m, n, l, alpha=0.5, gamma=2.0):
    """dim of {real, divergence-free, G-invariant fields supported on the sign-orbit of (m, n, l)}.
    Group from the paper, section 2, in the coordinate S = y + 1 (period 4):
        wall: (u, -v, w)(x, -S, z);  s1: (u, v, -w)(x + Lx/2, S, -z);  s2: (-u, -v, w)(-x + Lx/2, -S + 2, z + Lz/2).
    (g u)(x) = R u(R x + a)  =>  (g c)_k = R c_{Rk} exp(i (Rk).a),  and a half-period shift gives (-1)^index."""
    gens = [((1, -1, 1), (0, 0, 0)), ((1, 1, -1), (1, 0, 0)), ((-1, -1, 1), (1, 1, 1))]
    pts = sorted({(sm * m, sn * n, sl * l) for sm in (1, -1) for sn in (1, -1) for sl in (1, -1)})
    idx = {p: i for i, p in enumerate(pts)}
    q = len(pts)
    D = 6 * q                                   # (point, component, re/im)
    def pos(p, comp, part):
        return (idx[p] * 3 + comp) * 2 + part
    # reality: (C v)_k = conj(v_{-k})
    C = np.zeros((D, D))
    for p in pts:
        mp_ = (-p[0], -p[1], -p[2])
        for comp in range(3):
            C[pos(p, comp, 0), pos(mp_, comp, 0)] = 1.0
            C[pos(p, comp, 1), pos(mp_, comp, 1)] = -1.0
    Pr = 0.5 * (np.eye(D) + C)
    # divergence-free: v_k - k (k.v_k)/|k|^2
    Pd = np.zeros((D, D))
    for p in pts:
        k = np.array([alpha * p[0], math.pi / 2 * p[1], gamma * p[2]])
        Q = np.eye(3) - np.outer(k, k) / (k @ k)
        for part in range(2):
            for c1 in range(3):
                for c2 in range(3):
                    Pd[pos(p, c1, part), pos(p, c2, part)] = Q[c1, c2]
    Pg = np.eye(D)
    for R, sh in gens:
        g = np.zeros((D, D))
        for p in pts:
            Rp = (R[0] * p[0], R[1] * p[1], R[2] * p[2])
            ph = 1.0
            for d_ in range(3):
                if sh[d_] and Rp[d_] % 2:
                    ph = -ph
            for comp in range(3):
                for part in range(2):
                    g[pos(p, comp, part), pos(Rp, comp, part)] = R[comp] * ph
        Pg = Pg @ (0.5 * (np.eye(D) + g))
    T = Pg @ Pd @ Pr
    tr = np.trace(T)
    comm = max(np.abs(Pg @ Pd - Pd @ Pg).max(), np.abs(Pg @ Pr - Pr @ Pg).max(), np.abs(Pd @ Pr - Pr @ Pd).max())
    return tr, comm


def T3():
    from cap.fourier import Space
    from cap import scale
    t0 = time.time()
    band = (48, 35, 24)
    S = Space(0.5, 2.0, band)
    B = scale.build_basis(S, log=lambda *a: None)
    got = {}
    for r in B.reps:
        key = (abs(r[0]), abs(r[1]), abs(r[2]))
        got[key] = got.get(key, 0) + 1
    KN2 = 19.08598385238932 ** 2
    tot = totN = tot33 = 0; mism = []; worst_int = 0.0; worst_comm = 0.0
    cache = {}
    for m in range(band[0] + 1):
        for n in range(band[1] + 1):
            for l in range(band[2] + 1):
                if m == n == l == 0:
                    continue
                # the dimension depends only on which indices vanish and on their parities (checked on the fly:
                # every 97th orbit is recomputed in full instead of being taken from the cache)
                key = (m == 0, n == 0, l == 0, m % 2, n % 2, l % 2)
                full = ((m * 131 + n * 17 + l) % 97 == 0) or key not in cache
                if full:
                    tr, comm = _orbit_dim(m, n, l)
                    dim = int(round(tr)); worst_int = max(worst_int, abs(tr - dim)); worst_comm = max(worst_comm, comm)
                    if key in cache and cache[key] != dim:
                        mism.append(("cache", m, n, l, cache[key], dim))
                    cache[key] = dim
                dim = cache[key]
                if got.get((m, n, l), 0) != dim:
                    mism.append((m, n, l, got.get((m, n, l), 0), dim))
                tot += dim
                k2 = (0.5 * m) ** 2 + (math.pi / 2 * n) ** 2 + (2.0 * l) ** 2
                if k2 < KN2:
                    totN += dim
                if n <= 33:
                    tot33 += dim
    ok = (not mism) and tot == B.nb == 84366 and totN == 4640 and tot33 == 79613 and worst_int < 1e-9 and worst_comm < 1e-12
    report("T3", ok, f"band {band}: independent count {tot} against build_basis {B.nb} (run 2 logged 84366); |k| < K_N: {totN} "
           f"(logged N = 4640); band (48,33,24): {tot33} (run 1 logged 79613); orbits with a different count: {len(mism)} "
           f"{mism[:3] if mism else ''}; traces integer to {worst_int:.1e}, projectors commute to {worst_comm:.1e}  ({time.time()-t0:.0f}s)")


# ------------------------------------------------------------------------------------------------ T4
def T4():
    from cap.ball import Ball, fft
    ctx.prec = 200
    rng = np.random.default_rng(4)
    bad = 0; worst = 0.0; cases = 0
    for shape, axis in (((8, 4, 2), 0), ((2, 16, 4), 1), ((4, 2, 32), 2), ((1, 1, 64), 2)):
        for inverse in (False, True):
            mid = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
            mid *= 10.0 ** rng.integers(-6, 6, shape)
            rad = np.abs(rng.standard_normal(shape)) * 1e-13 * np.abs(mid)
            Y = fft(Ball(mid, rad), axis, inverse=inverse)
            n = shape[axis]
            xm = np.moveaxis(mid, axis, -1).reshape(-1, n); xr = np.moveaxis(rad, axis, -1).reshape(-1, n)
            ym = np.moveaxis(Y.mid, axis, -1).reshape(-1, n); yr = np.moveaxis(Y.rad, axis, -1).reshape(-1, n)
            sgn = 1 if inverse else -1
            for row in range(xm.shape[0]):
                for k in range(n):
                    s = acb(0); rsum = arb(0)
                    for j in range(n):
                        wj = (acb(0, sgn) * 2 * arb.pi() * j * k / n).exp()
                        s += acb(float(xm[row, j].real), float(xm[row, j].imag)) * wj
                        rsum += arb(float(xr[row, j]))
                    if inverse:
                        s /= n; rsum /= n
                    # every member of the input ball maps into  s +- rsum ;  the output ball must contain that set
                    dist = (s - acb(float(ym[row, k].real), float(ym[row, k].imag))).abs_upper()
                    need = float(dist) + float(rsum.upper())
                    cases += 1
                    if not need <= yr[row, k]:
                        bad += 1
                    worst = max(worst, need / yr[row, k])
    report("T4", bad == 0, f"{cases} output coefficients (lengths 8 to 64, three axes, both directions): {bad} not contained; "
           f"largest (needed radius)/(returned radius) = {worst:.3f}")


# ------------------------------------------------------------------------------------------------ T5
def T5():
    from cap.verify import rig_matmul
    from scipy import sparse
    rng = np.random.default_rng(5)
    bad = 0; cases = 0; worst = 0.0
    F = lambda x: Fraction(float(x))
    for trial in range(40):
        n, m, p = rng.integers(2, 9), rng.integers(2, 40), rng.integers(1, 6)
        A = rng.standard_normal((n, m)) * 10.0 ** rng.integers(-8, 8, (n, m))
        Bm = rng.standard_normal((m, p)) * 10.0 ** rng.integers(-8, 8, (m, p))
        if trial % 3 == 0:                      # heavy cancellation: pairs of columns that nearly cancel
            A[:, 1::2] = -A[:, 0:-1:2][:, :A[:, 1::2].shape[1]] * (1 + 1e-15); Bm[1::2] = Bm[0:-1:2][:Bm[1::2].shape[0]]
        Ar = np.abs(A) * 10.0 ** rng.integers(-17, -10) if trial % 2 else None
        Br = np.abs(Bm) * 10.0 ** rng.integers(-17, -10) if trial % 4 < 2 else None
        Aop = sparse.csr_matrix(A) if trial % 5 == 0 else A
        Arop = sparse.csr_matrix(Ar) if (Ar is not None and trial % 5 == 0) else Ar
        mid, rad = rig_matmul(Aop, Arop, Bm, Br)
        for i in range(n):
            for j in range(p):
                ex = sum(F(A[i, k]) * F(Bm[k, j]) for k in range(m))
                spread = Fraction(0)
                for k in range(m):
                    ar = F(Ar[i, k]) if Ar is not None else Fraction(0); br = F(Br[k, j]) if Br is not None else Fraction(0)
                    spread += abs(F(A[i, k])) * br + ar * (abs(F(Bm[k, j])) + br)
                need = abs(F(mid[i, j]) - ex) + spread
                cases += 1
                if need > F(rad[i, j]):
                    bad += 1
                if rad[i, j] > 0:
                    worst = max(worst, float(need / F(rad[i, j])))
    report("T5", bad == 0, f"{cases} entries (dense and sparse, interval inputs, cancelling columns): {bad} not contained; "
           f"largest (needed radius)/(returned radius) = {worst:.3f}")


# ------------------------------------------------------------------------------------------------ T6
def T6():
    from cap.fourier import Space
    from cap.ball import Ball
    from cap import scale
    from cap.linear import inner_L2
    rng = np.random.default_rng(6)
    S = Space(0.5, 2.0, (4, 5, 3))
    B = scale.build_basis(S, log=lambda *a: None)
    shape = (3,) + S.shape
    worst = 0.0; worst_leray = 0.0; bad = 0
    for trial in range(40):
        e = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        e = e + np.conj(e[:, ::-1, ::-1, ::-1])                       # a real field, not divergence-free, not symmetric
        eb = Ball.exact(e)
        a = rng.standard_normal(B.nb)
        v = Ball.exact((B.Bm.T @ a).reshape(shape))                   # an element of H (float coefficients)
        pe = S.leray(eb); pse = S.leray(S.sym_project(eb))
        p_raw = inner_L2(S, eb, v); p_ler = inner_L2(S, pe, v); p_sym = inner_L2(S, pse, v)
        vH = math.sqrt(S.H_norm_sq_upper(v))
        for proj in (pe, pse):
            bound = math.sqrt(S.Hstar_norm_sq_upper(proj)) * vH
            ratio = abs(float(p_raw.mid())) / bound
            worst = max(worst, ratio)
            if ratio > 1 + 1e-9:
                bad += 1
        worst_leray = max(worst_leray, abs(float(p_raw.mid()) - float(p_ler.mid())) / abs(float(p_raw.mid())),
                          abs(float(p_raw.mid()) - float(p_sym.mid())) / abs(float(p_raw.mid())))
    # sharpness without the symmetry constraint: v = Riesz representer of the Leray-projected e
    e = rng.standard_normal(shape) + 1j * rng.standard_normal(shape); e = e + np.conj(e[:, ::-1, ::-1, ::-1])
    pe = S.leray(Ball.exact(e))
    k2 = np.where(S.zero, 1.0, S.k2.mid.real)
    r = Ball.exact(np.where(S.zero[None], 0.0, pe.mid / k2[None]))
    sharp = abs(float(inner_L2(S, Ball.exact(e), r).mid())) / (math.sqrt(S.Hstar_norm_sq_upper(pe)) * math.sqrt(S.H_norm_sq_upper(r)))
    report("T6", bad == 0 and worst_leray < 1e-10 and abs(sharp - 1) < 1e-9,
           f"80 pairings: largest |(e, v)| / (||e||_H* ||v||_H) = {worst:.4f} (must be <= 1); Leray and group projection change the "
           f"pairing with H by {worst_leray:.1e} (relative); on the Riesz representer the bound is attained to {abs(sharp-1):.1e}")


# ------------------------------------------------------------------------------------------------ T7
def T7():
    from cap import hires
    ctx.prec = 128
    rng = np.random.default_rng(7)
    shape = (3, 5, 4)
    a = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)); b = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    la = [acb(float(x.real), float(x.imag)) for x in a.ravel()]; lb = [acb(float(x.real), float(x.imag)) for x in b.ravel()]
    conv = hires._conv3(hires._pack(la, shape), hires._pack(lb, shape), shape)
    out = np.zeros((2 * shape[0] - 1, 2 * shape[1] - 1, 2 * shape[2] - 1), complex)
    for i in np.ndindex(shape):
        for j in np.ndindex(shape):
            out[i[0] + j[0], i[1] + j[1], i[2] + j[2]] += a[i] * b[j]
    got = np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in conv]).reshape(out.shape)
    err = np.abs(got - out).max() / np.abs(out).max()
    report("T7", err < 1e-13, f"Kronecker-packed Arb convolution against a brute-force convolution: relative difference {err:.1e}")


if __name__ == "__main__":
    which = sys.argv[1:] or ["T1", "T2", "T3", "T4", "T5", "T6", "T7"]
    for name in which:
        globals()[name]()
    print("AUDIT TESTS:", "all attacks failed to break anything" if all(RESULTS.values()) else "SOMETHING BROKE: " + ", ".join(k for k, v in RESULTS.items() if not v))
