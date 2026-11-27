"""Verified enclosure of the energy-stability Reynolds number of Waleffe flow in a periodic box.

Step A1 of handoff v10. Analysis: docs/ENERGY_STABILITY_A1.md (sections 2 and 3).
Independent of Theorem 1 and of the cap/ package: nothing is imported from it.

    python energy/energy_stability.py [alpha gamma [M]]      default 0.5 2 24

All rigorous arithmetic is Arb ball arithmetic (python-flint). Floating point is used
only to propose the candidate eigenvalue and the trial vector.
"""
import sys
import time
import json
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpq

PREC = 256


def _q(x):
    """Exact rational from a decimal string or number given on the command line."""
    fr = Fraction(str(x))
    return fmpq(fr.numerator, fr.denominator)


# ----------------------------------------------------------------------------- float side
def block_float(a, b, M):
    """Matrix Y (real antisymmetric, size d = 2M+1) with form = x^* (iY) x in coordinates
    orthonormal for the gradient norm; x = (p_0, p_1, q_1, ..., p_M, q_M) * kappa."""
    kh = np.hypot(a, b)
    s = np.sqrt(2.0) * np.pi / 4
    d = 2 * M + 1
    c = np.arange(M + 2) * np.pi / 2
    kap = np.sqrt(kh ** 2 + c ** 2)
    ip = lambda n: 0 if n == 0 else 2 * n - 1          # index of p_n
    iq = lambda n: 2 * n                                # index of q_n (n >= 1)
    # u_n = al*p_n + be_n*q_n ; vt_n = ga_n*q_n   (L2-orthonormal amplitudes)
    al = b / kh
    be = -a * c / (kh * kap)
    ga = kh / kap
    K = np.zeros((d, d))                                # form = s * sum K_ij Im(x_i conj x_j)
    K[ip(0), iq(1)] += np.sqrt(2.0) * al * ga[1]        # sqrt2 U_0 conj(vt_1)
    for n in range(1, M):
        # + u_n conj(vt_{n+1})
        K[ip(n), iq(n + 1)] += al * ga[n + 1]
        K[iq(n), iq(n + 1)] += be[n] * ga[n + 1]
        # - u_{n+1} conj(vt_n)
        K[ip(n + 1), iq(n)] -= al * ga[n]
        K[iq(n + 1), iq(n)] -= be[n + 1] * ga[n]
    K *= s
    Y = 0.5 * (K - K.T)                                 # Im(x_i conj x_j) k  ->  H = iY
    w = np.empty(d)                                     # 1/kappa per coordinate
    w[0] = 1.0 / kh
    for n in range(1, M + 1):
        w[ip(n)] = w[iq(n)] = 1.0 / kap[n]
    return Y * np.outer(w, w)


def block_lmax_float(a, b, M):
    Yn = block_float(a, b, M)
    H = 1j * Yn
    ev, V = np.linalg.eigh(H)
    return ev[-1], V[:, -1]


# ----------------------------------------------------------------------------- Arb side
def block_arb(a, b, M):
    """Arb version of block_float (a, b exact fmpq). Returns (Yn as list of lists, tau_M, kh2)."""
    pi = arb.pi()
    a = arb(a)
    b = arb(b)
    kh2 = a * a + b * b
    kh = kh2.sqrt()
    s = arb(2).sqrt() * pi / 4
    d = 2 * M + 1
    c = [arb(n) * pi / 2 for n in range(M + 2)]
    kap = [(kh2 + cn * cn).sqrt() for cn in c]
    ip = lambda n: 0 if n == 0 else 2 * n - 1
    iq = lambda n: 2 * n
    al = b / kh
    be = [-a * c[n] / (kh * kap[n]) for n in range(M + 2)]
    ga = [kh / kap[n] for n in range(M + 2)]
    zero = arb(0)
    K = [[zero] * d for _ in range(d)]
    K[ip(0)][iq(1)] += arb(2).sqrt() * al * ga[1]
    for n in range(1, M):
        K[ip(n)][iq(n + 1)] += al * ga[n + 1]
        K[iq(n)][iq(n + 1)] += be[n] * ga[n + 1]
        K[ip(n + 1)][iq(n)] -= al * ga[n]
        K[iq(n + 1)][iq(n)] -= be[n + 1] * ga[n]
    w = [zero] * d
    w[0] = 1 / kh
    for n in range(1, M + 1):
        w[ip(n)] = w[iq(n)] = 1 / kap[n]
    Yn = [[s * (K[i][j] - K[j][i]) / 2 * w[i] * w[j] for j in range(d)] for i in range(d)]
    tau = s / (kap[M] * kap[M + 1])
    return Yn, tau, kh2, s


def ldl_positive(T):
    """True iff LDL^T without pivoting has all pivots certainly positive (ball arithmetic).
    T: symmetric list of lists of arb, modified in place. Returns (ok, smallest pivot lower bound)."""
    n = len(T)
    pmin = None
    for k in range(n):
        piv = T[k][k]
        if not (piv > 0):
            return False, piv
        lo = piv.lower()
        if pmin is None or lo < pmin:
            pmin = lo
        rowk = T[k]
        for i in range(k + 1, n):
            if rowk[i] == 0 and rowk[i].rad() == 0:
                continue
            f = rowk[i] / piv
            rowi = T[i]
            for j in range(i, n):
                rowi[j] = rowi[j] - f * rowk[j]
        # keep symmetry explicitly: only the upper triangle is used
    return True, pmin


def certify_block(a, b, M, lam_star):
    """Certify lam*|grad w|^2 + (w,Sw) >= 0 on the whole block (a, b): finite part and tail."""
    Yn, tau, kh2, s = block_arb(a, b, M)
    if not (lam_star > tau):
        return False, "tail condition lam* > tau_M fails"
    d = 2 * M + 1
    zero = arb(0)
    T = [[zero] * (2 * d) for _ in range(2 * d)]
    for i in range(d):
        dg = lam_star - (tau / 2 if i >= d - 2 else zero)      # layer M = last two coordinates
        T[i][i] = dg
        T[d + i][d + i] = dg
        for j in range(d):
            # embedding of D + i*Yn :  [[D, -Yn], [Yn, D]]  (upper triangle is what LDL uses)
            T[i][d + j] = -Yn[i][j]
            T[d + i][j] = Yn[i][j]
    ok, pmin = ldl_positive(T)
    return ok, pmin


def rayleigh_lower(a, b, M, xfloat):
    """Lower bound for lambda_max from the explicit complex vector xfloat (Arb evaluation)."""
    Yn, tau, kh2, s = block_arb(a, b, M)
    d = 2 * M + 1
    xr = [arb(float(v.real)) for v in xfloat]
    xi = [arb(float(v.imag)) for v in xfloat]
    # x^*(iY)x = sum_ij conj(x_i) i Y_ij x_j ; real part = sum_ij Y_ij (xi_i xr_j - xr_i xi_j)
    num = arb(0)
    for i in range(d):
        for j in range(d):
            if Yn[i][j] == 0 and Yn[i][j].rad() == 0:
                continue
            num += Yn[i][j] * (xi[i] * xr[j] - xr[i] * xi[j])
    den = sum((xr[i] * xr[i] + xi[i] * xi[i] for i in range(d)), arb(0))
    return num / den


def run(alpha, gamma, M=24, rel_gap=1e-12, verbose=True):
    ctx.prec = PREC
    t0 = time.time()
    al_q, ga_q = _q(alpha), _q(gamma)
    al_f, ga_f = float(Fraction(str(alpha))), float(Fraction(str(gamma)))
    s_f = np.sqrt(2.0) * np.pi / 4

    # ---- float survey over a generous rectangle
    best = (0.0, None, None)
    table = {}
    mmax, lmax = 60, 60
    for m in range(0, mmax + 1):
        for l in range(0, lmax + 1):
            if m == 0 and l == 0:
                continue
            a, b = al_f * m, ga_f * l
            if best[0] > 0 and s_f / (a * a + b * b) < 0.5 * best[0]:
                continue
            lam, vec = block_lmax_float(a, b, M)
            table[(m, l)] = lam
            if lam > best[0]:
                best = (lam, (m, l), vec)
    lam_f, (mc, lc), vec = best
    if verbose:
        print(f"float survey: lambda_max = {lam_f:.15f}  Re_E = {1/lam_f:.12f}  critical block (m,l) = ({mc},{lc})")
        ranked = sorted(table.items(), key=lambda kv: -kv[1])[:8]
        for (m, l), lam in ranked:
            print(f"   block ({m:2d},{l:2d})  lambda = {lam:.12f}   1/lambda = {1/lam:.8f}")
        # convergence in M
        for MM in (4, 8, 12, 16, M):
            lamM, _ = block_lmax_float(al_f * mc, ga_f * lc, MM)
            print(f"   M = {MM:2d}: 1/lambda = {1/lamM:.15f}")

    # ---- rigorous lower bound on lambda_max (trial vector)
    rho = rayleigh_lower(al_q * mc, ga_q * lc, M, vec)
    lam_lo = arb(rho.lower())
    # ---- candidate upper bound
    lam_star = arb(rho.upper()) * (1 + arb(_q(repr(rel_gap))))
    # ---- which blocks need the finite computation
    s = arb(2).sqrt() * arb.pi() / 4
    need = []
    R = 200
    for m in range(-R, R + 1):
        for l in range(-R, R + 1):
            if m == 0 and l == 0:
                continue
            kh2 = (arb(al_q) * m) ** 2 + (arb(ga_q) * l) ** 2
            if not (lam_star * kh2 >= s):
                need.append((m, l))
    # outside the rectangle: kh2 >= min((alpha(R+1))^2, (gamma(R+1))^2)
    kout = min(float(al_f * (R + 1)) ** 2, float(ga_f * (R + 1)) ** 2)
    kout_arb = (arb(min(al_q, ga_q)) * (R + 1)) ** 2
    assert lam_star * kout_arb >= s, "rectangle too small"
    if verbose:
        print(f"blocks needing the finite check: {len(need)} "
              f"(|m| <= {max(abs(m) for m, l in need)}, |l| <= {max(abs(l) for m, l in need)}); "
              f"outside the rectangle kh^2 >= {kout:.0f}")
    worst = None
    allok = True
    for (m, l) in need:
        ok, pmin = certify_block(al_q * m, ga_q * l, M, lam_star)
        if not ok:
            allok = False
            print(f"   block ({m},{l}): NOT certified ({pmin})")
            continue
        if worst is None or pmin < worst[0]:
            worst = (pmin, (m, l))
    out = None
    if allok:
        Re_lo = (1 / lam_star).lower()
        Re_hi = (1 / lam_lo).upper()
        width = float((Re_hi - Re_lo) / Re_lo)
        if verbose:
            print(f"all {len(need)} blocks certified positive definite; smallest pivot >= {float(worst[0]):.3e} "
                  f"in block {worst[1]}")
            print(f"lambda_max in [{lam_lo.str(25, radius=False)}, {lam_star.upper().str(25, radius=False)}]")
            print(f"Re_E in [{Re_lo.str(25, radius=False)}, {Re_hi.str(25, radius=False)}]   relative width {width:.2e}")
        out = dict(alpha=str(alpha), gamma=str(gamma), M=M, prec=PREC, rel_gap=rel_gap,
                   critical_block=[mc, lc], n_blocks=len(need),
                   lambda_lo=lam_lo.str(30, radius=False), lambda_hi=lam_star.upper().str(30, radius=False),
                   Re_E_lo=Re_lo.str(30, radius=False), Re_E_hi=Re_hi.str(30, radius=False),
                   rel_width=width, smallest_pivot=float(worst[0]), smallest_pivot_block=list(worst[1]),
                   float_blocks={f"{m},{l}": lam for (m, l), lam in sorted(table.items(), key=lambda kv: -kv[1])[:12]},
                   trial_vector_re=[float(v.real) for v in vec], trial_vector_im=[float(v.imag) for v in vec],
                   seconds=time.time() - t0)
    if verbose:
        print(f"time {time.time() - t0:.1f} s")
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    alpha = args[0] if len(args) > 0 else "0.5"
    gamma = args[1] if len(args) > 1 else "2"
    M = int(args[2]) if len(args) > 2 else 24
    res = run(alpha, gamma, M)
    if res is None:
        sys.exit(1)
    if len(args) > 3:
        with open(args[3], "w") as f:
            json.dump(res, f, indent=1)
