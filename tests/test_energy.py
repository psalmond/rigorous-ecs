"""Checks of energy/energy_stability.py that do not use its own formulas (step A1).

T1  random divergence-free free-slip field in a block (a, b), a != 0 and b != 0: the three
    quadratic forms by Gauss-Legendre quadrature in y against the matrix coordinates;
    divergence and wall conditions tested pointwise.                         (criterion E5)
T2  the critical trial vector of the box alpha = 0.5, gamma = 2, same comparison.
T3  LDL certificate: must fail when lambda* is below lambda_max, and must fail on a matrix
    with one slightly negative eigenvalue; must pass on a positive definite one.
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "energy"))
import energy_stability as es
from flint import arb, ctx, fmpq

ctx.prec = 256
SQ2 = np.sqrt(2.0)


def field_from_amplitudes(a, b, amp, M, y):
    """amp = (p_0, p_1, q_1, ..., p_M, q_M), L2-orthonormal amplitudes. Returns u, v, w, and y-derivatives."""
    kh = np.hypot(a, b)
    th = np.pi * (y + 1) / 2
    u = np.zeros_like(y, dtype=complex); v = u.copy(); w = u.copy()
    du = u.copy(); dv = u.copy(); dw = u.copy()
    # layer 0: (U0, W0) = p0 (b, -a)/kh, u0 = U0/sqrt2
    p0 = amp[0]
    u += p0 * b / kh / SQ2
    w += -p0 * a / kh / SQ2
    for n in range(1, M + 1):
        p, q = amp[2 * n - 1], amp[2 * n]
        c = n * np.pi / 2
        kap = np.sqrt(kh ** 2 + c ** 2)
        un = (b * p - a * c * q / kap) / kh
        vt = kh * q / kap
        wn = (-a * p - b * c * q / kap) / kh
        vn = 1j * vt
        u += un * np.cos(n * th); du += -un * c * np.sin(n * th)
        w += wn * np.cos(n * th); dw += -wn * c * np.sin(n * th)
        v += vn * np.sin(n * th); dv += vn * c * np.cos(n * th)
    return u, v, w, du, dv, dw


def forms_by_quadrature(a, b, amp, M, nq=400):
    y, wq = np.polynomial.legendre.leggauss(nq)
    u, v, w, du, dv, dw = field_from_amplitudes(a, b, amp, M, y)
    div = 1j * a * u + dv + 1j * b * w
    Up = SQ2 * np.pi / 2 * np.cos(np.pi * y / 2)
    form = np.sum(wq * Up * np.real(u * np.conj(v)))
    l2 = np.sum(wq * (abs(u) ** 2 + abs(v) ** 2 + abs(w) ** 2))
    kh2 = a * a + b * b
    grad = np.sum(wq * (kh2 * (abs(u) ** 2 + abs(v) ** 2 + abs(w) ** 2) + abs(du) ** 2 + abs(dv) ** 2 + abs(dw) ** 2))
    # wall conditions at y = +-1
    yw = np.array([-1.0, 1.0])
    uw, vw, ww, duw, dvw, dww = field_from_amplitudes(a, b, amp, M, yw)
    wall = max(abs(vw).max(), abs(duw).max(), abs(dww).max())
    return form, l2, grad, abs(div).max(), wall


def forms_by_matrix(a, b, amp, M):
    kh = np.hypot(a, b)
    kap = np.empty(2 * M + 1)
    kap[0] = kh
    for n in range(1, M + 1):
        kap[2 * n - 1] = kap[2 * n] = np.sqrt(kh ** 2 + (n * np.pi / 2) ** 2)
    g = kap * amp
    Yn = es.block_float(a, b, M)
    form = np.real(np.conj(g) @ (1j * Yn) @ g)
    return form, np.sum(abs(amp) ** 2), np.sum(abs(g) ** 2)


def T1():
    rng = np.random.default_rng(20261119)
    worst = 0.0
    for (a, b) in [(0.5, 2.0), (1.5, -2.0), (-1.0, 4.0), (2.0, 0.0), (0.0, 2.0), (0.5, 0.5)]:
        M = 6
        amp = rng.standard_normal(2 * M + 1) + 1j * rng.standard_normal(2 * M + 1)
        fq, l2q, gq, div, wall = forms_by_quadrature(a, b, amp, M)
        fm, l2m, gm = forms_by_matrix(a, b, amp, M)
        err = max(abs(fq - fm) / abs(gq), abs(l2q - l2m) / l2m, abs(gq - gm) / gm)
        worst = max(worst, err, div, wall)
        print(f"T1 block ({a:4.1f},{b:4.1f}): form {fq:+.12f} / {fm:+.12f}  L2 {l2q:.10f} / {l2m:.10f}  "
              f"grad {gq:.9f} / {gm:.9f}  div {div:.1e}  wall {wall:.1e}")
    assert worst < 1e-11, worst
    print("T1 PASS   worst discrepancy %.2e" % worst)


def T2():
    res = json.load(open(os.path.join(os.path.dirname(__file__), "..", "results", "energy_stability", "box_a0.5_g2.json")))
    M = res["M"]
    g = np.array(res["trial_vector_re"]) + 1j * np.array(res["trial_vector_im"])
    m, l = res["critical_block"]
    a, b = 0.5 * m, 2.0 * l
    kh = np.hypot(a, b)
    kap = np.empty(2 * M + 1); kap[0] = kh
    for n in range(1, M + 1):
        kap[2 * n - 1] = kap[2 * n] = np.sqrt(kh ** 2 + (n * np.pi / 2) ** 2)
    amp = np.conj(g / kap)            # conjugate: the vector that maximises MINUS the form
    fq, l2q, gq, div, wall = forms_by_quadrature(a, b, amp, M, nq=600)
    lam_q = -fq / gq
    lam_lo, lam_hi = float(res["lambda_lo"]), float(res["lambda_hi"])
    print(f"T2 quadrature Rayleigh quotient {lam_q:.15f}; certified enclosure [{lam_lo:.15f}, {lam_hi:.15f}]; "
          f"1/lambda = {1/lam_q:.12f}; div {div:.1e}; wall {wall:.1e}")
    assert abs(lam_q - lam_lo) / lam_lo < 1e-8 and div < 1e-12 and wall < 1e-12
    print("T2 PASS   relative difference %.2e" % (abs(lam_q - lam_lo) / lam_lo))


def T3():
    a, b, M = fmpq(0), fmpq(2), 24
    lam_f, vec = es.block_lmax_float(0.0, 2.0, M)
    ok_hi, _ = es.certify_block(a, b, M, arb(lam_f) * (1 + arb(fmpq(1, 10 ** 10))))
    ok_lo, _ = es.certify_block(a, b, M, arb(lam_f) * (1 - arb(fmpq(1, 10 ** 10))))
    print("T3 certificate at lambda_f(1+1e-10):", ok_hi, "  at lambda_f(1-1e-10):", ok_lo)
    assert ok_hi and not ok_lo
    rng = np.random.default_rng(1)
    Q, _ = np.linalg.qr(rng.standard_normal((30, 30)))
    for eps, expect in [(1e-9, True), (-1e-9, False)]:
        ev = np.linspace(1, 2, 30); ev[7] = eps
        A = (Q * ev) @ Q.T
        A = 0.5 * (A + A.T)
        T = [[arb(float(A[i, j])) for j in range(30)] for i in range(30)]
        ok, _ = es.ldl_positive(T)
        print(f"T3 random symmetric matrix with one eigenvalue {eps:+.0e}: certified = {ok}")
        assert ok == expect
    print("T3 PASS")


if __name__ == "__main__":
    T1(); T2(); T3()
    print("ALL PASS")
