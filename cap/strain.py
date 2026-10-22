"""Rigorous upper bound for  s_minus = sup_x max(0, -lambda_min(S(x))),  S = sym grad ubar  (CAP plan v3, sec. 3).

Method (to be reviewed):
  * S(x) = sum_k S_k e^{i k.x} is a trigonometric polynomial with Ball coefficients S_k (3x3).
  * Lipschitz:  ||S(x) - S(y)||_2 <= ||S(x) - S(y)||_F <= |x - y| * Lip,  Lip = sum_k |k| ||S_k||_F  (upper bound),
    and Weyl: |lambda_min(A) - lambda_min(B)| <= ||A - B||_2.
  * For a box with centre x0 and half-diagonal r:  sup_box (-lambda_min) <= -lambda_min(S(x0)) + r * Lip.
  * S(x0) is enclosed by a Ball (exact trigonometric sum in ball arithmetic).  For a symmetric 3x3 matrix A
    known to within ||A - A~||_F <= rho elementwise-ball radius bound, -lambda_min(A) <= -lambda_min(A~) + rho;
    lambda_min(A~) of the float midpoint is computed by LAPACK, whose error is bounded by
    |lambda - lambda~| <= 64 * 3 * u * ||A~||_F  (backward stability, generous constant).
  * Branch and bound: start from a uniform box grid; boxes whose upper bound cannot exceed the current best
    certified *lower* estimate + tol are discarded; others are bisected along their longest side.
The result is an upper bound s_up (and a sampled value s_samp, for information).
"""
from __future__ import annotations

import heapq
import numpy as np

from .ball import Ball, U, INFL, ETA


def strain_coeffs(ubar: Ball, S):
    """S_k = sym(i k u_k^T) as Ball coefficients, shape (3, 3, ...band)."""
    out_mid = np.zeros((3, 3) + S.shape, complex)
    out_rad = np.zeros((3, 3) + S.shape)
    for i in range(3):
        for j in range(3):
            a = S.grad_comp(ubar[i], j)      # d_j u_i
            b = S.grad_comp(ubar[j], i)      # d_i u_j
            s = (a + b).scale_pow2(-1)
            out_mid[i, j] = s.mid
            out_rad[i, j] = s.rad
    return Ball(out_mid, out_rad)


def lipschitz_upper(Sk: Ball, S, power=1):
    """sum_k |k|^power ||S_k||_F  (upper bound): power 1 = Lipschitz constant, power 2 = bound on ||D^2 S||."""
    a = Sk.absmax()                                   # (3,3,...)
    fro = np.sqrt((a * a).sum(axis=(0, 1))) * (1 + 8 * U)
    kmag = (np.sqrt(S.k2_hi) * (1 + 4 * U)) ** power * (1 + 4 * U)
    return float((kmag * fro).sum() * (1 + 8 * U * fro.size)) + ETA


def eval_points(Sk: Ball, S, pts, chunk=64):
    """Ball enclosures of S(x) and of its three partial derivatives at points pts (P,3).
    Returns mids (P,4,3,3) and radii (P,4,3,3); index 0 = S, 1..3 = d/dx, d/dS, d/dz.
    Phase e^{i k.x}: the argument k.x carries the ky-ball radius and summation rounding; |d e^{it}/dt| = 1,
    numpy exp(1j*t) assumed accurate to 4u (|value| = 1)."""
    kxf = (S.alpha * S.m).ravel(); kzf = (S.gamma * S.l).ravel()
    kyf = S.ky.mid.real.ravel(); kyr = S.ky.rad.ravel()
    kb = [Ball.exact(kxf), Ball(kyf.astype(complex), kyr), Ball.exact(kzf)]
    Cm = Sk.mid.reshape(9, -1); Cr = Sk.rad.reshape(9, -1)
    # coefficient balls for S and i k_d S
    coefs = [Ball(Cm, Cr)]
    for d in range(3):
        t = Ball(Cm, Cr) * Ball(kb[d].mid[None], kb[d].rad[None])
        coefs.append(Ball(1j * t.mid, t.rad))
    nmodes = Cm.shape[1]
    P = pts.shape[0]
    mids = np.zeros((P, 4, 9), complex); rads = np.zeros((P, 4, 9))
    for p0 in range(0, P, chunk):
        X = pts[p0:p0 + chunk]
        arg = X[:, 0:1] * kxf[None] + X[:, 1:2] * kyf[None] + X[:, 2:3] * kzf[None]
        darg = (np.abs(X[:, 1:2]) * kyr[None]
                + 4 * U * (np.abs(X[:, 0:1] * kxf[None]) + np.abs(X[:, 1:2] * kyf[None]) + np.abs(X[:, 2:3] * kzf[None])))
        ph = np.exp(1j * arg)
        dph = (darg + 4 * U) * INFL
        for q, cb in enumerate(coefs):
            val = ph @ cb.mid.T                                                  # (chunk, 9)
            absC = np.abs(cb.mid)
            err = dph @ absC.T + np.ones_like(dph) @ cb.rad.T                   # phase error + coefficient radius
            err = err + 2 * (nmodes + 2) * U * (np.ones_like(dph) @ absC.T)    # summation rounding (gamma_n)
            mids[p0:p0 + chunk, q] = val
            rads[p0:p0 + chunk, q] = err * INFL + ETA
    return mids.reshape(P, 4, 3, 3), rads.reshape(P, 4, 3, 3)


def neg_lambda_min_upper(Am, Ar):
    """Upper bound of -lambda_min for real symmetric matrices enclosed by (Am, Ar) (P,3,3) (Am may carry tiny
    imaginary / antisymmetric parts from rounding: they are added to the enclosure radius)."""
    A = 0.5 * (Am.real + np.transpose(Am.real, (0, 2, 1)))
    rho = (np.sqrt((Ar * Ar).sum(axis=(1, 2))) + np.sqrt((Am.imag ** 2).sum(axis=(1, 2)))
           + 0.5 * np.sqrt(((Am.real - np.transpose(Am.real, (0, 2, 1))) ** 2).sum(axis=(1, 2))))
    lam = np.linalg.eigvalsh(A)[:, 0]
    fro = np.sqrt((A * A).sum(axis=(1, 2)))
    return (-lam + rho + 64 * 3 * U * fro) * INFL + ETA, -lam


def frob_upper(Am, Ar):
    return (np.sqrt((np.abs(Am) ** 2).sum(axis=(-2, -1))) + np.sqrt((Ar ** 2).sum(axis=(-2, -1)))) * INFL


def s_minus_upper(ubar: Ball, S, n0=(32, 32, 16), tol=0.02, max_evals=400000, log=print):
    """Branch and bound with the second-order box bound
        sup_box(-lambda_min) <= -lambda_min(S(x0)) + rho + sum_d h_d ||d_d S(x0)||_F + (1/2)|h|^2 Lip2,
    (x0 = box centre, h = half-widths, Lip2 = sum_k |k|^2 ||S_k||_F >= sup ||D^2 S||)."""
    Sk = strain_coeffs(ubar, S)
    Lip2 = lipschitz_upper(Sk, S, power=2)
    Lx, Ly, Lz = 2 * np.pi / S.alpha, 4.0, 2 * np.pi / S.gamma
    log(f"   strain: second-derivative bound Lip2 = {Lip2:.3e}")
    hx, hy, hz = Lx / n0[0], Ly / n0[1], Lz / n0[2]
    grid = np.stack(np.meshgrid((np.arange(n0[0]) + .5) * hx, (np.arange(n0[1]) + .5) * hy, (np.arange(n0[2]) + .5) * hz,
                                indexing="ij"), axis=-1).reshape(-1, 3)
    halves = np.tile([hx / 2, hy / 2, hz / 2], (grid.shape[0], 1))
    best = 0.0
    heap = []
    def push(c, h):
        nonlocal best
        Mm, Mr = eval_points(Sk, S, c)
        ub, samp = neg_lambda_min_upper(Mm[:, 0], Mr[:, 0])
        g = sum(h[:, d] * frob_upper(Mm[:, d + 1], Mr[:, d + 1]) for d in range(3))
        box_ub = (ub + g + 0.5 * (h * h).sum(axis=1) * Lip2) * INFL
        best = max(best, float(samp.max()))
        for bb, cc, hh in zip(box_ub, c, h):
            heapq.heappush(heap, (-float(bb), tuple(cc), tuple(hh)))
    push(grid, halves)
    n_eval = grid.shape[0]
    batch = 256
    while heap:
        if -heap[0][0] <= best + tol or n_eval > max_evals:
            break
        cs, hs = [], []
        while heap and len(cs) < batch and -heap[0][0] > best + tol:
            nb, c, h = heapq.heappop(heap)
            h = np.array(h); c = np.array(c)
            d = int(np.argmax(h / np.array([hx, hy, hz])))     # bisect the relatively longest side
            h2 = h.copy(); h2[d] /= 2
            c1 = c.copy(); c1[d] -= h2[d]; c2 = c.copy(); c2[d] += h2[d]
            cs += [c1, c2]; hs += [h2, h2]
        push(np.array(cs), np.array(hs))
        n_eval += len(cs)
    s_up = max(-heap[0][0], best) if heap else best + tol
    certified = bool(heap) and (-heap[0][0] <= best + tol)
    log(f"   strain: sampled max(-lambda_min) = {best:.6f};  upper bound s_up = {s_up:.6f}  "
        f"({n_eval} evaluations; {'converged to tol' if certified else 'STOPPED by eval budget (bound still valid)'})")
    return s_up, best, n_eval


def g_hessian_bound(ubar: Ball, S, matrix=False):
    """Rigorous Hg >= sup_x ||D^2 g(x)||_2 for g = ||S||_F^2, via g's own Fourier coefficients (ball FFT product):
    D^2 g = -sum_k k k^T g_k e^{ikx}  =>  ||D^2 g|| <= sum_k |k|^2 |g_k|."""
    from .fourier import Space as _Space
    Sk = strain_coeffs(ubar, S)
    S2 = _Space(S.alpha, S.gamma, (2 * S.M, 2 * S.N, 2 * S.L))
    P = S2.grid_sizes(factor=2)
    acc = None
    for i in range(3):
        for j in range(3):
            gij = S.to_grid(Ball(Sk.mid[i, j][None], Sk.rad[i, j][None]), P)[0]
            t = gij * gij
            acc = t if acc is None else acc + t
    gk = S2.from_grid(Ball(acc.mid[None], acc.rad[None]), S2)[0]
    a = gk.absmax()
    if matrix:
        # anisotropic: |h^T D^2 g h| <= sum_k (sum_a |k_a||h_a|)^2 |g_k| = |h|^T H |h|,  H_ab = sum_k |k_a||k_b||g_k|
        kab = [np.abs(kk.mid.real) + kk.rad for kk in S2.k]
        H = np.array([[float((kab[i] * kab[j] * a).sum()) for j in range(3)] for i in range(3)])
        return H * (1 + 8 * U * a.size) + ETA
    return float((S2.k2_hi * a).sum() * (1 + 8 * U * a.size)) + ETA


def s_minus_upper_frob(ubar: Ball, S, n0=(32, 32, 16), tol_rel=0.01, max_evals=400000, log=print):
    """Upper bound on s_minus via  |lambda_min(S)| <= sqrt(2/3) ||S||_F  (S symmetric and TRACELESS: tr S = div ubar
    = 0 exactly, ubar = U_lam + curl psi).  Branch and bound on the smooth function g(x) = ||S(x)||_F^2:
        sup_box g <= g(x0) + sum_d h_d |d_d g(x0)| + (1/2)|h|^2 Hg,
        Hg = 2 (Lip1^2 + Sup0 Lip2) >= sup ||D^2 g||   (Sup0 = sum ||S_k||_F, Lip_p = sum |k|^p ||S_k||_F),
    with g(x0) and d_d g(x0) = 2 sum_ij S_ij d_d S_ij enclosed in ball arithmetic."""
    Sk = strain_coeffs(ubar, S)
    Sup0 = lipschitz_upper(Sk, S, power=0)
    Lip1 = lipschitz_upper(Sk, S, power=1)
    Lip2 = lipschitz_upper(Sk, S, power=2)
    Hg_crude = 2 * (Lip1 * Lip1 + Sup0 * Lip2) * (1 + 1e-12)
    Hg = min(Hg_crude, g_hessian_bound(ubar, S))
    Hm = g_hessian_bound(ubar, S, matrix=True)       # anisotropic version (used in the box bound)
    Lx, Ly, Lz = 2 * np.pi / S.alpha, 4.0, 2 * np.pi / S.gamma
    log(f"   strain(Frobenius route): Sup0={Sup0:.3e} Lip1={Lip1:.3e} Lip2={Lip2:.3e}  Hessian bound Hg={Hg:.3e} (crude {Hg_crude:.3e}); diag(H)={np.diag(Hm)}")
    hx, hy, hz = Lx / n0[0], Ly / n0[1], Lz / n0[2]
    grid = np.stack(np.meshgrid((np.arange(n0[0]) + .5) * hx, (np.arange(n0[1]) + .5) * hy, (np.arange(n0[2]) + .5) * hz,
                                indexing="ij"), axis=-1).reshape(-1, 3)
    halves = np.tile([hx / 2, hy / 2, hz / 2], (grid.shape[0], 1))
    best = 0.0
    heap = []

    def push(c, h):
        nonlocal best
        Mm, Mr = eval_points(Sk, S, c)              # (P,4,3,3)
        A = Mm[:, 0].real; Ar = Mr[:, 0] + np.abs(Mm[:, 0].imag)
        absA = np.abs(A) + Ar
        g_mid = (A * A).sum(axis=(1, 2))
        g_ub = ((absA * absA).sum(axis=(1, 2))) * (1 + 32 * U)
        dg_ub = []
        for d in range(3):
            D = Mm[:, d + 1].real; Dr = Mr[:, d + 1] + np.abs(Mm[:, d + 1].imag)
            # |2 sum S_ij dS_ij| <= 2 sum (|A|+Ar)(|D|+Dr)
            dg_ub.append(2 * ((absA * (np.abs(D) + Dr)).sum(axis=(1, 2))) * (1 + 32 * U))
        quad = np.minimum(0.5 * (h * h).sum(axis=1) * Hg, 0.5 * np.einsum("pa,ab,pb->p", h, Hm, h))
        box = g_ub + sum(h[:, d] * dg_ub[d] for d in range(3)) + quad
        box = box * (1 + 16 * U)
        best = max(best, float(g_mid.max()))
        for bb, cc, hh in zip(box, c, h):
            heapq.heappush(heap, (-float(bb), tuple(cc), tuple(hh)))

    push(grid, halves)
    n_eval = grid.shape[0]
    while heap:
        if -heap[0][0] <= best * (1 + tol_rel) or n_eval > max_evals:
            break
        cs, hs = [], []
        while heap and len(cs) < 256 and -heap[0][0] > best * (1 + tol_rel):
            nb, c, h = heapq.heappop(heap)
            h = np.array(h); c = np.array(c)
            d = int(np.argmax(h * h * np.diag(Hm)))       # split the direction with the largest curvature term
            h2 = h.copy(); h2[d] /= 2
            c1 = c.copy(); c1[d] -= h2[d]; c2 = c.copy(); c2[d] += h2[d]
            cs += [c1, c2]; hs += [h2, h2]
        push(np.array(cs), np.array(hs))
        n_eval += len(cs)
    g_sup = max(-heap[0][0], best) if heap else best
    s_up = float(np.sqrt(2.0 / 3.0 * g_sup) * (1 + 8 * U))
    conv = bool(heap) and -heap[0][0] <= best * (1 + tol_rel)
    log(f"   strain(Frobenius route): sup ||S||_F^2 in [{best:.6f}, {g_sup:.6f}] -> s_minus <= sqrt(2/3 sup) = {s_up:.6f}  "
        f"({n_eval} evaluations; {'converged' if conv else 'budget stop (bound valid)'})")
    return s_up, float(np.sqrt(2.0 / 3.0 * best)), n_eval
