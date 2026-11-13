"""Galerkin-Newton polish of a base state IN THE PROOF BASIS (floating point; nothing here is trusted).

The proof needs a small residual delta = ||F(ubar)||_{H*}.  delta is dominated by the truncation of ubar at the edge
of its band, so the cheapest way to shrink it is to solve the Galerkin equations on a slightly larger band, in the
same invariant divergence-free basis the proof uses.  The output is an exactly pseudo-invariant potential; its
quality is then measured rigorously by cap.state.residual_functional.
"""
from __future__ import annotations

import time
import numpy as np
from scipy.sparse.linalg import splu

from .ball import Ball
from .fourier import Space
from . import state as st
from .linear import Problem, _coef
from . import scale


def polish(psi0, Su0: Space, S1: Space, Re, workers=None, max_it=6, tol=1e-13, log=print):
    t0 = time.time()
    B = scale.build_basis(S1, log=log)
    scale.check_invariance(B)
    vol = S1.volume_mid
    shape = (3,) + S1.shape
    lam = st.laminar_coeffs(S1).mid
    force = st.forcing_coeffs(S1, Re).mid
    # perturbation velocity of the old state, embedded in the new band, and its coefficients in the basis
    v0 = np.zeros(shape, complex)
    sl = (slice(None), slice(S1.M - Su0.M, S1.M + Su0.M + 1), slice(S1.N - Su0.N, S1.N + Su0.N + 1), slice(S1.L - Su0.L, S1.L + Su0.L + 1))
    v0[sl] = Su0.curl(Ball.exact(psi0)).mid
    Bc = B.Bm.conj().tocsr(); BT = B.Bm.T.tocsr()
    GLlu = splu(B.GL[0].tocsc()); GHlu = splu((B.GH[0] * vol).tocsc())
    a = GLlu.solve((Bc @ v0.ravel()).real)
    log(f"   old state in the new basis: reconstruction error {np.abs(BT @ a - v0.ravel()).max():.1e}")
    k2 = S1.k2.mid.real

    def residual(a):
        u = lam + (BT @ a).reshape(shape)
        prob = Problem(Ball.exact(u), S1, Re, 0.0, 0.1, S1)
        adv = np.zeros((3,) + prob.P, complex)
        for i in range(3):
            for j in range(3):
                adv[i] += prob.ug[j] * prob.gradu[i][j]
        F = _coef(adv, S1) + u * k2[None] / Re - force
        e = vol * (Bc @ F.ravel()).real
        return e, float(np.sqrt(e @ GHlu.solve(e))), prob

    e, rn, prob = residual(a)
    hist = [rn]
    log(f"   in-band Galerkin residual (H* norm) at start: {rn:.3e}")
    A, mm = scale.galerkin_parallel(prob, B, workers=workers, log=log)
    lu, piv = scale.lu_inplace(A, log=log)
    a0 = a.copy()
    for it in range(1, max_it + 1):
        da = scale.lu_solve(lu, piv, np.asfortranarray(-e[:, None]))[:, 0]
        a = a + da
        e, rn, _ = residual(a)
        hist.append(rn)
        log(f"   chord iteration {it}: in-band residual {rn:.3e}, step |da|_H = {float(np.sqrt(da @ ((B.GH[0] * vol) @ da))):.3e}")
        if rn < tol or (it >= 2 and rn > 0.5 * hist[-2]):
            break
    d = a - a0
    dH = float(np.sqrt(d @ ((B.GH[0] * vol) @ d)))
    psi1 = S1.make_invariant((B.Psi.T @ a).reshape(shape), pseudo=True)
    log(f"   polish done: {len(hist)-1} iterations, ||u1 - u0||_H ~ {dH:.3e}  ({time.time()-t0:.0f}s)")
    return psi1, dict(history=hist, dH=dH, nb=B.nb, seconds=time.time() - t0)
