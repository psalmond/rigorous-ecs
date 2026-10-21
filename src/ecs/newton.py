"""Newton-Krylov for steady states, pseudo-arclength continuation in Re, and
leading eigenvalues of the linearisation, for a spectral solver object W
(see ecs.waleffe.Waleffe).

Formulation (Stokes preconditioning, Tuckerman 1989)
-----------------------------------------------------
Steady residual  R(u) = N(u) + L u + f,   L = -|k|^2/Re (diagonal),
preconditioned   G(u) = L^{-1} R(u) = u + L^{-1}(N(u) + f).
dG = I + L^{-1} dN is identity plus a compact operator, so GMRES converges
in few iterations at moderate Re.

Unknowns are real physical-space vectors x.  We set u = P x with P the
projection onto the solution space (dealiased, symmetric, div-free), and use
G(x) = x + L^{-1}(N(Px) + Pf).  Components of x outside the solution space
satisfy G = identity there and are driven to zero, so no explicit reduced
coordinates are needed at this (floating-point) stage.
"""

from __future__ import annotations

import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs, gmres


def _Linv(W):
    return -W.Re * W.K2inv


def G_of(W, x):
    uh = W.project(W.from_vec(x))
    g = W.from_vec(x) + _Linv(W)[None] * (W.nonlin(uh) + W.project(W.fh))
    return W.phys(g).ravel()


def dG_of(W, x, v):
    uh = W.project(W.from_vec(x))
    vh = W.from_vec(v)
    g = vh + _Linv(W)[None] * W.dnonlin(uh, W.project(vh))
    return W.phys(g).ravel()


def dG_dRe(W, x):
    """Derivative of G with respect to Re (G = x + (-Re/K2)(N + f(Re)), f ~ 1/Re)."""
    uh = W.project(W.from_vec(x))
    # d/dRe [ -Re/K2 * N ] = -N/K2 ;  -Re/K2 * f(Re) is Re-independent (f ~ 1/Re)
    g = -W.K2inv[None] * W.nonlin(uh)
    return W.phys(g).ravel()


def true_residual(W, x):
    """rms of the unpreconditioned steady residual R(u), relative to rms of u."""
    uh = W.project(W.from_vec(x))
    r = W.rhs(uh)
    return W.norm(r) / W.norm(uh), W.norm(r)


def newton(W, x0, tol=1e-11, maxit=25, gmres_rtol=1e-4, restart=80, maxiter_gmres=6, log=print):
    """Newton-Krylov with backtracking.  Returns (x, info)."""
    x = W.phys(W.project(W.from_vec(x0))).ravel()
    n = x.size
    hist = []
    for it in range(maxit):
        g = G_of(W, x)
        gn = np.linalg.norm(g) / np.sqrt(n)
        rel, rabs = true_residual(W, x)
        hist.append((it, gn, rel))
        log(f"  newton it={it:2d}  |G|={gn:.3e}  |R|/|u|={rel:.3e}")
        if gn < tol:
            return x, dict(converged=True, it=it, hist=hist)
        A = LinearOperator((n, n), matvec=lambda v: dG_of(W, x, v), dtype=float)
        t0 = time.time()
        dx, info = gmres(A, -g, rtol=gmres_rtol, restart=restart, maxiter=maxiter_gmres)
        lam = 1.0
        for _ in range(8):
            xt = x + lam * dx
            if np.linalg.norm(G_of(W, xt)) / np.sqrt(n) < gn * (1 - 1e-4 * lam):
                break
            lam *= 0.5
        x = xt
        log(f"           gmres info={info} ({time.time() - t0:.1f}s)  step={lam:.3g}  |dx|={lam * np.linalg.norm(dx) / np.sqrt(n):.3e}")
        if lam < 1e-2:
            return x, dict(converged=False, it=it, hist=hist, reason="line search failed")
    g = G_of(W, x)
    return x, dict(converged=np.linalg.norm(g) / np.sqrt(n) < tol, it=maxit, hist=hist)


def arclength_step(W, x, Re, tx, tRe, ds, tol=1e-10, maxit=15, gmres_rtol=1e-6, restart=100, log=print):
    """One pseudo-arclength predictor-corrector step.  (tx, tRe) is the unit
    tangent (in the scaled norm |x|^2/n + tRe^2).  Returns (x, Re, ok)."""
    n = x.size
    xp = x + ds * tx * np.sqrt(n)
    Rp = Re + ds * tRe
    xc, Rc = xp.copy(), Rp
    for it in range(maxit):
        W.set_Re(Rc)
        g = G_of(W, xc)
        arc = np.dot(xc - xp, tx) / np.sqrt(n) + (Rc - Rp) * tRe
        gn = np.linalg.norm(g) / np.sqrt(n)
        if gn < tol and abs(arc) < tol:
            return xc, Rc, True
        dGdR = dG_dRe(W, xc)

        def mv(z):
            v, dr = z[:n], z[n]
            top = dG_of(W, xc, v) + dr * dGdR
            bot = np.dot(v, tx) / np.sqrt(n) + dr * tRe
            return np.concatenate([top, [bot]])

        A = LinearOperator((n + 1, n + 1), matvec=mv, dtype=float)
        rhs = -np.concatenate([g, [arc]])
        dz, info = gmres(A, rhs, rtol=gmres_rtol, restart=restart, maxiter=8)
        xc = xc + dz[:n]
        Rc = Rc + dz[n]
    W.set_Re(Rc)
    g = G_of(W, xc)
    return xc, Rc, np.linalg.norm(g) / np.sqrt(n) < 10 * tol


def tangent(W, x, Re, prev=None, gmres_rtol=1e-8):
    """Unit tangent to the branch G(x, Re) = 0 (scaled norm)."""
    n = x.size
    W.set_Re(Re)
    dGdR = dG_dRe(W, x)
    A = LinearOperator((n, n), matvec=lambda v: dG_of(W, x, v), dtype=float)
    dxdR, _ = gmres(A, -dGdR, rtol=gmres_rtol, restart=120, maxiter=10)
    t = np.concatenate([dxdR / np.sqrt(n), [1.0]])
    t /= np.linalg.norm(t)
    tx, tRe = t[:n], t[n]
    if prev is not None and (np.dot(tx, prev[0]) + tRe * prev[1]) < 0:
        tx, tRe = -tx, -tRe
    return tx, tRe


def eigs_timestepper(W, x, k=6, T=4.0, dt=0.02, kx_abs=None, tol=1e-8, seed=0, return_vecs=False):
    """Rightmost eigenvalues of the linearisation at u = P x, computed as
    lambda = log(mu)/T from the largest-modulus eigenvalues mu of the
    linearised CNAB2 time-T map (stiff modes are crushed, so Arnoldi is
    robust).  If kx_abs is given, perturbations are restricted to |kx| = kx_abs
    (exact decoupling when the base state is x-independent).

    Returns a list of (lambda, residual) sorted by decreasing Re(lambda), with
    residual = |A_T v - mu v| / |v| for the computed pair (A_T = time-T map).
    """
    n = x.size
    uh0 = W.project(W.from_vec(x))
    Lop = -W.K2 / W.Re
    a = (1 + 0.5 * dt * Lop) / (1 - 0.5 * dt * Lop)
    b = dt / (1 - 0.5 * dt * Lop)
    if kx_abs is None:
        sel = np.ones_like(W.KX, dtype=bool)
    else:
        sel = np.isclose(np.abs(W.KX), kx_abs)
    nsteps = int(round(T / dt))

    def Pe(vh):
        return W.project(vh * sel[None])

    def flow(v):
        vh = Pe(W.from_vec(v))
        Dm = None
        for s in range(nsteps):
            D0 = W.dnonlin(uh0, vh)
            ex = D0 if Dm is None else 1.5 * D0 - 0.5 * Dm
            vh = Pe(a * vh + b * ex)
            Dm = D0
        return W.phys(vh).ravel()

    A = LinearOperator((n, n), matvec=flow, dtype=float)
    rng = np.random.default_rng(seed)
    v0 = W.phys(Pe(W.from_vec(rng.standard_normal(n)))).ravel()
    mus, vecs = eigs(A, k=k, which="LM", tol=tol, v0=v0, maxiter=5000)
    def Aop(v):  # generator A = P(dN + L) applied to a (real) vector
        vh = Pe(W.from_vec(v))
        return W.phys(Pe(W.dnonlin(uh0, vh) + Lop[None] * vh)).ravel()

    out = []
    for j in range(len(mus)):
        v = vecs[:, j]
        Av = flow(v.real) + 1j * flow(v.imag)
        res = np.linalg.norm(Av - mus[j] * v) / np.linalg.norm(v)
        lam_T = np.log(mus[j]) / T
        # Rayleigh quotient with the generator resolves the 2*pi/T ambiguity of Im(lambda)
        Gv = Aop(v.real) + 1j * Aop(v.imag)
        rq = np.vdot(v, Gv) / np.vdot(v, v)
        k_shift = np.round((rq.imag - lam_T.imag) / (2 * np.pi / T))
        lam = lam_T.real + 1j * (lam_T.imag + k_shift * 2 * np.pi / T)
        out.append((lam, res, v) if return_vecs else (lam, res))
    out.sort(key=lambda t: -t[0].real)
    return out


def leading_eigs(W, x, k=8, tol=1e-9):
    """Rightmost eigenvalues of A = P (dN(u) + L) P on the solution space.

    Vectors outside the solution space are mapped to 0 (eigenvalue 0), so
    eigenvalues with Re > 0 are genuine; zeros must be checked by projecting
    the eigenvector.
    """
    n = x.size
    uh = W.project(W.from_vec(x))
    Lop = -W.K2 / W.Re

    def mv(v):
        vh = W.project(W.from_vec(v))
        return W.phys(W.dnonlin(uh, vh) + Lop[None] * vh).ravel()

    A = LinearOperator((n, n), matvec=mv, dtype=float)
    vals, vecs = eigs(A, k=k, which="LR", tol=tol, maxiter=20000)
    out = []
    for j in np.argsort(-vals.real):
        vh = W.from_vec(vecs[:, j].real) + 1j * W.from_vec(vecs[:, j].imag)
        inside = W.norm(W.project(W.from_vec(vecs[:, j].real))) + W.norm(W.project(W.from_vec(vecs[:, j].imag)))
        total = np.linalg.norm(vecs[:, j]) / np.sqrt(n)
        out.append((vals[j], inside / max(total, 1e-300)))
    return out
