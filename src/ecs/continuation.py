"""Generic Newton-Krylov and pseudo-arclength continuation for G(x, p) = 0.

The user supplies callables
    G(x, p)        -> residual vector
    J(x, p, v)     -> dG/dx(x, p) v
    Gp(x, p)       -> dG/dp(x, p)
Norms are rms (|x|/sqrt(n)) so that the parameter and the state are on
comparable scales in the arclength constraint.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres


def rms(v):
    return np.linalg.norm(v) / np.sqrt(v.size)


class PrecondCache:
    """Holds a preconditioner built at some state; rebuilt when GMRES gets slow."""

    def __init__(self, factory, rebuild_its=40, log=print):
        self.factory, self.rebuild_its, self.log = factory, rebuild_its, log
        self.Minv = None
        self.last_its = 10**9

    def get(self, x, p):
        if self.Minv is None or self.last_its > self.rebuild_its:
            self.Minv = self.factory(x, p)
        return self.Minv


def _solve(A, b, n, rtol, restart, maxiter, Minv):
    nit = [0]
    M = None if Minv is None else LinearOperator((n, n), matvec=Minv, dtype=float)
    dx, info = gmres(A, b, rtol=rtol, restart=restart, maxiter=maxiter, M=M,
                     callback=lambda r: nit.__setitem__(0, nit[0] + 1), callback_type="pr_norm")
    return dx, info, nit[0]


def newton_fixed(G, J, x, p, tol=1e-11, maxit=25, rtol=1e-8, restart=800, maxiter=1, log=print, save=None, pcache=None):
    n = x.size
    for it in range(maxit):
        g = G(x, p)
        gn = rms(g)
        log(f"    newton p={p:.6g} it={it} |G|={gn:.3e}")
        if gn < tol:
            return x, True
        A = LinearOperator((n, n), matvec=lambda v: J(x, p, v), dtype=float)
        Minv = None if pcache is None else pcache.get(x, p)
        dx, info, its = _solve(A, -g, n, rtol, restart, maxiter, Minv)
        if pcache is not None:
            pcache.last_its = its
        nit = [its]
        lin_res = np.linalg.norm(A @ dx + g) / np.linalg.norm(g)
        log(f"      gmres its={nit[0]} info={info} achieved rel res={lin_res:.1e}")
        lam = 1.0
        for _ in range(10):
            xt = x + lam * dx
            if rms(G(xt, p)) < gn * (1 - 1e-4 * lam):
                break
            lam *= 0.5
        x = xt
        if save is not None:
            np.save(save, x)
        log(f"      step={lam:.3g}")
        if lam < 1e-3:
            return x, False
    return x, rms(G(x, p)) < tol


def tangent(J, Gp, x, p, prev=None, rtol=1e-9, restart=800, maxiter=1, pcache=None):
    n = x.size
    A = LinearOperator((n, n), matvec=lambda v: J(x, p, v), dtype=float)
    Minv = None if pcache is None else pcache.get(x, p)
    dxdp, _, its = _solve(A, -Gp(x, p), n, rtol, restart, maxiter, Minv)
    t = np.concatenate([dxdp / np.sqrt(n), [1.0]])
    t /= np.linalg.norm(t)
    tx, tp = t[:n], t[n]
    if prev is not None and np.dot(tx, prev[0]) + tp * prev[1] < 0:
        tx, tp = -tx, -tp
    return tx, tp


def arclength(G, J, Gp, x, p, tx, tp, ds, tol=1e-10, maxit=12, rtol=1e-8, restart=800, maxiter=1, log=print, pcache=None):
    """Predictor (along tangent) + Newton corrector on the bordered system.
    Tangent (tx, tp) is a unit vector in the scaled norm (x/sqrt(n), p)."""
    n = x.size
    xp_ = x + ds * tx * np.sqrt(n)
    pp_ = p + ds * tp
    xc, pc = xp_.copy(), pp_
    for it in range(maxit):
        g = G(xc, pc)
        arc = np.dot(xc - xp_, tx) / np.sqrt(n) + (pc - pp_) * tp
        gn = rms(g)
        if gn < tol and abs(arc) < tol:
            return xc, pc, True, it
        gp = Gp(xc, pc)

        def mv(z):
            v, dq = z[:n], z[n]
            return np.concatenate([J(xc, pc, v) + dq * gp, [np.dot(v, tx) / np.sqrt(n) + dq * tp]])

        A = LinearOperator((n + 1, n + 1), matvec=mv, dtype=float)
        Minv = None
        if pcache is not None:
            Mx = pcache.get(xc, pc)

            def Minv(z, Mx=Mx):
                return np.concatenate([Mx(z[:n]), z[n:]])
        dz, _, its = _solve(A, -np.concatenate([g, [arc]]), n + 1, rtol, restart, maxiter, Minv)
        if pcache is not None:
            pcache.last_its = its
        xc = xc + dz[:n]
        pc = pc + dz[n]
    ok = rms(G(xc, pc)) < 10 * tol
    return xc, pc, ok, maxit


def continue_branch(G, J, Gp, x0, p0, ds0, nsteps, stop=None, ds_min=1e-4, ds_max=None, log=print, callback=None, pcache=None):
    """Adaptive pseudo-arclength continuation.  Returns list of (p, x)."""
    ds_max = ds_max or 8 * abs(ds0)
    x, p = x0, p0
    t = tangent(J, Gp, x, p, pcache=pcache)
    if np.sign(t[1]) != np.sign(ds0) and t[1] != 0:
        t = (-t[0], -t[1])
    ds = abs(ds0)
    branch = [(p, x.copy())]
    for k in range(nsteps):
        xn, pn, ok, its = arclength(G, J, Gp, x, p, t[0], t[1], ds, pcache=pcache)
        if not ok:
            ds *= 0.5
            log(f"  step {k}: corrector failed, ds -> {ds:.3g}")
            if ds < ds_min:
                log("  ds below minimum; stopping")
                break
            continue
        tn = tangent(J, Gp, xn, pn, prev=t, pcache=pcache)
        x, p, t = xn, pn, tn
        branch.append((p, x.copy()))
        log(f"  step {k}: p={p:.6f}  tangent_p={t[1]:+.3e}  ds={ds:.3g}  corrector its={its}")
        if callback is not None:
            callback(p, x, t)
        if its <= 3:
            ds = min(ds * 1.5, ds_max)
        if stop is not None and stop(p, x):
            break
    return branch
