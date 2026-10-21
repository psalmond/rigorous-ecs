"""Time-stepper Newton-Krylov (Viswanath 2007; Channelflow style) for equilibria.

Equilibria are fixed points of the time-T flow map phi_T.  We solve
    G(x) = phi_T(P x) - x = 0
with GMRES on J v = dphi_T(Px) P v - v (finite-difference directional
derivative of the flow map).  The eigenvalues of J are exp(T lambda) - 1:
stiff modes cluster at -1 and only the few slow modes need resolving, so
GMRES converges in tens of iterations, independently of resolution.

A hookstep/trust-region is approximated by backtracking on |G| plus a cap on
the step size (relative to |x|).
"""

from __future__ import annotations

import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres


def rms(v):
    return np.linalg.norm(v) / np.sqrt(v.size)


class TSMap:
    def __init__(self, W, T=4.0, dt=0.02):
        self.W, self.T, self.dt = W, T, dt
        self.nsteps = int(round(T / dt))

    def flow(self, x):
        W = self.W
        uh = W.project(W.from_vec(x))
        uh, _ = W.step(uh, self.dt, self.nsteps)
        return W.to_vec(uh)

    def G(self, x):
        return self.flow(x) - x

    def J(self, x, v, fx=None, eps_rel=1e-7):
        nv = rms(v)
        if nv == 0:
            return np.zeros_like(v)
        d = eps_rel * max(rms(x), 1e-3) / nv
        f0 = self.flow(x) if fx is None else fx
        return (self.flow(x + d * v) - f0) / d - v


def newton_ts(M, x0, tol=1e-10, maxit=30, rtol=1e-3, restart=60, maxiter=3, max_step=0.1, log=print, save=None):
    """Damped Newton on G = phi_T - I.  max_step caps |dx|/|x| (trust-region-like)."""
    W = M.W
    x = W.to_vec(W.project(W.from_vec(x0)))
    n = x.size
    for it in range(maxit):
        fx = M.flow(x)
        g = fx - x
        gn = rms(g) / max(rms(x), 1e-12)
        log(f"  ts-newton it={it:2d}  |G|/|x|={gn:.3e}")
        if gn < tol:
            return x, True
        A = LinearOperator((n, n), matvec=lambda v: M.J(x, v, fx), dtype=float)
        t0 = time.time()
        nit = [0]
        dx, info = gmres(A, -g, rtol=rtol, restart=restart, maxiter=maxiter,
                         callback=lambda r: nit.__setitem__(0, nit[0] + 1), callback_type="pr_norm")
        s = rms(dx) / max(rms(x), 1e-12)
        lam = min(1.0, max_step / s) if s > 0 else 1.0
        for _ in range(8):
            xt = x + lam * dx
            if rms(M.G(xt)) / max(rms(xt), 1e-12) < gn:
                break
            lam *= 0.5
        x = xt
        if save is not None:
            np.save(save, x)
        log(f"            gmres its={nit[0]} info={info} ({time.time() - t0:.1f}s) step={lam:.3g} |dx|/|x|={lam * s:.2e}")
        if lam < 1e-3:
            return x, False
    fx = M.flow(x)
    return x, rms(fx - x) / rms(x) < tol
