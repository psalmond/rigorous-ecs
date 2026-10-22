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

    def __init__(self, factory, rebuild_its=40, log=print, deflate=None, sigma=1.0):
        self.factory, self.rebuild_its, self.log = factory, rebuild_its, log
        self.Minv = None
        self.last_its = 10**9
        self.deflate, self.sigma = deflate, sigma   # near-null vector u of M (e.g. a critical mode)

    def get(self, x, p):
        if self.Minv is None or self.last_its > self.rebuild_its:
            self.Minv = None          # release the old factorisation BEFORE building the new one
            import gc; gc.collect()   # (otherwise peak memory is two preconditioners: OOM, session 25)
            M0 = self.factory(x, p)
            self.Minv = M0 if self.deflate is None else self._deflated(M0)
            self.last_its = 0
        return self.Minv

    def _deflated(self, M0):
        """Rank-one Sherman-Morrison deflation of a near-singular preconditioner.
        With r = M^-1 u (|r| >> |u| when u is near the range image of the critical mode),
        M' = M + sigma u r^T/|r| has M' r = u (1/|r| + sigma): the near-zero singular value
        is lifted to O(sigma) and M' = M on r-perp.  Inverse:
            M'^-1 z = y - sigma r (rhat . y) / (1 + sigma |r|),   y = M^-1 z."""
        u = self.deflate / np.linalg.norm(self.deflate)
        r = M0(u)
        nr = np.linalg.norm(r)
        rh = r / nr
        if nr < 10.0:
            self.log(f"      deflation skipped: |M^-1 u| = {nr:.2e} (u not near-null)")
            return M0
        self.log(f"      deflation: |M^-1 u| = {nr:.3e} (amplification of the critical direction removed)")
        sig = self.sigma

        def Minv(z):
            y = M0(z)
            return y - sig * r * np.dot(rh, y) / (1.0 + sig * nr)
        return Minv


def _solve(A, b, n, rtol, restart, maxiter, Minv):
    """GMRES with RIGHT preconditioning: solve (A M^-1) y = b, x = M^-1 y.
    GMRES then minimises (and its stopping test measures) the TRUE residual |b - A x|.
    (scipy's M= argument preconditions so that the stopping test sees the preconditioned residual;
    with a preconditioner that strongly rescales some directions this stops early with a true residual
    orders of magnitude larger -- the 'info=1' seen throughout session 25.)"""
    nit = [0]
    cb = dict(callback=lambda r: nit.__setitem__(0, nit[0] + 1), callback_type="pr_norm")
    if Minv is None:
        dx, info = gmres(A, b, rtol=rtol, restart=restart, maxiter=maxiter, **cb)
        return dx, info, nit[0]
    AP = LinearOperator((n, n), matvec=lambda y: A @ Minv(y), dtype=float)
    y, info = gmres(AP, b, rtol=rtol, restart=restart, maxiter=maxiter, **cb)
    return Minv(y), info, nit[0]


def newton_fixed(G, J, x, p, tol=1e-11, maxit=25, rtol=1e-8, restart=300, maxiter=3, log=print, save=None, pcache=None,
                 forcing=None, stall=None):
    """Damped Newton-Krylov at fixed parameter.
    forcing: inexact-Newton forcing term (linear rtol = max(rtol, forcing)).
    stall:   stop (returning converged=True) once |G| < stall and an iteration fails to reduce |G| by 2x:
             the round-off floor of the residual evaluation has been reached."""
    n = x.size
    gprev = None
    for it in range(maxit):
        g = G(x, p)
        gn = rms(g)
        log(f"    newton p={p:.6g} it={it} |G|={gn:.3e}")
        if gn < tol:
            return x, True
        if stall is not None and gprev is not None and gn < stall and gn > 0.5 * gprev:
            log(f"      round-off floor reached (|G| {gprev:.2e} -> {gn:.2e}); accepting")
            return x, True
        gprev = gn
        A = LinearOperator((n, n), matvec=lambda v: J(x, p, v), dtype=float)
        Minv = None
        Minv = None if pcache is None else pcache.get(x, p)
        dx, info, its = _solve(A, -g, n, rtol if forcing is None else max(rtol, forcing), restart, maxiter, Minv)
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


def tangent(J, Gp, x, p, prev=None, rtol=1e-9, restart=300, maxiter=3, pcache=None):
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


def arclength(G, J, Gp, x, p, tx, tp, ds, tol=1e-10, maxit=12, rtol=1e-8, restart=300, maxiter=3, log=print, pcache=None,
              x_pred=None, p_pred=None, coarse=False, forcing=None):
    """Predictor (along tangent, or a supplied higher-order predictor x_pred/p_pred) + Newton corrector
    on the bordered system; the constraint plane passes through the predictor with normal (tx, tp).
    Tangent (tx, tp) is a unit vector in the scaled norm (x/sqrt(n), p).

    coarse=True: two-level (Nicolaides) deflation of the near-kernel k = (-M^-1 gp, 1) of the bordered
    system.  At a symmetry-breaking pitchfork with tangent ~ (phi, 0), k (the direction along the
    symmetric branch) is an O(delta) near-null vector of the bordered Jacobian, and the preconditioned
    GMRES drifts along it.  We solve  (I - Pi) A P y = (I - Pi) b,  Pi = c c^T/|c|^2, c = A k, and set
    z = P y + beta k with beta = c^T (b - A P y)/|c|^2, so that  b - A z = (I - Pi)(b - A P y)."""
    n = x.size
    xp_ = x + ds * tx * np.sqrt(n) if x_pred is None else x_pred.copy()
    pp_ = p + ds * tp if p_pred is None else p_pred
    xc, pc = xp_.copy(), pp_
    gprev = None
    for it in range(maxit):
        g = G(xc, pc)
        arc = np.dot(xc - xp_, tx) / np.sqrt(n) + (pc - pp_) * tp
        gn = rms(g)
        if gn < tol and abs(arc) < tol:
            return xc, pc, True, it
        # stall acceptance: within the 10*tol band and not halving -> Krylov is stuck in the non-normal
        # slow directions (session 25 diagnosis); further iterations only waste time
        if gprev is not None and gn < 10 * tol and gn > 0.5 * gprev and abs(arc) < 10 * tol:
            log(f"      arclength stall-accept at |G|={gn:.2e} (prev {gprev:.2e})")
            return xc, pc, True, it
        gprev = gn
        gp = Gp(xc, pc)

        def mv(z):
            v, dq = z[:n], z[n]
            return np.concatenate([J(xc, pc, v) + dq * gp, [np.dot(v, tx) / np.sqrt(n) + dq * tp]])

        A = LinearOperator((n + 1, n + 1), matvec=mv, dtype=float)
        Minv = None
        Mx = None
        if pcache is not None:
            Mx = pcache.get(xc, pc)
            # Bordering algorithm (Keller; Govaerts): exact inverse of the bordered preconditioner
            #   B = [[M, gp], [tx^T/sqrt(n), tp]]  via its Schur complement.  Unlike diag(M^-1, 1) this stays
            #   well conditioned at a bifurcation point, where M (~J) is singular along the critical mode
            #   but the arclength row controls that direction.
            #   Caveat: if M is block-diagonal in a symmetry index (here kx) and gp, tx live in different
            #   blocks, the Schur complement s_ vanishes identically and B is singular; then fall back to
            #   diag(M^-1, 1) (first step off a symmetry-breaking pitchfork, tp = 0).
            w_ = Mx(gp)
            s_ = tp - np.dot(tx, w_) / np.sqrt(n)
            if abs(s_) > 1e-8 * (1.0 + np.linalg.norm(w_) / np.sqrt(n)):
                def Minv(z, Mx=Mx, w_=w_, s_=s_):
                    y0 = Mx(z[:n])
                    zz = (z[n] - np.dot(tx, y0) / np.sqrt(n)) / s_
                    return np.concatenate([y0 - w_ * zz, [zz]])
                kind = "bordered"
            else:
                def Minv(z, Mx=Mx):
                    return np.concatenate([Mx(z[:n]), z[n:]])
                kind = "diag"
        b = -np.concatenate([g, [arc]])
        rt = rtol if forcing is None else max(rtol, forcing)
        if coarse and Minv is not None:
            kvec = np.concatenate([-Mx(gp), [1.0]])
            c = A @ kvec
            cc = np.dot(c, c)

            def Bop(v):
                w = A @ Minv(v)
                return w - c * (np.dot(c, w) / cc)
            Bl = LinearOperator((n + 1, n + 1), matvec=Bop, dtype=float)
            y, info, its = _solve(Bl, b - c * (np.dot(c, b) / cc), n + 1, rt, restart, maxiter, None)
            Py = Minv(y)
            r = b - A @ Py
            beta = np.dot(c, r) / cc
            dz = Py + beta * kvec
            kind += f"+coarse beta={beta:+.2e} |Ak|/|k|={np.sqrt(cc)/np.linalg.norm(kvec):.1e}"
        else:
            dz, info, its = _solve(A, b, n + 1, rt, restart, maxiter, Minv)
        lres = np.linalg.norm(A @ dz - b) / np.linalg.norm(b)
        log(f"      arclength corr it={it} p={pc:.7f} |G|={gn:.2e} arc={arc:+.1e} gmres its={its} info={info} "
            f"true rel res={lres:.1e}" + ("" if pcache is None else f" ({kind})"))
        if pcache is not None:
            pcache.last_its = its
        # damped update (backtracking on |G|): guards against the oscillation seen when the predictor
        # lands far from a strongly curved branch (session 25, Re ~ 216)
        lam = 1.0
        for _ in range(6):
            if rms(G(xc + lam * dz[:n], pc + lam * dz[n])) < gn * (1 - 1e-4 * lam):
                break
            lam *= 0.5
        if lam < 1.0:
            log(f"      arclength damped step {lam:.3g}")
        if lam < 0.1:   # predictor outside the Newton basin (e.g. beyond a fold): fail fast, let the caller cut ds
            log("      arclength: step too damped; failing fast")
            return xc, pc, False, it
        xc = xc + lam * dz[:n]
        pc = pc + lam * dz[n]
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
