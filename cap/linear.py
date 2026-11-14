"""Verified bound on ||L^{-1}||_{H* -> H} by coercive shift + finite-rank correction (CAP plan v3, section 4).

Notation:  L_mu = L + mu iota Pi_N,  c = 1/Re - s_minus/K_N^2 (coercivity, needs mu >= s_minus),
  Phi = basis (phi_1..phi_N) of V_N (L2 Gram G_Phi),  x_j = L_mu^{-1} iota phi_j,  y_j = L_mu^{-*} iota phi_j,
  C_ij = (phi_i, x_j)_{L2},  K = (G_Phi - mu C)^{-1}.
  L^{-1} = L_mu^{-1} + mu X K Y^T   =>   C_L <= 1/c + mu * [ ||R_X K R_Y^T|| + ||R_X K|| |eta| + |eps| (||K R_Y^T|| + ||K|| |eta|) ]
  with Gram_H(x~) = R_X^T R_X, Gram_H(y~) = R_Y^T R_Y, eps_j >= ||x_j - x~_j||_H, eta_j >= ||y_j - y~_j||_H.
Numerical columns x~_j, y~_j come from a dense Galerkin solve in an invariant basis of a "solve band";
their errors are certified a posteriori:  ||x_j - x~_j||_H <= ||iota phi_j - L_mu x~_j||_{H*} / c.
Rigorous matrix work uses python-flint arb_mat.  2-norms are bounded by Frobenius norms (safe, possibly loose).
"""
from __future__ import annotations

import numpy as np
from flint import arb, arb_mat, ctx

from .ball import Ball, U, INFL, ETA
from .fourier import Space, embed


# ------------------------------------------------------------------ float operators (for the numerical solves)
def _phys(c, S: Space, P):
    A = np.zeros(c.shape[:-3] + tuple(P), complex)
    A[..., S.m % P[0], S.n % P[1], S.l % P[2]] = c
    return np.fft.ifftn(A, axes=(-3, -2, -1)) * np.prod(P)


def _coef(A, S: Space):
    P = A.shape[-3:]
    B = np.fft.fftn(A, axes=(-3, -2, -1)) / np.prod(P)
    return B[..., S.m % P[0], S.n % P[1], S.l % P[2]]


class Problem:
    """Container: base state ubar (Ball coefficients on space Su), Re, mu, K_N, solve band Ss."""

    def __init__(self, ubar: Ball, Su: Space, Re, mu, KN, Ss: Space):
        self.ubar, self.Su, self.Re, self.mu, self.KN, self.Ss = ubar, Su, float(Re), float(mu), float(KN), Ss
        # rigorous membership |k| < K_N on the solve band
        lo, hi = Ss.k2_lo, Ss.k2_hi
        self.inN = hi < KN * KN
        amb = (~self.inN) & (lo < KN * KN)
        if np.any(amb & ~Ss.zero):
            raise ValueError("K_N^2 too close to a lattice value |k|^2; choose another K_N")
        # float helpers on a padded grid big enough for products ubar x (solve band)
        self.Sp = Space(Ss.alpha, Ss.gamma, (Ss.M + Su.M, Ss.N + Su.N, Ss.L + Su.L))   # product band (exact)
        # float operator only: smallest 5-smooth grid with no aliasing into the solve band (P > Su + 2 Ss per axis);
        # the rigorous residual keeps its own power-of-2 grid
        def smooth(x):
            while True:
                y = x
                for p in (2, 3, 5):
                    while y % p == 0:
                        y //= p
                if y == 1:
                    return x
                x += 1
        self.P = tuple(smooth(a + 2 * b + 1) for a, b in zip((Su.M, Su.N, Su.L), (Ss.M, Ss.N, Ss.L)))
        self.ug = _phys(ubar.mid, Su, self.P)                                        # u on grid (float)
        K = [Su.alpha * Su.m, (np.pi / 2) * Su.n, Su.gamma * Su.l]
        self.gradu = np.stack([np.stack([_phys(1j * K[j] * ubar.mid[i], Su, self.P) for j in range(3)]) for i in range(3)])  # [i][j] = d_j u_i
        self.Kf = [Ss.alpha * Ss.m, (np.pi / 2) * Ss.n, Ss.gamma * Ss.l]
        self.k2f = self.Kf[0] ** 2 + self.Kf[1] ** 2 + self.Kf[2] ** 2

    # float application of L_mu (and adjoint) to a velocity coefficient array on the solve band;
    # returns coefficients on the solve band (Galerkin) -- used only to build the numerical solves
    def apply_float(self, v, adjoint=False):
        Ss = self.Ss
        vg = _phys(v, Ss, self.P)
        out = np.zeros_like(vg)
        if not adjoint:
            # (u.grad) v + (v.grad) u
            for i in range(3):
                for j in range(3):
                    out[i] += self.ug[j] * _phys(1j * self.Kf[j] * v[i], Ss, self.P) + vg[j] * self.gradu[i][j]
        else:
            # -(u.grad) v + (grad u)^T v :  [(grad u)^T v]_j = sum_i d_j u_i v_i
            for i in range(3):
                for j in range(3):
                    out[i] += -self.ug[j] * _phys(1j * self.Kf[j] * v[i], Ss, self.P) + vg[j] * self.gradu[j][i]
        w = _coef(out, Ss)
        w = w + v * self.k2f[None] / self.Re
        w = w + self.mu * v * self.inN[None]
        return w

    # ---------------------------------------------------------------- rigorous residual (Ball)
    def ball_grids(self):
        """Ball enclosures of ubar and of d_j ubar_i on the residual grid.  They do not depend on the column, so
        they are computed once and cached (same arithmetic as before, when they were recomputed per column)."""
        if getattr(self, "_bg", None) is None:
            Su = self.Su
            P = self.Sp.grid_sizes(factor=2)
            ug = Su.to_grid(self.ubar, P)
            gu = [[Su.to_grid(Su.grad_comp(self.ubar[i], j)[None], P)[0] for j in range(3)] for i in range(3)]
            self._bg = (ug, gu)
        return self._bg

    def residual_Hstar(self, phi: Ball, xpot: np.ndarray, c_lower: float, adjoint=False, rhs_space: Space = None):
        """Upper bound of ||iota phi - L_mu x||_{H*} for x = curl(xpot) (xpot exactly pseudo-invariant floats, or a Ball
        enclosing an exactly pseudo-invariant potential),
        phi a Ball velocity on the solve band (element of H).
        With rhs_space given, phi is instead the representer of any functional (e.g. E = F(ubar)) on that band."""
        r, Sq = self.residual_ball(phi, xpot, adjoint=adjoint, rhs_space=rhs_space)
        return float(np.sqrt(Sq.Hstar_norm_sq_upper(r)))

    def residual_ball(self, phi: Ball, xpot, adjoint=False, rhs_space: Space = None):
        """Ball enclosure of the representer (Leray- and group-projected coefficients) of the residual functional
        rho = iota phi - L_mu x  (or its adjoint version), and the space it lives on."""
        Ss, Sp, Su = self.Ss, self.Sp, self.Su
        x = Ss.curl(xpot if isinstance(xpot, Ball) else Ball.exact(xpot))
        P = Sp.grid_sizes(factor=2)
        ug, gu = self.ball_grids()                                                       # ubar and d_j ubar_i on the grid
        xg = Ss.to_grid(x, P)
        acc = [None, None, None]
        for i in range(3):
            for j in range(3):
                if not adjoint:
                    t1 = ug[j] * Ss.to_grid(Ss.grad_comp(x[i], j)[None], P)[0]          # u_j d_j x_i
                    t2 = xg[j] * gu[i][j]                                                # x_j d_j u_i
                    t = t1 + t2
                else:
                    t1 = ug[j] * Ss.to_grid(Ss.grad_comp(x[i], j)[None], P)[0]
                    t2 = xg[j] * gu[j][i]                                                # x_j d_i u_j  ((grad u)^T x)_i
                    t = t2 - t1
                acc[i] = t if acc[i] is None else acc[i] + t
        A = Ball(np.stack([a.mid for a in acc]), np.stack([a.rad for a in acc]))
        nl = Sp.from_grid(A, Sp)
        xe = embed(x, Ss, Sp)
        visc = Ball(xe.mid * Sp.k2.mid[None] / self.Re,
                    (np.abs(xe.mid) * Sp.k2.rad[None] + xe.rad * np.abs(Sp.k2.mid)[None] + xe.rad * Sp.k2.rad[None]) / self.Re
                    * (1 + 8 * U) + 4 * U * np.abs(xe.mid * Sp.k2.mid[None] / self.Re) + ETA)
        inN_p = Sp.k2_hi < self.KN ** 2
        shift = Ball(self.mu * xe.mid * inN_p[None], (self.mu * xe.rad + 2 * U * self.mu * np.abs(xe.mid)) * inN_p[None] * INFL + ETA)
        Lx = nl + visc + shift
        if rhs_space is None:
            r = embed(phi, Ss, Sp) - Lx
            Sq = Sp
        else:
            Sq = Space(Sp.alpha, Sp.gamma, (max(Sp.M, rhs_space.M), max(Sp.N, rhs_space.N), max(Sp.L, rhs_space.L)))
            r = embed(phi, rhs_space, Sq) - embed(Lx, Sp, Sq)
        return Sq.leray(Sq.sym_project(r)), Sq


def inner_L2(S: Space, a: Ball, b: Ball) -> arb:
    """Rigorous (a, b)_{L2(T)} for real fields given by Ball coefficients: |T| sum Re(conj(a_k) b_k)."""
    m = (np.conj(a.mid) * b.mid).real
    s = float(m.sum())
    err = (np.abs(a.mid) * b.rad + a.rad * np.abs(b.mid) + a.rad * b.rad).sum() + 4 * U * np.abs(a.mid * b.mid).sum() * (m.size + 2)
    return arb(s, float(err * INFL) + 1e-300) * volume_arb(S)


def volume_arb(S: Space) -> arb:
    """|T| = (2 pi/alpha) * 4 * (2 pi/gamma), exact ball."""
    pi = arb.pi()
    return (2 * pi / arb(S.alpha)) * 4 * (2 * pi / arb(S.gamma))


def inner_H(S: Space, a: Ball, b: Ball) -> arb:
    """Rigorous (grad a, grad b)_{L2} = |T| sum |k|^2 Re(conj a_k b_k)."""
    w_mid = S.k2.mid.real[None]; w_rad = S.k2.rad[None]
    m = (np.conj(a.mid) * b.mid).real * w_mid
    s = float(m.sum())
    absab = np.abs(a.mid) * np.abs(b.mid)
    err = ((np.abs(a.mid) * b.rad + a.rad * np.abs(b.mid) + a.rad * b.rad) * (np.abs(w_mid) + w_rad) + absab * w_rad).sum() \
        + 4 * U * (absab * np.abs(w_mid)).sum() * (m.size + 2)
    return arb(s, float(err * INFL) + 1e-300) * volume_arb(S)


def frob(Mx: arb_mat) -> arb:
    s = arb(0)
    for i in range(Mx.nrows()):
        for j in range(Mx.ncols()):
            s += Mx[i, j] ** 2
    return s.sqrt()


def trace_sqrt(Mx: arb_mat) -> arb:
    t = arb(0)
    for i in range(Mx.nrows()):
        t += Mx[i, i]
    return t.sqrt()
