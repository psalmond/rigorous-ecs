"""Proof-domain base states and the residual functional E = F(ubar).

ubar = U_lam + curl psi,  psi an EXACTLY pseudo-invariant float coefficient array (cap.fourier.make_invariant),
so ubar is exactly divergence-free and G-invariant.  U_lam = sqrt2 sin(pi y/2) e_x = -sqrt2 cos(pi S/2) e_x.
"""
from __future__ import annotations

import numpy as np
import scipy.fft as sf

from .ball import Ball, U, INFL, ETA
from .fourier import Space, PI_MID, PI_RAD


def sqrt2_ball():
    m = np.sqrt(2.0)
    return Ball(np.array(m, complex), np.array(2 * U * m))


def laminar_coeffs(S: Space) -> Ball:
    """U_lam = -sqrt2 cos(pi S/2) e_x  ->  c_{(0,+-1,0),x} = -sqrt2/2."""
    c = Ball(np.zeros((3,) + S.shape, complex), np.zeros((3,) + S.shape))
    s2 = sqrt2_ball()
    v = Ball(np.array(-0.5 * s2.mid), np.array(0.5 * s2.rad))
    for n in (-1, 1):
        idx = (0, S.M, S.N + n, S.L)
        c.mid[idx] = v.mid
        c.rad[idx] = v.rad
    return c


def forcing_coeffs(S: Space, Re) -> Ball:
    """f = sqrt2 pi^2/(4 Re) sin(pi y/2) e_x = -(sqrt2 pi^2/(4Re)) cos(pi S/2) e_x."""
    pi2_mid = PI_MID ** 2
    pi2_rad = (2 * PI_MID * PI_RAD + PI_RAD ** 2 + 2 * U * pi2_mid) * INFL
    amp_mid = np.sqrt(2.0) * pi2_mid / (4 * Re)
    amp_rad = (np.sqrt(2.0) * pi2_rad / (4 * Re) + 8 * U * amp_mid) * INFL + ETA
    c = Ball(np.zeros((3,) + S.shape, complex), np.zeros((3,) + S.shape))
    for n in (-1, 1):
        idx = (0, S.M, S.N + n, S.L)
        c.mid[idx] = -0.5 * amp_mid
        c.rad[idx] = 0.5 * amp_rad
    return c


def coeffs_from_solver(h_uniform, Nx, Ny, Nz, S: Space):
    """Float coefficient array (3, ...) from a solver hybrid state on a uniform (a = 0) grid:
    x, z Fourier (unnormalised fftn) and point values on S_j = 4j/Ny in y."""
    hy = sf.fft(h_uniform, axis=2) / Ny / (Nx * Nz)
    c = np.zeros((3,) + S.shape, complex)
    c[:] = hy[:, S.m % Nx, S.n % Ny, S.l % Nz]
    return c


def potential_from_velocity(c, S: Space):
    """Coulomb-gauge potential psi_k = i k x c_k / |k|^2 (float, k != 0), made EXACTLY pseudo-invariant."""
    kx = S.alpha * S.m; ky = (PI_MID / 2) * S.n; kz = S.gamma * S.l
    k2 = kx * kx + ky * ky + kz * kz
    inv = np.where(S.zero, 0.0, 1.0 / np.where(S.zero, 1.0, k2))
    psi = 1j * np.stack([ky * c[2] - kz * c[1], kz * c[0] - kx * c[2], kx * c[1] - ky * c[0]]) * inv[None]
    return S.make_invariant(psi, pseudo=True)


def ubar_from_potential(psi, S: Space) -> Ball:
    return laminar_coeffs(S) + S.curl(Ball.exact(psi))


def residual_functional(ubar: Ball, S: Space, Re, prod_space: Space):
    """Representer of E = F(ubar) in H*: Pi[(u.grad)u - Lap u/Re - f], as Ball coefficients on prod_space
    (band 2x ubar's band: exact).  Returns (Pi e, e) with e unprojected."""
    from .fourier import embed
    P = prod_space.grid_sizes(factor=2)                     # prod_space band = 2 x S band => 2*band_prod+2 >= 4*band+2
    ug = S.to_grid(ubar, P)                                 # (3, Px, Py, Pz)
    adv = None
    for i in range(3):
        for j in range(3):
            dj_ui = S.to_grid(S.grad_comp(ubar[i], j)[None], P)[0]      # d_j u_i
            t = ug[j] * dj_ui                                            # u_j d_j u_i
            if adv is None:
                adv = [None, None, None]
            adv[i] = t if adv[i] is None else adv[i] + t
    A = Ball(np.stack([a.mid for a in adv]), np.stack([a.rad for a in adv]))
    nl = prod_space.from_grid(A, prod_space)                # (u.grad)u coefficients, exact (no aliasing)
    lap = embed(Ball(ubar.mid * S.k2.mid[None], np.abs(ubar.mid) * S.k2.rad[None] + ubar.rad * np.abs(S.k2.mid)[None]
                     + ubar.rad * S.k2.rad[None]), S, prod_space)          # -Lap u = |k|^2 u
    lap = Ball(lap.mid, (lap.rad + 4 * U * np.abs(lap.mid)) * INFL + ETA)
    lap = Ball(lap.mid / Re, (lap.rad / Re + 2 * U * np.abs(lap.mid / Re)) * INFL + ETA)
    f = embed(forcing_coeffs(S, Re), S, prod_space)
    e = nl + lap - f
    Pe = prod_space.leray(prod_space.sym_project(e))
    return Pe, e
