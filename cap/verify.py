"""Driver: verified C_L >= ||L^{-1}||_{H*->H} (CAP plan v3, sec. 4) and the Newton-Kantorovich conclusion."""
from __future__ import annotations

import time
import numpy as np
from flint import arb, arb_mat

from .ball import Ball
from .basis import invariant_potential_basis
from .linear import Problem, inner_L2, inner_H, trace_sqrt, volume_arb


def verified_CL(prob: Problem, s_up: float, log=print):
    t0 = time.time()
    Ss = prob.Ss
    Psi, reps = invariant_potential_basis(Ss)
    nb = len(Psi)
    k2lo = {r: Ss.k2_lo[r[0] + Ss.M, r[1] + Ss.N, r[2] + Ss.L] for r in set(reps)}
    k2hi = {r: Ss.k2_hi[r[0] + Ss.M, r[1] + Ss.N, r[2] + Ss.L] for r in set(reps)}
    KN2 = prob.KN ** 2
    idxN = [j for j, r in enumerate(reps) if k2hi[r] < KN2]
    if any((k2lo[r] < KN2 <= k2hi[r]) for r in reps):
        raise ValueError("ambiguous K_N")
    N = len(idxN)
    log(f"   basis: {nb} functions on the solve band, N = dim V_N = {N}  ({time.time()-t0:.1f}s)")
    # ---- float Galerkin system
    vol = float(volume_arb(Ss).mid())
    Bv = np.array([Ss.curl(Ball.exact(p)).mid for p in Psi])                         # (nb, 3, ...)
    W = np.array([prob.apply_float(b) for b in Bv])
    Bf = Bv.reshape(nb, -1); Wf = W.reshape(nb, -1)
    A = vol * (np.conj(Bf) @ Wf.T).real                                               # A_ij = <L_mu b_j, b_i>
    Mm = vol * (np.conj(Bf) @ Bf.T).real
    R = Mm[:, idxN]
    Xi = np.linalg.solve(A, R)
    Eta = np.linalg.solve(A.T, R)
    log(f"   Galerkin: cond(A) ~ {np.linalg.cond(A):.2e}  ({time.time()-t0:.1f}s)")
    # ---- coercivity constant (rigorous lower bound)
    c_arb = 1 / arb(prob.Re) - arb(s_up) / arb(prob.KN) ** 2
    c = float(c_arb.lower()) if hasattr(c_arb, "lower") else float(c_arb.mid()) - float(c_arb.rad())
    if not c > 0:
        raise ValueError(f"no coercivity: c = {c_arb}")
    if prob.mu < s_up:
        raise ValueError("mu must be >= s_up")
    # ---- certified columns
    eps, etas, xpots, ypots = [], [], [], []
    for jj, j in enumerate(idxN):
        phi = Ss.curl(Ball.exact(Psi[j]))
        xp = Ss.make_invariant(np.tensordot(Xi[:, jj], Psi, axes=1), pseudo=True)
        yp = Ss.make_invariant(np.tensordot(Eta[:, jj], Psi, axes=1), pseudo=True)
        eps.append(prob.residual_Hstar(phi, xp, c) / c)
        etas.append(prob.residual_Hstar(phi, yp, c, adjoint=True) / c)
        xpots.append(xp); ypots.append(yp)
    eps = np.array(eps) * (1 + 1e-12); etas = np.array(etas) * (1 + 1e-12)
    log(f"   certified columns: max eps = {eps.max():.2e}, max eta = {etas.max():.2e}  ({time.time()-t0:.1f}s)")
    # ---- rigorous N x N matrices
    phis = [Ss.curl(Ball.exact(Psi[j])) for j in idxN]
    xs = [Ss.curl(Ball.exact(p)) for p in xpots]
    ys = [Ss.curl(Ball.exact(p)) for p in ypots]
    kmin = min(Ss.alpha, Ss.gamma, 1.5707963267948966) * (1 - 1e-15)
    GP = arb_mat(N, N); C = arb_mat(N, N); GX = arb_mat(N, N); GY = arb_mat(N, N)
    phinorm = []
    for i in range(N):
        phinorm.append(inner_L2(Ss, phis[i], phis[i]).sqrt())
    for i in range(N):
        for j in range(N):
            GP[i, j] = inner_L2(Ss, phis[i], phis[j])
            cij = inner_L2(Ss, phis[i], xs[j])
            # true x_j = x~_j + e_j, |(phi_i, e_j)| <= ||phi_i||_L2 * eps_j / k_min
            bound = phinorm[i] * arb(float(eps[j])) / arb(kmin)
            C[i, j] = cij + arb(0, float(bound.upper()) if hasattr(bound, "upper") else float(bound.mid()) * 2)
            GX[i, j] = inner_H(Ss, xs[i], xs[j])
            GY[i, j] = inner_H(Ss, ys[i], ys[j])
    log(f"   rigorous matrices assembled ({time.time()-t0:.1f}s)")
    mu = arb(prob.mu)
    K = (GP - mu * C).inv()          # raises if G_Phi - mu C is not provably invertible
    Kt = K.transpose()
    n1 = trace_sqrt(Kt * GX * K * GY)
    n2 = trace_sqrt(Kt * GX * K)
    n3 = trace_sqrt(K * GY * Kt)
    n4 = trace_sqrt(K * Kt)
    eN = arb(float(np.sqrt((eps ** 2).sum()) * (1 + 1e-12)))
    hN = arb(float(np.sqrt((etas ** 2).sum()) * (1 + 1e-12)))
    CL = 1 / c_arb + mu * (n1 + n2 * hN + eN * (n3 + n4 * hN))
    log(f"   C_L <= {CL.upper() if hasattr(CL,'upper') else CL}   [1/c = {1/c:.3e}; mu*||R_X K R_Y^T||_F = {float((mu*n1).mid()):.3e}]  ({time.time()-t0:.1f}s)")
    return CL, dict(c=c, N=N, nb=nb, eps_max=float(eps.max()), eta_max=float(etas.max()))


def newton_kantorovich(CL: arb, CB: arb, delta: float, log=print):
    d = arb(delta)
    disc = 4 * CL * CL * CB * d
    ok = disc < 1
    if ok:
        r = (1 - (1 - disc).sqrt()) / (2 * CL * CB)
        log(f"   NK: 4 C_L^2 C_B delta = {disc}  < 1  ->  unique solution within r* <= {r.upper() if hasattr(r,'upper') else r}")
        return True, r
    log(f"   NK FAILS: 4 C_L^2 C_B delta = {disc}")
    return False, None
