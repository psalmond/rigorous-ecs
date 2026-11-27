"""Driver: verified C_L >= ||L^{-1}||_{H*->H} (CAP plan v3, sec. 4) and the Newton-Kantorovich conclusion."""
from __future__ import annotations

import time
import numpy as np
from flint import arb, arb_mat

from .ball import Ball
from .basis import invariant_potential_basis
from .linear import Problem, inner_L2, inner_H, trace_sqrt, volume_arb


def galerkin(prob: Problem, Psi, chunk=64):
    """Float Galerkin matrices in the basis curl(Psi): A_ij = <L_mu b_j, b_i>_L2, Mm_ij = (b_i, b_j)_L2.
    Basis velocities are stored sparsely (each lives on one k-orbit); L_mu b_j is formed in chunks."""
    from scipy import sparse
    Ss = prob.Ss
    vol = float(volume_arb(Ss).mid())
    if sparse.issparse(Psi):
        Psi_iter = (Psi[k].toarray().reshape((3,) + Ss.shape) for k in range(Psi.shape[0]))
    else:
        Psi_iter = iter(Psi)
    rows = [sparse.csr_matrix(Ss.curl(Ball.exact(p)).mid.reshape(1, -1)) for p in Psi_iter]
    Bs = sparse.vstack(rows).tocsr()
    nb = Bs.shape[0]
    A = np.empty((nb, nb))
    for j0 in range(0, nb, chunk):
        W = np.array([prob.apply_float(Bs[j].toarray().reshape((3,) + Ss.shape)).ravel() for j in range(j0, min(nb, j0 + chunk))])
        A[:, j0:j0 + len(W)] = vol * (Bs.conj() @ W.T).real
    Mm = vol * (Bs.conj() @ Bs.T).real.toarray()
    return A, Mm, Bs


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
    A, Mm, _ = galerkin(prob, Psi)                                                   # A_ij = <L_mu b_j, b_i>
    R = Mm[:, idxN]
    Xi = np.linalg.solve(A, R)
    Eta = np.linalg.solve(A.T, R)
    log(f"   Galerkin: cond(A) ~ {np.linalg.cond(A):.2e}  ({time.time()-t0:.1f}s)")
    # ---- coercivity constant (rigorous lower bound)
    c_arb = 1 / arb(prob.Re) - arb(s_up) / arb(prob.KN) ** 2
    c = float(c_arb.lower()) if hasattr(c_arb, "lower") else float(c_arb.mid()) - float(c_arb.rad())
    c = float(np.nextafter(c, 0.0))                 # conversion rounds to nearest: step toward zero (F10)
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


# ====================================================================================================================
# Scalable version: everything in basis coordinates.  x~_j := sum_k Xi_kj b_k EXACTLY (Xi floats, b_k = curl Psi_k
# exact elements of H), so no field arrays are stored; Gram matrices are  Xi^T G Xi  with the (block-diagonal) basis
# Gram G, computed with rigorous float matrix products (Higham: |fl(A B) - A B| <= gamma_n |A||B|, any order).
# ====================================================================================================================
from .ball import U, ETA


def _gamma(n):
    return n * U / (1 - n * U)


def rig_matmul(Am, Ar, Bm, Br):
    """Enclosure of {A B : |A - Am| <= Ar, |B - Bm| <= Br} for real dense/sparse matrices (Ar, Br may be None)."""
    from scipy import sparse
    dense = lambda M: M.toarray() if sparse.issparse(M) else np.asarray(M)
    n = Am.shape[1]
    g = _gamma(n + 2)
    mid = dense(Am @ Bm)
    aA, aB = abs(Am), abs(Bm)
    rad = g * dense(aA @ aB)
    if Br is not None:
        rad = rad + dense(aA @ Br)
    if Ar is not None:
        rad = rad + dense(Ar @ (aB + (Br if Br is not None else 0)))
    return mid, rad * (1 + 2 * g) + ETA


def basis_grams(Ss, PsiS):
    """Rigorous L2 and H Gram matrices of b_k = curl Psi_k (without the |T| factor): (mid, rad) pairs."""
    from scipy import sparse
    nb = PsiS.shape[0]
    rows_m, rows_r = [], []
    for k in range(nb):
        psi = PsiS[k].toarray().reshape((3,) + Ss.shape)
        b = Ss.curl(Ball.exact(psi))
        b.rad[:] *= (psi != 0).any(axis=0)[None]        # curl of an exactly zero coefficient is exactly zero
        rows_m.append(sparse.csr_matrix(b.mid.reshape(1, -1))); rows_r.append(sparse.csr_matrix(b.rad.reshape(1, -1)))
    Bm = sparse.vstack(rows_m).tocsr(); Br = sparse.vstack(rows_r).tocsr()
    # Re(conj(a) b) as a real dot product of [Re a, Im a] . [Re b, Im b]; |Re a|,|Im a| <= |a| so radii carry over
    X = sparse.hstack([Bm.real, Bm.imag]).tocsr()
    R = sparse.hstack([Br, Br]).tocsr()
    k2m = np.tile(Ss.k2.mid.real.ravel(), 3); k2r = np.tile(Ss.k2.rad.ravel(), 3)
    W = sparse.diags(np.concatenate([k2m, k2m])); Wr = np.concatenate([k2r, k2r])
    GL = rig_matmul(X, R, X.T.tocsc(), R.T.tocsc())
    Xw = (X @ W).tocsr()
    # weighted factor as a ball: |b w - fl(b w)| <= u |b w|, plus |b| w_rad
    Xw_r = (abs(Xw) * U + abs(X) @ sparse.diags(Wr) + R @ sparse.diags(np.concatenate([k2m, k2m]) + Wr)) * (1 + 4 * U)
    GH = rig_matmul(X, R, Xw.T.tocsc(), Xw_r.T.tocsc())
    return GL, GH, Bm


def _to_arb_mat(mid, rad, scale: arb):
    n, m = mid.shape
    M = arb_mat(n, m)
    for i in range(n):
        for j in range(m):
            M[i, j] = arb(float(mid[i, j]), float(rad[i, j])) * scale
    return M


def verified_CL_scalable(prob: Problem, s_up: float, log=print, save=None, arb_max=800):
    t0 = time.time()
    Ss = prob.Ss
    PsiS, reps = invariant_potential_basis(Ss, sparse=True)
    nb = PsiS.shape[0]
    k2hi = {r: Ss.k2_hi[r[0] + Ss.M, r[1] + Ss.N, r[2] + Ss.L] for r in set(reps)}
    k2lo = {r: Ss.k2_lo[r[0] + Ss.M, r[1] + Ss.N, r[2] + Ss.L] for r in set(reps)}
    KN2 = prob.KN ** 2
    if any((k2lo[r] < KN2 <= k2hi[r]) for r in reps):
        raise ValueError("ambiguous K_N")
    idxN = np.array([j for j, r in enumerate(reps) if k2hi[r] < KN2])
    N = len(idxN)
    log(f"   basis: {nb} functions on the solve band, N = dim V_N = {N}  ({time.time()-t0:.1f}s)")
    A, Mm, _ = galerkin(prob, PsiS)
    Rhs = Mm[:, idxN]
    Xi = np.linalg.solve(A, Rhs)
    Eta = np.linalg.solve(A.T, Rhs)
    log(f"   Galerkin: cond(A) ~ {np.linalg.cond(A):.2e}  ({time.time()-t0:.1f}s)")
    c_arb = 1 / arb(prob.Re) - arb(s_up) / arb(prob.KN) ** 2
    c = float(np.nextafter(float(c_arb.lower()), 0.0))   # conversion rounds to nearest: step toward zero (F10)
    if not c > 0:
        raise ValueError(f"no coercivity: c = {c_arb}")
    if prob.mu < s_up:
        raise ValueError("mu must be >= s_up")
    # potentials of x~_j as Balls: mid = fl(Psi^T Xi_j), rad from gamma bound (true sum is exactly invariant)
    absPsiT = abs(PsiS).T.tocsr()
    nnz_col = int(np.diff((PsiS.T.tocsr() != 0).astype(np.int8).indptr).max()) if nb else 1
    g = _gamma(nnz_col + 2)
    shape = (3,) + Ss.shape
    def pot(coef):
        mid = (PsiS.T @ coef).reshape(shape)
        rad = (g * (absPsiT @ np.abs(coef)) * (1 + 2 * g)).reshape(shape) + ETA
        return Ball(mid, rad)
    eps, etas = np.zeros(N), np.zeros(N)
    for jj, j in enumerate(idxN):
        phi = Ss.curl(Ball.exact(PsiS[j].toarray().reshape(shape)))
        eps[jj] = prob.residual_Hstar(phi, pot(Xi[:, jj]), c) / c
        etas[jj] = prob.residual_Hstar(phi, pot(Eta[:, jj]), c, adjoint=True) / c
    eps *= (1 + 1e-12); etas *= (1 + 1e-12)
    log(f"   certified columns: max eps = {eps.max():.2e}, max eta = {etas.max():.2e}  ({time.time()-t0:.1f}s)")
    (GLm, GLr), (GHm, GHr), _ = basis_grams(Ss, PsiS)
    vol = volume_arb(Ss)
    # G_Phi, C = Phi^T GL Xi, G_X = Xi^T GH Xi, G_Y = Eta^T GH Eta   (all times |T|)
    GPm, GPr = GLm[np.ix_(idxN, idxN)], GLr[np.ix_(idxN, idxN)]
    Cm, Cr = rig_matmul(GLm[idxN], GLr[idxN], Xi, None)
    T, Tr = rig_matmul(GHm, GHr, Xi, None); GXm, GXr = rig_matmul(Xi.T, None, T, Tr)
    T, Tr = rig_matmul(GHm, GHr, Eta, None); GYm, GYr = rig_matmul(Eta.T, None, T, Tr)
    # error term for C: |(phi_i, e_j)| <= ||phi_i||_L2 eps_j / k_min ; ||phi_i||^2 = |T| GP_ii
    kmin = min(Ss.alpha, Ss.gamma, 1.5707963267948966) * (1 - 1e-15)
    phinorm = np.sqrt((np.diag(GPm) + np.diag(GPr)) * float(vol.upper())) * (1 + 4 * U)
    Cr = Cr + (np.outer(phinorm, eps) / kmin / float(vol.lower())) * (1 + 8 * U)
    log(f"   rigorous matrices assembled ({time.time()-t0:.1f}s)")
    if save:
        np.savez(save, GPm=GPm, GPr=GPr, Cm=Cm, Cr=Cr, GXm=GXm, GXr=GXr, GYm=GYm, GYr=GYr, eps=eps, etas=etas,
                 mu=prob.mu, Re=prob.Re, KN=prob.KN, s_up=s_up)
    CLf = CL_fast((GPm, GPr), (Cm, Cr), (GXm, GXr), (GYm, GYr), prob.mu, eps, etas, c_arb, vol, log=log)
    log(f"   fast route done ({time.time()-t0:.1f}s)")
    if N > arb_max:
        return CLf, dict(c=c, N=N, nb=nb, eps_max=float(eps.max()), eta_max=float(etas.max()), route="fast")
    GP = _to_arb_mat(GPm, GPr, vol); C = _to_arb_mat(Cm, Cr, vol)
    GX = _to_arb_mat(GXm, GXr, vol); GY = _to_arb_mat(GYm, GYr, vol)
    mu = arb(prob.mu)
    K = (GP - mu * C).inv()
    Kt = K.transpose()
    n1 = trace_sqrt(Kt * GX * K * GY)
    n2 = trace_sqrt(Kt * GX * K)
    n3 = trace_sqrt(K * GY * Kt)
    n4 = trace_sqrt(K * Kt)
    eN = arb(float(np.sqrt((eps ** 2).sum()) * (1 + 1e-12)))
    hN = arb(float(np.sqrt((etas ** 2).sum()) * (1 + 1e-12)))
    CL = 1 / c_arb + mu * (n1 + n2 * hN + eN * (n3 + n4 * hN))
    log(f"   [Arb Frobenius route] C_L <= {CL.upper()}   [1/c = {1/c:.3e}; mu*||R_X K R_Y^T||_F = {float((mu*n1).mid()):.3e}]  ({time.time()-t0:.1f}s)")
    best = CL if CL.upper() < CLf.upper() else CLf
    log(f"   C_L <= {best.upper()}  (min of the two rigorous routes)")
    return best, dict(c=c, N=N, nb=nb, eps_max=float(eps.max()), eta_max=float(etas.max()))


# ====================================================================================================================
# Fast rigorous norm bounds in midpoint-radius float matrices (BLAS), replacing Arb inverse + Frobenius norms.
#   rho(T) <= ||S^{-1} T S||_inf for any invertible S;  with S = V (approx. eigenvectors), V^{-1} = (I+E)^{-1} Vinv,
#   E = Vinv V - I:   rho(T) <= ||Vinv T V||_inf / (1 - ||E||_inf).
#   K = (G_P - mu C)^{-1}: R ~ inv(mid), F = I - R A, ||F|| < 1  =>  K = (I-F)^{-1} R,  ||K - R||_2 <= f/(1-f) ||R||_2.
# Every float result that is a sum of nonnegative terms is inflated by (1 + 2 gamma_{n+2}).
# ====================================================================================================================
def _inf_norm_upper(Mm, Mr):
    n = Mm.shape[1]
    return float(((np.abs(Mm) + Mr).sum(axis=1)).max() * (1 + 2 * _gamma(n + 2)))


def _one_norm_upper(Mm, Mr):
    return _inf_norm_upper(Mm.T, Mr.T)


def _two_norm_upper_crude(Mm, Mr):
    return float(np.sqrt(_one_norm_upper(Mm, Mr) * _inf_norm_upper(Mm, Mr)) * (1 + 4 * U))


def _sub_identity(Mm, Mr):
    n = Mm.shape[0]
    Dm = Mm - np.eye(n)
    return Dm, Mr + U * np.abs(Dm) + ETA


def rho_upper(Tm, Tr, symmetric=False):
    """Upper bound on the spectral radius of every real matrix within (Tm, Tr)."""
    if symmetric:
        _, V = np.linalg.eigh(0.5 * (Tm + Tm.T))
        Vinv = V.T.copy()
    else:
        _, V = np.linalg.eig(Tm)
        V = np.real(V)
        Vinv = np.linalg.inv(V)
    Em, Er = rig_matmul(Vinv, None, V, None)
    Em, Er = _sub_identity(Em, Er)
    e = _inf_norm_upper(Em, Er)
    if not e < 1:
        raise ValueError(f"rho_upper: eigenvector basis not verified (||E|| = {e:.3e})")
    Bm, Br = rig_matmul(Vinv, None, Tm, Tr)
    Bm, Br = rig_matmul(Bm, Br, V, None)
    return _inf_norm_upper(Bm, Br) / (1 - e) * (1 + 4 * U)


def _scale(M, s_mid, s_rad):
    m, r = M
    mid = m * s_mid
    return mid, (r * (s_mid + s_rad) + np.abs(m) * s_rad + U * np.abs(mid)) * (1 + 4 * U) + ETA


def CL_fast(GP, C, GX, GY, mu, eps, etas, c_arb, vol: arb, log=print):
    """C_L bound from (mid, rad) float matrices WITHOUT the |T| factor (applied here). Returns an upper bound (float)."""
    vm, vr = float(vol.mid()), float(vol.rad()) + 4 * U * float(vol.mid())
    GP, C, GX, GY = (_scale(M, vm, vr) for M in (GP, C, GX, GY))
    N = GP[0].shape[0]
    Am = GP[0] - mu * C[0]
    Ar = (GP[1] + mu * C[1] + 2 * U * (np.abs(GP[0]) + mu * np.abs(C[0]))) * (1 + 4 * U) + ETA
    Rm = np.linalg.inv(Am)
    Fm, Fr = rig_matmul(Rm, None, Am, Ar)
    Fm, Fr = _sub_identity(Fm, Fr)                    # F' = R A - I ;  ||F'|| = ||I - R A||
    f = _two_norm_upper_crude(Fm, Fr)
    if not f < 1:
        raise ValueError(f"G_P - mu C not verified invertible (||I - R A||_2 <= {f:.3e})")
    nR = np.sqrt(rho_upper(*rig_matmul(Rm.T, None, Rm, None), symmetric=True))
    dK = f / (1 - f) * nR * (1 + 8 * U)               # ||K - R||_2
    nK = nR + dK
    nRX = np.sqrt(rho_upper(*GX, symmetric=True))     # ||R_X||_2 = sqrt(lambda_max(G_X))
    nRY = np.sqrt(rho_upper(*GY, symmetric=True))
    # ||R_X R R_Y^T||^2 = rho(R^T G_X R G_Y)
    T1 = rig_matmul(*rig_matmul(*rig_matmul(Rm.T, None, *GX), Rm, None), *GY)
    m1 = np.sqrt(rho_upper(*T1)) + nRX * dK * nRY
    T2 = rig_matmul(*rig_matmul(Rm.T, None, *GX), Rm, None)
    m2 = np.sqrt(rho_upper(*T2, symmetric=True)) + nRX * dK            # ||R_X K||
    T3 = rig_matmul(*rig_matmul(Rm, None, *GY), Rm.T, None)
    m3 = np.sqrt(rho_upper(*T3, symmetric=True)) + dK * nRY            # ||K R_Y^T||
    eN = arb(float(np.sqrt((eps ** 2).sum()) * (1 + 1e-12)))
    hN = arb(float(np.sqrt((etas ** 2).sum()) * (1 + 1e-12)))
    a = lambda x: arb(float(x) * (1 + 1e-12))
    CL = 1 / c_arb + arb(mu) * (a(m1) + a(m2) * hN + eN * (a(m3) + a(nK) * hN))
    log(f"   [fast 2-norm route] ||I-RA|| <= {f:.2e}; ||R_X K R_Y^T|| <= {m1:.4e}, ||R_X K|| <= {m2:.3e}, "
        f"||K R_Y^T|| <= {m3:.3e}, ||K|| <= {nK:.3e};  C_L <= {float(CL.upper()):.6e}")
    return CL


# ====================================================================================================================
# Second generation (2026-11): rank-one treatment of the column errors in C, and the bound on eta = ||L^{-1}E||_H.
#
# (a) The part of C that is not computed is kept as a rank-one bound |D_ij| <= u_i v_j, for which
#       ||R D||_2 <= || |R| u v^T ||_2 = || |R| u ||_2 |v|_2
#     (entrywise domination of nonnegative matrices gives domination of 2-norms).  CL_fast put it into a dense radius
#     matrix and bounded its 2-norm by sqrt(||.||_1 ||.||_inf), which loses up to sqrt(N).
#     Which u, v:  (phi_i, x_j - x~_j) = <rho_j, y_i> = <rho_j, y~_i> + <rho_j, y_i - y~_i>  (rho_j = iota phi_j - L_mu x~_j).
#     The first term is computed (cap.scale, matrix D); the remainder is <= ||rho_j||_{H*} eta_i, so u = eta, v = ||rho||.
#     It is second order in the column errors.  (First-order alternative: u_i = ||phi_i||_{L2}/|k_i|, v = eps.)
# (b) L^{-1}E = L_mu^{-1}E + mu X p,  p = K q,  q_i = <E, y_i>   (same algebra as L^{-1} = L_mu^{-1} + mu X K Y^T), so
#       eta <= delta/c + mu ( ||R_X p~|| + ||R_X|| Dp + (|p~| + Dp) |eps| ),
#     q~_i = <E, y~_i> (computed),  |q_i - q~_i| <= rad + delta eta_i,  p~ = R q~,  Dp >= |p - p~|_2.
# (c) Fixed point of w -> -L^{-1}(E + B(w,w)) in the ball of radius r:  eta + C_L C_B r^2 <= r  and  2 C_L C_B r < 1,
#     i.e. 4 C_L C_B eta < 1, r* = (1 - sqrt(1 - 4 C_L C_B eta)) / (2 C_L C_B).  The older test 4 C_L^2 C_B delta < 1
#     is the special case eta <= C_L delta.
# ====================================================================================================================
def _norm2_up(v):
    v = np.abs(np.asarray(v, float)).ravel()
    return float(np.sqrt((v * v).sum()) * (1 + 4 * (v.size + 4) * U)) + ETA


def CL_fast2(GP, C, GX, GY, mu, eps, etas, u_rank, v_rank, c_arb, vol: arb, log=print):
    """C_L bound from (mid, rad) float matrices WITHOUT the |T| factor (applied here).  C is the computed part of
    (phi_i, x_j); what is left of the true C is a remainder D with |D_ij| <= u_rank_i * v_rank_j (true units).
    Returns (C_L as arb, dict of the verified pieces needed by eta_bound)."""
    vm, vr = float(vol.mid()), float(vol.rad()) + 4 * U * float(vol.mid())
    GP, C, GX, GY = (_scale(M, vm, vr) for M in (GP, C, GX, GY))
    Am = GP[0] - mu * C[0]
    Ar = (GP[1] + mu * C[1] + 2 * U * (np.abs(GP[0]) + mu * np.abs(C[0]))) * (1 + 4 * U) + ETA
    Rm = np.linalg.inv(Am)
    Fm, Fr = rig_matmul(Rm, None, Am, Ar)
    Fm, Fr = _sub_identity(Fm, Fr)                    # R A~ - I for the computed part A~ of A
    f0 = _two_norm_upper_crude(Fm, Fr)
    va = rig_matmul(np.abs(Rm), None, np.asarray(u_rank, float)[:, None], None)
    nRu = _norm2_up(va[0] + va[1])                    # || |R| u ||_2
    f1 = mu * nRu * _norm2_up(v_rank)
    f = (f0 + f1) * (1 + 8 * U)                       # ||I - R A||_2 for the true A = A~ - mu D
    if not f < 1:
        raise ValueError(f"G_P - mu C not verified invertible (||I - R A||_2 <= {f:.3e}; computed part {f0:.3e}, "
                         f"column-error part {f1:.3e})")
    eN_f, hN_f = _norm2_up(eps), _norm2_up(etas)
    nR = np.sqrt(rho_upper(*rig_matmul(Rm.T, None, Rm, None), symmetric=True))
    dK = f / (1 - f) * nR * (1 + 8 * U)               # ||K - R||_2
    nK = nR + dK
    nRX = np.sqrt(rho_upper(*GX, symmetric=True))     # ||R_X||_2 = sqrt(lambda_max(G_X))
    nRY = np.sqrt(rho_upper(*GY, symmetric=True))
    T1 = rig_matmul(*rig_matmul(*rig_matmul(Rm.T, None, *GX), Rm, None), *GY)
    m1 = np.sqrt(rho_upper(*T1)) + nRX * dK * nRY
    T2 = rig_matmul(*rig_matmul(Rm.T, None, *GX), Rm, None)
    m2 = np.sqrt(rho_upper(*T2, symmetric=True)) + nRX * dK            # ||R_X K||
    T3 = rig_matmul(*rig_matmul(Rm, None, *GY), Rm.T, None)
    m3 = np.sqrt(rho_upper(*T3, symmetric=True)) + dK * nRY            # ||K R_Y^T||
    a = lambda x: arb(float(x) * (1 + 1e-12))
    eN, hN = a(eN_f), a(hN_f)
    CL = 1 / c_arb + arb(mu) * (a(m1) + a(m2) * hN + eN * (a(m3) + a(nK) * hN))
    log(f"   [fast 2-norm route] ||I-RA|| <= {f:.2e} (computed part {f0:.2e}, column-error part {f1:.2e}); "
        f"||R_X K R_Y^T|| <= {m1:.4e}, ||R_X K|| <= {m2:.3e}, ||K R_Y^T|| <= {m3:.3e}, ||K|| <= {nK:.3e};  "
        f"C_L <= {float(CL.upper()):.6e}")
    return CL, dict(Rm=Rm, f=float(f), f0=float(f0), f1=float(f1), nR=float(nR), dK=float(dK), nK=float(nK),
                    nRX=float(nRX), nRY=float(nRY), GX=GX, m1=float(m1), m2=float(m2), m3=float(m3), eN=eN_f, hN=hN_f)


def eta_bound(pc, ebm, ebr, Eta, eps, etas, delta, c, mu, vol: arb, first=None, s=None, rhoE=None, log=print):
    """Upper bound on eta = ||L^{-1}E||_H.
    pc: pieces from CL_fast2; (ebm, ebr): enclosures of <E, b_k>/|T| for the solve-band basis; Eta: adjoint column
    coefficients; delta >= ||E||_{H*}; c: lower bound of the coercivity constant;
    first: an upper bound on ||L_mu^{-1}E||_H (default delta/c, Lax-Milgram);
    s = (mid, rad) of <sigma_i, z~>/|T| with rhoE >= ||E - L_mu z~||_{H*}: then
        q_i = <E, y~_i> + <sigma_i, z~> + remainder,  |remainder| <= eta_i * rhoE     (duality),
    otherwise  q_i = <E, y~_i> + remainder,  |remainder| <= delta * eta_i."""
    if first is None:
        first = delta / c
    vm, vr = float(vol.mid()), float(vol.rad()) + 4 * U * float(vol.mid())
    qm, qr = rig_matmul(Eta.T, None, np.asarray(ebm, float)[:, None], np.asarray(ebr, float)[:, None])
    if s is not None and rhoE is not None:
        qm2 = qm[:, 0] + s[0]
        qm, qr = qm2[:, None], ((qr[:, 0] + s[1] + 2 * U * np.abs(qm2)) * (1 + 4 * U) + ETA)[:, None]
        rem = rhoE * np.asarray(etas, float)
    else:
        rem = delta * np.asarray(etas, float)
    qm, qr = _scale((qm, qr), vm, vr)
    qm = qm[:, 0]
    dq = _norm2_up((qr[:, 0] + rem) * (1 + 4 * U) + ETA)             # |q - q~|_2
    nqm = _norm2_up(qm)
    pm, pr = rig_matmul(pc["Rm"], None, qm[:, None], None)           # p~ = R q~
    GXm, GXr = pc["GX"]
    tm, tr = rig_matmul(GXm, GXr, pm, None)
    sm_, sr_ = rig_matmul(pm.T.copy(), None, tm, tr)
    quad = max(0.0, float(sm_[0, 0] + sr_[0, 0]))                    # p~^T G_X p~ = ||R_X p~||^2
    slack = _norm2_up(pr) + pc["dK"] * nqm                           # |K q~ - p~|_2
    # X K q = X~ p~ + X~ (K q~ - p~) + X~ K (q - q~) + (X - X~) K q
    XKq = np.sqrt(quad) * (1 + 4 * U) + pc["nRX"] * slack + pc["m2"] * dq
    Kq = _norm2_up(pm) + slack + pc["nK"] * dq
    term = (XKq + pc["eN"] * Kq) * (1 + 16 * U)
    eta = (first + mu * term) * (1 + 8 * U)
    log(f"   eta = ||L^-1 E||_H <= {eta:.4e}   [||L_mu^-1 E|| <= {first:.3e} (delta/c = {delta/c:.3e}); "
        f"mu*||X K q|| <= {mu*term:.3e}, of which from |q - q~| {mu*pc['m2']*dq:.2e}; delta = {delta:.3e}]")
    return float(eta)


def fixed_point_test(CL: arb, CB: arb, eta: float, log=print):
    """4 C_L C_B eta < 1  =>  exactly one solution w of F(ubar + w) = 0 with ||w||_H <= r*, and no other with
    ||w||_H < r_plus.  Returns (ok, r* upper bound as arb, r_plus lower bound as float)."""
    kappa = CL * CB
    disc = 4 * kappa * arb(float(eta) * (1 + 1e-12))
    if disc < 1:
        root = (1 - disc).sqrt()
        r = (1 - root) / (2 * kappa)
        rplus = (1 + root) / (2 * kappa)
        log(f"   FIXED POINT: 4 C_L C_B eta <= {float(disc.upper()):.4e} < 1  ->  unique solution within "
            f"r* <= {float(r.upper()):.4e} (no other within {float(rplus.lower()):.4e})")
        return True, r, float(rplus.lower())
    log(f"   FIXED POINT FAILS: 4 C_L C_B eta = {disc}")
    return False, None, None


# ====================================================================================================================
# Sign of a determinant (2026-11-20; docs/INSTABILITY_PLAN.md, section 4).  Not used by the existence proof.
#   M: exact matrix of doubles.  Float LU with partial pivoting, Pi M ~ L U;  X_L ~ L^{-1} made exactly unit lower
#   triangular, X_U ~ U^{-1} made exactly upper triangular;  E = X_L (Pi M) X_U - I enclosed with rig_matmul.
#   ||E||_inf < 1  =>  det(X_L) det(Pi M) det(X_U) = det(I + E) > 0,  det X_L = 1,  det X_U = prod diag(X_U)
#   =>  sign det M = sign(Pi) * prod sign diag(X_U).   Permutation parity and diagonal signs are exact.
# With ||I - R A||_2 < 1 (CL_fast2), det(R A) > 0, so sign det A = sign det R for the true A = G - mu C.
# ====================================================================================================================
def det_sign(M):
    """Verified sign (+1 or -1) of det M for an exact float matrix M.  Returns (sign, bound on ||E||_inf).
    Raises ValueError if the sign cannot be verified; never returns an unverified sign."""
    from scipy.linalg import lu_factor, solve_triangular
    M = np.ascontiguousarray(M, dtype=float)
    n = M.shape[0]
    if M.shape != (n, n) or not np.isfinite(M).all():
        raise ValueError("det_sign: need a finite square matrix")
    lu, piv = lu_factor(M)
    Mp = M.copy()
    swaps = 0
    for i in range(n):                                  # the row interchanges of LAPACK, applied exactly
        j = int(piv[i])
        if j != i:
            Mp[[i, j]] = Mp[[j, i]]
            swaps += 1
    if np.any(np.diag(lu) == 0):
        raise ValueError("det_sign: zero pivot in the floating-point factorisation")
    eye = np.eye(n)
    XL = np.tril(solve_triangular(lu, eye, lower=True, unit_diagonal=True))
    np.fill_diagonal(XL, 1.0)
    XU = np.triu(solve_triangular(lu, eye, lower=False))
    Em, Er = rig_matmul(*rig_matmul(XL, None, Mp, None), XU, None)
    Em, Er = _sub_identity(Em, Er)
    e = _inf_norm_upper(Em, Er)
    d = np.diag(XU)
    if not e < 1 or np.any(d == 0) or not np.isfinite(d).all():
        raise ValueError(f"det_sign: factorisation not verified (||X_L Pi M X_U - I||_inf <= {e:.3e})")
    neg = int((d < 0).sum())
    return (-1 if (swaps + neg) % 2 else 1), float(e)
