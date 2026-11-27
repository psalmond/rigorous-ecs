"""Scalable drivers for the verified bound on ||L^{-1}||_{H*->H} (CAP plan v3, section 4) and for eta >= ||L^{-1}E||_H.

Same mathematics as cap/verify.py (verified_CL_scalable); what changes is how the work is organised, so that the
target-A sizes (solve band ~8e4 functions, N ~ 5e3 columns) fit a 128-192 GB machine and use all its cores:

  * basis, velocities and their rigorous Gram blocks are built orbit by orbit on the sub-lattice {+-m}x{+-n}x{+-l}
    (Space.orbit_space) instead of on dense full-band arrays; the Gram matrices stay sparse (block diagonal);
  * the float Galerkin matrix is assembled in parallel into one shared Fortran-ordered array, factorised ONCE in
    place (LAPACK dgetrf) and used for both A and A^T;
  * the a posteriori column certificates (ball arithmetic) run in parallel, with checkpoints;
  * the grid values of ubar and grad ubar are computed once (Problem cache), not once per column.

Trust chain (for the reviewer).  Floating-point, NOT trusted: the Galerkin matrix, its LU, the columns Xi, Eta.
Trusted: build_basis (exact invariance of every potential is re-checked by check_invariance; the Gram blocks use
cap.verify.rig_matmul), Problem.residual_Hstar (unchanged arithmetic), the N x N matrices (rig_matmul),
cap.verify.CL_fast2 and cap.verify.eta_bound.
"""
from __future__ import annotations

import mmap
import os
import resource
import time

import multiprocessing as mp
import numpy as np
from flint import arb
from scipy import sparse
from scipy.linalg import lapack

from .ball import Ball, U, ETA
from .basis import _kmag_float
from .fourier import Space
from .linear import Problem, volume_arb
from . import verify as V


# ====================================================================================================================
# basis: orbit by orbit
# ====================================================================================================================
def _orbit_block(alpha, gamma, m, n, l):
    """Basis potentials living on the sign-orbit of k0 = (m, n, l), their velocities (balls) and Gram blocks.
    Line for line the construction of cap.basis.invariant_potential_basis, on the orbit sub-lattice."""
    S = Space.orbit_space(alpha, gamma, m, n, l)
    i0 = int(np.where(S.m[:, 0, 0] == m)[0][0]); j0 = int(np.where(S.n[0, :, 0] == n)[0][0]); k0 = int(np.where(S.l[0, 0, :] == l)[0][0])
    i1, j1, k1 = S.shape[0] - 1 - i0, S.shape[1] - 1 - j0, S.shape[2] - 1 - k0          # index of -k0
    kd = np.array([abs(S.alpha * m), abs(np.pi / 2 * n), abs(S.gamma * l)])
    c = int(np.argmax(kd))
    block = []
    for d in (d for d in range(3) if d != c):
        for phase in (1.0, 1j):
            psi = np.zeros((3,) + S.shape, complex)
            psi[d, i0, j0, k0] += phase
            psi[d, i1, j1, k1] += np.conj(phase)                                       # real field
            psi = S.make_invariant(psi, pseudo=True)
            if np.abs(psi).max() == 0:
                continue
            block.append(psi)
    support = np.zeros(S.shape, bool)
    for b in block:
        support |= np.abs(b).max(axis=0) > 0
    support[i0, j0, k0] = True
    support[i1, j1, k1] = True
    keep = []
    if block:
        # independence of the VELOCITIES (curl) within the orbit: numerical rank with a generous threshold
        Vv = np.array([S.curl(Ball.exact(b)).mid.ravel() for b in block])
        Q = []
        for idx, row in enumerate(Vv):
            r = row.copy()
            for q in Q:
                r = r - np.vdot(q, r) * q
            nr = np.linalg.norm(r)
            if nr > 1e-8 * max(1.0, np.linalg.norm(row)):
                Q.append(r / nr)
                keep.append(idx)
    psis = [block[i] for i in keep]
    out = dict(S=S, support=support, psis=psis)
    if not psis:
        return out
    # velocities as balls (curl of an exactly zero coefficient is exactly zero) and rigorous Gram blocks,
    # as in cap.verify.basis_grams
    Bm, Br = [], []
    for psi in psis:
        b = S.curl(Ball.exact(psi))
        b.rad[:] *= (psi != 0).any(axis=0)[None]
        Bm.append(b.mid.ravel()); Br.append(b.rad.ravel())
    Bm = np.array(Bm); Br = np.array(Br)
    X = np.hstack([Bm.real, Bm.imag]); R = np.hstack([Br, Br])
    k2m = np.tile(S.k2.mid.real.ravel(), 3); k2r = np.tile(S.k2.rad.ravel(), 3)
    W = np.concatenate([k2m, k2m]); Wr = np.concatenate([k2r, k2r])
    GL = V.rig_matmul(X, R, X.T.copy(), R.T.copy())
    Xw = X * W[None, :]
    Xw_r = (np.abs(Xw) * U + np.abs(X) * Wr[None, :] + R * (W + Wr)[None, :]) * (1 + 4 * U)
    GH = V.rig_matmul(X, R, Xw.T.copy(), Xw_r.T.copy())
    out.update(Bm=Bm, Br=Br, GL=GL, GH=GH)
    return out


class Basis:
    """Invariant divergence-free basis b_k = curl Psi_k of the solve band, with rigorous sparse Gram matrices
    (WITHOUT the |T| factor):  GL = L2 Gram, GH = H Gram, each a (mid, rad) pair of csr matrices."""
    pass


def build_basis(Ss: Space, log=print) -> Basis:
    t0 = time.time()
    M, N, L = Ss.M, Ss.N, Ss.L
    sx, sy, sz = Ss.shape
    G = sx * sy * sz
    seen = np.zeros(Ss.shape, bool)
    order = sorted(((m, n, l) for m in range(-M, M + 1) for n in range(-N, N + 1) for l in range(-L, L + 1)),
                   key=lambda t: (_kmag_float(Ss, *t), t))
    reps = []
    pr, pc, pv = [], [], []            # Psi triplets
    br, bc, bvm, bvr = [], [], [], []  # velocity triplets (mid, rad)
    gr, gc, glm, glr, ghm, ghr = [], [], [], [], [], []
    nb = 0
    for (m, n, l) in order:
        if (m, n, l) == (0, 0, 0) or seen[m + M, n + N, l + L]:
            continue
        ob = _orbit_block(Ss.alpha, Ss.gamma, m, n, l)
        S = ob["S"]
        # global flat index of every entry of a (3, *S.shape) orbit array
        gi = ((S.m + M) * sy + (S.n + N)) * sz + (S.l + L)
        seen.ravel()[gi[ob["support"]]] = True
        if not ob["psis"]:
            continue
        gflat = (np.arange(3)[:, None, None, None] * G + gi[None]).ravel()
        k = len(ob["psis"])
        for t, psi in enumerate(ob["psis"]):
            v = psi.ravel(); nz = np.nonzero(v)[0]
            pr.append(np.full(len(nz), nb + t)); pc.append(gflat[nz]); pv.append(v[nz])
            bm = ob["Bm"][t]; brd = ob["Br"][t]; nz = np.nonzero((bm != 0) | (brd != 0))[0]
            br.append(np.full(len(nz), nb + t)); bc.append(gflat[nz]); bvm.append(bm[nz]); bvr.append(brd[nz])
            reps.append((m, n, l))
        ii, jj = np.meshgrid(np.arange(nb, nb + k), np.arange(nb, nb + k), indexing="ij")
        gr.append(ii.ravel()); gc.append(jj.ravel())
        glm.append(ob["GL"][0].ravel()); glr.append(ob["GL"][1].ravel())
        ghm.append(ob["GH"][0].ravel()); ghr.append(ob["GH"][1].ravel())
        nb += k
    cat = np.concatenate
    shp = (nb, 3 * G)
    B = Basis()
    B.Ss, B.nb, B.reps = Ss, nb, reps
    B.Psi = sparse.csr_matrix((cat(pv), (cat(pr), cat(pc))), shape=shp)
    B.Bm = sparse.csr_matrix((cat(bvm), (cat(br), cat(bc))), shape=shp)
    B.Br = sparse.csr_matrix((cat(bvr), (cat(br), cat(bc))), shape=shp)
    mk = lambda vals: sparse.csr_matrix((cat(vals), (cat(gr), cat(gc))), shape=(nb, nb))
    B.GL = (mk(glm), mk(glr)); B.GH = (mk(ghm), mk(ghr))
    B.k2lo = np.array([Ss.k2_lo[r[0] + M, r[1] + N, r[2] + L] for r in reps])
    B.k2hi = np.array([Ss.k2_hi[r[0] + M, r[1] + N, r[2] + L] for r in reps])
    log(f"   basis: {nb} functions on the solve band {(M, N, L)}  ({time.time()-t0:.1f}s)")
    return B


def check_invariance(B: Basis):
    """A posteriori check, independent of how the basis was built: every potential Psi_k is EXACTLY (bitwise)
    pseudo-invariant under the three generators and exactly real ((Psi)_{-k} = conj (Psi)_k).  Returns True/raises."""
    Ss = B.Ss
    ids = np.arange(3 * np.prod(Ss.shape), dtype=float).reshape((3,) + Ss.shape) + 1.0
    from .fourier import GROUP_GENERATORS
    Pc = B.Psi.tocsc()
    for name in GROUP_GENERATORS:
        img = Ss._act(ids.astype(complex), name, True).real          # (g c)_j = sign_j c_{src_j}
        src = np.abs(img).astype(np.int64).ravel() - 1
        sgn = np.sign(img).ravel()
        gP = Pc[:, src].multiply(sgn[None, :]).tocsr()
        if (gP != B.Psi).nnz != 0:
            raise ValueError(f"basis potentials are not exactly invariant under {name}")
    flip = ids[:, ::-1, ::-1, ::-1].astype(np.int64).ravel() - 1
    if (Pc[:, flip].conj().tocsr() != B.Psi).nnz != 0:
        raise ValueError("basis potentials are not exactly real fields")
    return True


# ====================================================================================================================
# parallel helpers (fork; large arrays are inherited, never pickled)
# ====================================================================================================================
_G = {}


def _init_worker():
    try:
        from threadpoolctl import threadpool_limits
        _G["_tp"] = threadpool_limits(1)
    except Exception:
        pass


def n_workers(default=None):
    n = int(os.environ.get("CAP_WORKERS", default or os.cpu_count() or 1))
    return max(1, n)


def shared_fortran(nrow, ncol):
    """Anonymous shared (fork-inherited) float64 array in Fortran order, zero-initialised by the OS."""
    mm = mmap.mmap(-1, max(8, nrow * ncol * 8))
    return np.frombuffer(mm, dtype=np.float64).reshape((nrow, ncol), order="F"), mm


def _asm_cols(rng):
    j0, j1 = rng
    prob, Bm, Bc, A, vol = _G["prob"], _G["Bm"], _G["Bc"], _G["A"], _G["vol"]
    shp = (3,) + prob.Ss.shape
    W = np.empty((j1 - j0, Bm.shape[1]), complex)
    for t, j in enumerate(range(j0, j1)):
        W[t] = prob.apply_float(Bm[j].toarray().reshape(shp)).ravel()
    A[:, j0:j1] = vol * (Bc @ W.T).real
    return j1 - j0


def galerkin_parallel(prob: Problem, B: Basis, workers=None, chunk=16, log=print):
    """Float Galerkin matrix A_ij = <L_mu b_j, b_i> (FLOAT: used only to produce numerical columns)."""
    t0 = time.time()
    nb = B.nb
    A, mm = shared_fortran(nb, nb)
    _G.update(prob=prob, Bm=B.Bm, Bc=B.Bm.conj().tocsr(), A=A, vol=float(volume_arb(prob.Ss).mid()))
    jobs = [(j, min(nb, j + chunk)) for j in range(0, nb, chunk)]
    w = n_workers(workers)
    done = 0; last = time.time()
    if w == 1:
        for jb in jobs:
            done += _asm_cols(jb)
    else:
        with mp.get_context("fork").Pool(w, initializer=_init_worker) as pool:
            for k in pool.imap_unordered(_asm_cols, jobs, chunksize=4):
                done += k
                if time.time() - last > 300:
                    last = time.time(); log(f"      assembly {done}/{nb} columns ({time.time()-t0:.0f}s)")
    log(f"   Galerkin matrix {nb} x {nb} assembled with {w} workers ({time.time()-t0:.1f}s)")
    return A, mm


def lu_inplace(A, log=print):
    t0 = time.time()
    lu, piv, info = lapack.dgetrf(A, overwrite_a=1)
    if info != 0:
        raise ValueError(f"dgetrf info = {info}")
    if not np.shares_memory(lu, A):
        log("   (note: LAPACK made a copy of the matrix)")
    log(f"   LU done ({time.time()-t0:.1f}s)")
    return lu, piv


def lu_solve(lu, piv, Bf, trans=0):
    x, info = lapack.dgetrs(lu, piv, Bf, trans=trans, overwrite_b=1)
    if info != 0:
        raise ValueError(f"dgetrs info = {info}")
    return x


# ---------------------------------------------------------------- certified columns
# Besides the error bounds eps_j, eta_j the certificates return two pairings that cost nothing extra and remove the
# first-order dependence of the N x N matrices on the column errors (duality / Galerkin orthogonality):
#
#   (phi_i, x_j - x~_j) = <rho_j, y_i> = <rho_j, y~_i> + <rho_j, y_i - y~_i>,     rho_j = iota phi_j - L_mu x~_j,
#       D_ij := <rho_j, y~_i>  is computed (it is the Galerkin residual of column j paired with the coefficients of
#       y~_i, so it is at rounding level), and  |<rho_j, y_i - y~_i>| <= ||rho_j||_{H*} eta_i.
#   <E, y_i - y~_i> = <sigma_i, L_mu^{-1}E> = <sigma_i, z~> + <sigma_i, L_mu^{-1}E - z~>,   sigma_i = iota phi_i - L_mu^* y~_i,
#       s_i := <sigma_i, z~>  is computed, and  |<sigma_i, L_mu^{-1}E - z~>| <= ||sigma_i||_{H*} ||E - L_mu z~||_{H*} / c.
def _pot(coef):
    PsiT, absPsiT, g, shape = _G["PsiT"], _G["absPsiT"], _G["gpot"], _G["shape"]
    mid = (PsiT @ coef).reshape(shape)
    rad = (g * (absPsiT @ np.abs(coef)) * (1 + 2 * g)).reshape(shape) + ETA
    return Ball(mid, rad)


def basis_pairing(Xb, Rb, Ss: Space, r: Ball, Sr: Space):
    """Rigorous (mid, rad) of  <rho, b_k>/|T| = sum Re(conj(b_k) r)  for every basis function, r = representer
    coefficients of the functional rho on the band Sr (zero outside it).  Xb = [Re B, Im B], Rb = [rad B, rad B]."""
    m = np.zeros((3,) + Ss.shape, complex); rr = np.zeros((3,) + Ss.shape)
    M, N, L = min(Ss.M, Sr.M), min(Ss.N, Sr.N), min(Ss.L, Sr.L)
    sl = lambda S: (slice(None), slice(S.M - M, S.M + M + 1), slice(S.N - N, S.N + N + 1), slice(S.L - L, S.L + L + 1))
    m[sl(Ss)] = r.mid[sl(Sr)]; rr[sl(Ss)] = r.rad[sl(Sr)]
    p = np.concatenate([m.real.ravel(), m.imag.ravel()])[:, None]
    pr = np.concatenate([rr.ravel(), rr.ravel()])[:, None]
    # rig_matmul's gamma uses the full column count; the true sums have at most 48 terms -- valid, just generous
    gm, gr = V.rig_matmul(Xb, Rb, p, pr)
    return gm[:, 0], gr[:, 0]


def _matTvec(Mt, absMt, gm, gr):
    """Enclosure of M^T g for an exact float matrix M (given as its transpose view Mt and |M|^T) and g in gm +- gr."""
    g = V._gamma(Mt.shape[1] + 2)
    mid = Mt @ gm
    rad = (g * (absMt @ np.abs(gm)) + absMt @ gr) * (1 + 2 * g) + ETA
    return mid, rad


def _worker_mem_gb():
    """Memory attributable to this worker alone, in GB: its peak resident size minus the pages it merely shares with
    the parent (the inherited columns are read by every worker but exist once).  The first cloud run used the raw
    peak resident size, 12 GB instead of about 3 GB, and therefore ran 4 certification workers instead of 32."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    try:
        v = {}
        for line in open("/proc/self/smaps_rollup"):
            k = line.split(":")[0]
            if k in ("Rss", "Pss"):
                v[k] = int(line.split()[1]) / 1e6
        return max(0.05, peak - (v["Rss"] - v["Pss"]))
    except (OSError, KeyError, ValueError):
        return peak


def _cert(jj):
    t0 = time.time()
    prob, c, shape, Ss = _G["prob"], _G["c"], _G["shape"], _G["prob"].Ss
    j = _G["idxN"][jj]
    phi = Ball(_G["Bm"][j].toarray().reshape(shape), _G["Br"][j].toarray().reshape(shape))
    r, Sq = prob.residual_ball(phi, _pot(_G["Xi"][:, jj]))
    e = float(np.sqrt(Sq.Hstar_norm_sq_upper(r))) / c
    gm, gr = basis_pairing(_G["Xb"], _G["Rb"], Ss, r, Sq)
    dm, dr = _matTvec(_G["EtaT"], _G["absEtaT"], gm, gr)                 # D_ij = <rho_j, y~_i>/|T|, i = 1..N
    r, Sq = prob.residual_ball(phi, _pot(_G["Eta"][:, jj]), adjoint=True)
    h = float(np.sqrt(Sq.Hstar_norm_sq_upper(r))) / c
    sm = sr = 0.0
    if _G["Zeta"] is not None:
        gm, gr = basis_pairing(_G["Xb"], _G["Rb"], Ss, r, Sq)
        a, b = _matTvec(_G["Zeta"][None, :], _G["absZeta"][None, :], gm, gr)   # s_j = <sigma_j, z~>/|T|
        sm, sr = float(a[0]), float(b[0])
    return jj, e, h, dm, dr, sm, sr, time.time() - t0, _worker_mem_gb()


class Certificates:
    """eps_j, eta_j (H-norm error bounds of the columns), D (N x N, mid/rad, without |T|), s (N, mid/rad, without |T|)."""

    def __init__(self, N):
        self.eps = np.full(N, np.nan); self.etas = np.full(N, np.nan)
        self.Dm = np.zeros((N, N)); self.Dr = np.zeros((N, N)); self.sm = np.zeros(N); self.sr = np.zeros(N)

    def save(self, path, log=print):
        """Checkpoint.  A failed write (full disk) is reported once and never stops the run."""
        try:
            np.savez(path + ".tmp.npz", eps=self.eps, etas=self.etas, Dm=self.Dm, Dr=self.Dr, sm=self.sm, sr=self.sr)
            os.replace(path + ".tmp.npz", path)
        except OSError as e:
            if not getattr(self, "_warned", False):
                log(f"   WARNING: could not write the certificate checkpoint ({e}); continuing without it")
                self._warned = True
            try:
                os.remove(path + ".tmp.npz")
            except OSError:
                pass

    def load(self, path):
        d = np.load(path)
        if d["eps"].shape != self.eps.shape:
            return False
        self.eps, self.etas, self.Dm, self.Dr, self.sm, self.sr = (d[k].copy() for k in ("eps", "etas", "Dm", "Dr", "sm", "sr"))
        return True

    @property
    def done(self):
        return np.isfinite(self.eps)


def _cert_setup(prob, B, idxN, Xi, Eta, Zeta, c):
    if _G.get("cert_for") is Xi:
        return
    PsiT = B.Psi.T.tocsr()
    nnz_col = int(np.diff(PsiT.indptr).max()) if B.nb else 1
    _G.update(prob=prob, c=c, shape=(3,) + prob.Ss.shape, idxN=idxN, Bm=B.Bm, Br=B.Br, Xi=Xi, Eta=Eta, Zeta=Zeta,
              PsiT=PsiT, absPsiT=abs(PsiT).tocsr(), gpot=V._gamma(nnz_col + 2),
              Xb=sparse.hstack([B.Bm.real, B.Bm.imag]).tocsr(), Rb=sparse.hstack([B.Br, B.Br]).tocsr(),
              EtaT=Eta.T, absEtaT=np.abs(Eta).T, absZeta=None if Zeta is None else np.abs(Zeta), cert_for=Xi)
    prob.ball_grids()                       # computed once here, inherited by the workers


def certify_columns(prob, B, idxN, Xi, Eta, Zeta, c, which=None, workers=None, checkpoint=None, log=print):
    """A posteriori certificates for the columns `which` (default: all).  Returns (Certificates, info); entries of
    columns not yet certified are NaN.  `checkpoint` (path) is loaded if present and updated every 10 minutes."""
    t0 = time.time()
    N = len(idxN)
    ce = Certificates(N)
    if checkpoint and os.path.exists(checkpoint) and ce.load(checkpoint):
        log(f"   resuming certification: {int(ce.done.sum())}/{N} columns already done")
    todo = [jj for jj in (range(N) if which is None else which) if not ce.done[jj]]
    if not todo:
        return ce, dict(sec_per_col=0.0, rss_gb=0.0)
    _cert_setup(prob, B, idxN, Xi, Eta, Zeta, c)
    w = min(n_workers(workers), len(todo))
    secs, rss = [], 0.0
    last = time.time(); done = 0

    def take(res):
        nonlocal rss, done, last
        jj, e, h, dm, dr, sm, sr, s, r = res
        ce.eps[jj] = e * (1 + 1e-12); ce.etas[jj] = h * (1 + 1e-12)
        ce.Dm[:, jj] = dm; ce.Dr[:, jj] = dr; ce.sm[jj] = sm; ce.sr[jj] = sr
        secs.append(s); rss = max(rss, r); done += 1
        if time.time() - last > 600:
            last = time.time()
            if checkpoint:
                ce.save(checkpoint, log=log)
            rate = (time.time() - t0) / done
            log(f"      certified {done}/{len(todo)} columns; about {rate*(len(todo)-done)/3600:.1f} h left")
    if w == 1:
        for jj in todo:
            take(_cert(jj))
    else:
        with mp.get_context("fork").Pool(w, initializer=_init_worker) as pool:
            for res in pool.imap_unordered(_cert, todo, chunksize=1):
                take(res)
    if checkpoint:
        ce.save(checkpoint, log=log)
    log(f"   certified {len(todo)} columns with {w} workers: max eps = {np.nanmax(ce.eps):.2e}, max eta = {np.nanmax(ce.etas):.2e}; "
        f"{np.mean(secs):.1f} s and {rss:.2f} GB per column-pair worker  ({time.time()-t0:.1f}s)")
    return ce, dict(sec_per_col=float(np.mean(secs)), rss_gb=float(rss))


# ====================================================================================================================
# Galerkin columns (float) and the rigorous N x N matrices
# ====================================================================================================================
def select_VN(B: Basis, KN):
    """Indices of the basis functions spanning V_N = H restricted to |k| < K_N.
    SOUNDNESS: Pi_N must be the projector onto ALL of V_N, so the solve band has to contain every lattice point with
    |k| < K_N.  A point outside the band has |m| >= M+1 or |n| >= N+1 or |l| >= L+1, hence
    |k| >= min(alpha (M+1), (pi/2)(N+1), gamma (L+1)); we require that minimum to be >= K_N."""
    from .fourier import PI_MID, PI_RAD
    Ss = B.Ss
    reach = min(Ss.alpha * (Ss.M + 1), (PI_MID - PI_RAD) / 2 * (Ss.N + 1) * (1 - 4 * U), Ss.gamma * (Ss.L + 1))
    if not reach >= KN:
        raise ValueError(f"solve band {(Ss.M, Ss.N, Ss.L)} does not contain the ball |k| < K_N = {KN:.4f} (reach {reach:.4f})")
    KN2 = KN ** 2
    if np.any((B.k2lo < KN2) & (KN2 <= B.k2hi)):
        raise ValueError("ambiguous K_N")
    return np.nonzero(B.k2hi < KN2)[0]


def coercivity(prob, s_up):
    c_arb = 1 / arb(prob.Re) - arb(s_up) / arb(prob.KN) ** 2
    # float() of an Arb number rounds to nearest (the working precision is above 53 bits), so the result can lie
    # above the lower endpoint.  One step toward zero makes it a true lower bound for any rounding of the
    # conversion with error below one ulp (finding F10, 2026-11-26; the cloud runs up to 2026-11-25 used the
    # unstepped value, see docs/RESULTS_A2_targetRe224.md).
    c = float(np.nextafter(float(c_arb.lower()), 0.0))
    if not c > 0:
        raise ValueError(f"no coercivity: c = {c_arb}")
    if prob.mu < s_up:
        raise ValueError("mu must be >= s_up")
    return c_arb, c


def galerkin_columns(prob, B, idxN, extra_rhs=None, workers=None, log=print):
    """Numerical columns Xi = A^{-1} R, Eta = A^{-T} R (R = L2 pairings of the basis with the V_N basis), and
    Zeta = A^{-1} extra_rhs (the numerical L_mu^{-1}E when extra_rhs_i = <E, b_i>).  All FLOAT."""
    A, mm = galerkin_parallel(prob, B, workers=workers, log=log)
    vol = float(volume_arb(prob.Ss).mid())
    Rhs = np.asfortranarray((B.GL[0][:, idxN] * vol).toarray())
    lu, piv = lu_inplace(A, log=log)
    t0 = time.time()
    Xi = lu_solve(lu, piv, Rhs.copy(order="F"), trans=0)
    Eta = lu_solve(lu, piv, Rhs, trans=1)
    Zeta = None if extra_rhs is None else lu_solve(lu, piv, np.asfortranarray(np.asarray(extra_rhs, float).reshape(B.nb, -1).copy()))[:, 0]
    log(f"   {2*len(idxN)} numerical columns solved ({time.time()-t0:.1f}s)")
    del lu, A, mm                           # the shared mapping is released with its last reference
    return Xi, Eta, Zeta


def shifted_solve_bound(prob, B, Zeta, Pe: Ball, S2: Space, c, log=print):
    """Upper bound on ||L_mu^{-1}E||_H from a numerical z~ = sum zeta_k b_k:
         L_mu^{-1}E = z~ + L_mu^{-1}(E - L_mu z~)   =>   ||L_mu^{-1}E||_H <= ||z~||_H + ||E - L_mu z~||_{H*} / c.
    Returns (bound, rho_E) with rho_E >= ||E - L_mu z~||_{H*}."""
    PsiT = B.Psi.T.tocsr()
    g = V._gamma(int(np.diff(PsiT.indptr).max()) + 2)
    shape = (3,) + prob.Ss.shape
    pot = Ball((PsiT @ Zeta).reshape(shape), (g * (abs(PsiT) @ np.abs(Zeta)) * (1 + 2 * g)).reshape(shape) + ETA)
    rho = prob.residual_Hstar(Pe, pot, c, rhs_space=S2) * (1 + 1e-12)
    vol = volume_arb(prob.Ss)
    t = V.rig_matmul(B.GH[0], B.GH[1], Zeta[:, None], None)
    q = V.rig_matmul(Zeta[None, :].copy(), None, *t)
    zn = float(np.sqrt(max(0.0, q[0][0, 0] + q[1][0, 0]) * float(vol.upper())) * (1 + 8 * U))
    log(f"   ||L_mu^-1 E||_H <= ||z~||_H + rho_E/c = {zn:.4e} + {rho/c:.4e}   (rho_E = {rho:.3e})")
    return (zn + rho / c) * (1 + 4 * U), rho


def rigorous_matrices(B, idxN, Xi, Eta, D=None, log=print):
    """G_Phi, C~ = Phi^T GL Xi (+ D), G_X = Xi^T GH Xi, G_Y = Eta^T GH Eta as (mid, rad) pairs, WITHOUT the |T| factor
    and WITHOUT the remainder of C (that part is handled as a rank-one bound in CL_fast2)."""
    t0 = time.time()
    GLm, GLr = B.GL; GHm, GHr = B.GH
    GP = (GLm[idxN][:, idxN].toarray(), GLr[idxN][:, idxN].toarray())
    C = V.rig_matmul(GLm[idxN], GLr[idxN], Xi, None)
    if D is not None:                       # C_ij = (phi_i, x~_j) + <rho_j, y~_i>  (+ a remainder bounded separately)
        Cm = C[0] + D[0]
        C = (Cm, (C[1] + D[1] + 2 * U * np.abs(Cm)) * (1 + 4 * U) + ETA)
    T, Tr = V.rig_matmul(GHm, GHr, Xi, None); GX = V.rig_matmul(Xi.T, None, T, Tr)
    T, Tr = V.rig_matmul(GHm, GHr, Eta, None); GY = V.rig_matmul(Eta.T, None, T, Tr)
    del T, Tr
    log(f"   rigorous N x N matrices assembled ({time.time()-t0:.1f}s)")
    return GP, C, GX, GY


def dual_norms(B, idxN, GP, vol: arb):
    """a_i >= ||iota phi_i||_{H*} = ||phi_i||_{L2} / |k_i|  (phi_i lives on one sign-orbit, where |k| is constant).
    Not used by the default route any more (the duality remainder eta_i ||rho_j|| is far smaller); kept because
    |(phi_i, x_j - x~_j)| <= a_i eps_j is the fallback bound when D is not available."""
    phinorm = np.sqrt((np.diag(GP[0]) + np.diag(GP[1])) * float(vol.upper())) * (1 + 4 * U)
    kabs_lo = np.sqrt(B.k2lo[idxN]) * (1 - 4 * U)
    return phinorm / kabs_lo * (1 + 4 * U)


def functional_pairings(B, Pe: Ball, S2: Space):
    """Rigorous (mid, rad) of <E, b_k>/|T| for every basis function; Pe = representer of E on the band S2."""
    return basis_pairing(sparse.hstack([B.Bm.real, B.Bm.imag]).tocsr(), sparse.hstack([B.Br, B.Br]).tocsr(), B.Ss, Pe, S2)


def bounds(prob, B, idxN, Xi, Eta, Zeta, ce: Certificates, c_arb, c, Pe=None, S2=None, delta=None, ebm=None, ebr=None, log=print):
    """From certified columns to (C_L, eta, pieces).  Raises ValueError if the inverse of G_Phi - mu C is not verified."""
    vol = volume_arb(prob.Ss)
    GP, C, GX, GY = rigorous_matrices(B, idxN, Xi, Eta, D=(ce.Dm, ce.Dr), log=log)
    # remainder of C: |<rho_j, y_i - y~_i>| <= eta_i * ||rho_j||_{H*},  ||rho_j||_{H*} <= c * eps_j
    CL, pc = V.CL_fast2(GP, C, GX, GY, prob.mu, ce.eps, ce.etas, ce.etas, ce.eps * c * (1 + 4 * U), c_arb, vol, log=log)
    pc["GXdiag"] = np.diag(GX[0]).copy(); pc["GYdiag"] = np.diag(GY[0]).copy()
    # sign of det(G_Phi - mu C) = sign of det R, because ||I - R A|| < 1 (instability criterion; not used by the
    # existence proof, and a failure here does not affect it)
    try:
        pc["det_sign"], pc["det_sign_e"] = V.det_sign(pc["Rm"])
        log(f"   sign det(G - mu C) = {pc['det_sign']:+d}  (verified: ||X_L Pi R X_U - I||_inf <= {pc['det_sign_e']:.2e}; "
            f"||R_X|| <= {pc['nRX']:.4e}, ||R_Y|| <= {pc['nRY']:.4e})")
    except ValueError as ex:
        pc["det_sign"], pc["det_sign_e"] = 0, None
        log(f"   sign det(G - mu C): NOT VERIFIED ({ex})")
    eta = None
    if Pe is not None:
        if ebm is None:
            ebm, ebr = functional_pairings(B, Pe, S2)
        first, rhoE, s = delta / c, None, None
        if Zeta is not None:
            b, rhoE = shifted_solve_bound(prob, B, Zeta, Pe, S2, c, log=log)
            first = min(first, b); s = (ce.sm, ce.sr)
        eta = V.eta_bound(pc, ebm, ebr, Eta, ce.eps, ce.etas, delta, c, prob.mu, vol, first=first, s=s, rhoE=rhoE, log=log)
    return CL, eta, pc


def verified_CL(prob: Problem, s_up: float, Pe: Ball = None, S2: Space = None, delta: float = None, workers=None,
                log=print, checkpoint=None):
    """Verified C_L >= ||L^{-1}||_{H*->H}, and (if the residual functional is given) eta >= ||L^{-1}E||_H.
    Returns (C_L arb, eta float or None, info dict)."""
    t0 = time.time()
    B = build_basis(prob.Ss, log=log)
    check_invariance(B)
    idxN = select_VN(B, prob.KN)
    N = len(idxN)
    log(f"   N = dim V_N = {N}")
    c_arb, c = coercivity(prob, s_up)
    vol = volume_arb(prob.Ss)
    ebm = ebr = None
    if Pe is not None:
        ebm, ebr = functional_pairings(B, Pe, S2)
    Xi, Eta, Zeta = galerkin_columns(prob, B, idxN, extra_rhs=None if ebm is None else ebm * float(vol.mid()),
                                     workers=workers, log=log)
    ce, cinfo = certify_columns(prob, B, idxN, Xi, Eta, Zeta, c, workers=workers, checkpoint=checkpoint, log=log)
    CL, eta, pc = bounds(prob, B, idxN, Xi, Eta, Zeta, ce, c_arb, c, Pe=Pe, S2=S2, delta=delta, ebm=ebm, ebr=ebr, log=log)
    info = dict(c=c, N=N, nb=B.nb, eps_max=float(ce.eps.max()), eta_max=float(ce.etas.max()), f=pc["f"], route="fast2",
                det_sign=pc.get("det_sign", 0),
                eps_l2=float(np.sqrt((ce.eps ** 2).sum())), etas_l2=float(np.sqrt((ce.etas ** 2).sum())), **cinfo,
                seconds=time.time() - t0)
    return CL, eta, info
