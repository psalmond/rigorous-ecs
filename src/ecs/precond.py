"""Streak (mean-flow) block preconditioner for the Stokes-preconditioned
Newton operator  J v = v + S dN(u; P v)  of the graded solver
(ecs.mapped.WaleffeMapped), S = Lap^{-1} * Re.

Idea (imported from lower-branch asymptotics: Hall & Sherwin 2010 vortex-wave
interaction; Beaume, Knobloch et al. reduced mean + fluctuation model).
Exact coherent states in this regime are a strong streamwise-independent
streak/roll field U(y, z) plus a weak streamwise-dependent wave (here
E3d/E' ~ 5e-3).  Linearising about U alone gives an operator that commutes
with x-translations, i.e. it is BLOCK-DIAGONAL in kx.  Each block acts on
one streamwise harmonic as a 2D (y, z) problem of size 3 * Ny * Nz_active,
small enough to factorise densely.  Using the exact inverse of these blocks
as a right preconditioner leaves  J M^{-1} = I + O(wave amplitude), so
GMRES needs few iterations.

The same block structure is the natural approximate inverse for the later
computer-assisted proof (Newton-Kantorovich with A = M^{-1}): its defect
|I - A J| is controlled by the wave amplitude, which is small on the lower
branch.

Symmetry is not imposed inside the blocks.  The streak operator is
equivariant, so on the symmetric subspace M coincides with the mean-flow
part of J and maps symmetric vectors to symmetric vectors.
"""

from __future__ import annotations

import time

import numpy as np
import scipy.fft as sf
from scipy.linalg import lu_factor, lu_solve


class StreakPreconditioner:
    def __init__(self, W, h, log=None, batch=256, keep_dense=(), only=None, single=False):
        """W: WaleffeMapped; h: base state (hybrid, projected)."""
        t0 = time.time()
        self.W = W
        Nx, Ny, Nz = W.Nx, W.Ny, W.Nz
        mx = np.rint(sf.fftfreq(Nx) * Nx).astype(int)
        mz = np.rint(sf.fftfreq(Nz) * Nz).astype(int)
        self.kz_idx = np.where(np.abs(mz) < Nz / 3)[0]
        self.kz = W.KZ[0, 0, self.kz_idx]
        self.kx_list = [i for i in range(Nx) if 0 <= mx[i] < Nx / 3]  # m >= 0; negatives by conjugation
        if only is not None:
            self.kx_list = [i for i in self.kx_list if i in only]
        self.neg_of = {i: (-mx[i]) % Nx for i in self.kx_list}
        nz = len(self.kz_idx)
        mz_act = mz[self.kz_idx]
        pos = {m: k for k, m in enumerate(mz_act)}
        self.zperm = np.array([pos[-m] for m in mz_act])  # block index of -kz
        self.shape = (3, Ny, nz)
        self.n = 3 * Ny * nz
        # mean flow (kx = 0 slice) in physical (s, z)
        U = np.real(sf.ifft(h[:, 0, :, :] / Nx, axis=2))  # (3, Ny, Nz)
        Hm = np.zeros((3, 1, Ny, Nz), complex)
        Hm[:, 0] = h[:, 0]
        Om = np.real(sf.ifft(W.curl(Hm)[:, 0] / Nx, axis=2))  # curl of mean (only kx=0 terms survive)
        self.U, self.Om = U, Om
        self.lu = {}
        self.dense = {}
        for i in self.kx_list:
            M = self._dense_block(i, batch, dtype=np.complex64 if single else complex)
            if i in keep_dense:
                self.dense[i] = M.copy()
            if single:  # complex64 LU: half the memory; only the preconditioner is approximated
                M = M.astype(np.complex64)
            self.lu[i] = lu_factor(M, overwrite_a=True, check_finite=False)
        self.build_time = time.time() - t0
        if log:
            log(f"      streak preconditioner: {len(self.kx_list)} kx blocks of size {self.n}, built in {self.build_time:.1f}s")

    # -------- single-harmonic operators on arrays of shape (B, 3, Ny, nz) --------
    def _blk(self, Mstack, i, v):
        """Apply per-kz dense s-blocks for harmonic i to v (B, c, Ny, nz) or (B, Ny, nz)."""
        Mk = Mstack[self.W._kidx[i, self.kz_idx]]  # (nz, Ny, Ny)
        if v.ndim == 4:
            return np.einsum("zst,bctz->bcsz", Mk, v, optimize=True)
        return np.einsum("zst,btz->bsz", Mk, v, optimize=True)

    def _ddy(self, v):
        return np.einsum("st,...tz->...sz", self.W.Dy, v, optimize=True)

    def _proj(self, i, v):
        kx = self.W.KX[i, 0, 0]
        kz = self.kz[None, None, :]
        div = 1j * kx * v[:, 0] + self._ddy(v[:, 1]) + 1j * kz * v[:, 2]
        phi = self._blk(self.W._LapInv, i, div)
        return v - np.stack([1j * kx * phi, self._ddy(phi), 1j * kz * phi * np.ones_like(phi)], axis=1)

    def _curl(self, i, v):
        kx = self.W.KX[i, 0, 0]
        kz = self.kz[None, None, :]
        return np.stack([
            self._ddy(v[:, 2]) - 1j * kz * v[:, 1],
            1j * kz * v[:, 0] - 1j * kx * v[:, 2],
            1j * kx * v[:, 1] - self._ddy(v[:, 0]),
        ], axis=1)

    def _to_phys_z(self, v):
        full = np.zeros(v.shape[:-1] + (self.W.Nz,), complex)
        full[..., self.kz_idx] = v
        return sf.ifft(full, axis=-1, workers=2)

    def _from_phys_z(self, f):
        return sf.fft(f, axis=-1, workers=2)[..., self.kz_idx]

    @staticmethod
    def _cross(a, b):
        return np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1],
                         a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
                         a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)

    def apply_block(self, i, v):
        """M_i v = v + S P [ U x curl(Pv) + (Pv) x Om ]  for harmonic i, batched."""
        pv = self._proj(i, v)
        w = self._to_phys_z(self._curl(i, pv))
        pvp = self._to_phys_z(pv)
        U = self.U[None].astype(complex)
        Om = self.Om[None].astype(complex)
        prod = self._cross(U, w) + self._cross(pvp, Om)
        dn = self._proj(i, self._from_phys_z(prod))
        return v + self.W.Re * self._blk(self.W._LapInv, i, dn)

    def _dense_block(self, i, batch, dtype=complex):
        n = self.n
        M = np.empty((n, n), dtype)
        for b0 in range(0, n, batch):
            b1 = min(n, b0 + batch)
            E = np.zeros((b1 - b0, n), complex)
            E[np.arange(b1 - b0), np.arange(b0, b1)] = 1.0
            out = self.apply_block(i, E.reshape((b1 - b0,) + self.shape))
            M[:, b0:b1] = out.reshape(b1 - b0, n).T
        return M

    # -------- application to a full hybrid array / real vector --------
    def solve_hybrid(self, r):
        out = r.copy()
        for i in self.kx_list:
            blk = r[:, i][:, :, self.kz_idx].reshape(-1)
            sol = lu_solve(self.lu[i], blk.astype(self.lu[i][0].dtype), check_finite=False).astype(complex).reshape(self.shape)
            tmp = out[:, i].copy()
            tmp[:, :, self.kz_idx] = sol
            out[:, i] = tmp
            j = self.neg_of[i]
            if j != i:
                # real fields: harmonic -kx at kz <-> conj of harmonic +kx at -kz, so M_{-i} = Pz conj(M_i) Pz
                bn = r[:, j][:, :, self.kz_idx][:, :, self.zperm]
                xs = lu_solve(self.lu[i], np.conj(bn).reshape(-1).astype(self.lu[i][0].dtype), check_finite=False).astype(complex).reshape(self.shape)
                soln = np.conj(xs)[:, :, self.zperm]
                tmp = out[:, j].copy()
                tmp[:, :, self.kz_idx] = soln
                out[:, j] = tmp
        return out

    def solve_one(self, r, i, out):
        """Block solve for harmonic i (and its negative partner); writes into out (hybrid array)."""
        blk = r[:, i][:, :, self.kz_idx].reshape(-1)
        sol = lu_solve(self.lu[i], blk.astype(self.lu[i][0].dtype), check_finite=False).astype(complex).reshape(self.shape)
        tmp = out[:, i].copy(); tmp[:, :, self.kz_idx] = sol; out[:, i] = tmp
        j = self.neg_of[i]
        if j != i:
            bn = r[:, j][:, :, self.kz_idx][:, :, self.zperm]
            xs = lu_solve(self.lu[i], np.conj(bn).reshape(-1).astype(self.lu[i][0].dtype), check_finite=False).astype(complex).reshape(self.shape)
            tmp = out[:, j].copy(); tmp[:, :, self.kz_idx] = np.conj(xs)[:, :, self.zperm]; out[:, j] = tmp

    def __call__(self, xvec):
        """Projected preconditioner  P M^-1 P + (I - P),  P = the solver's projection (dealias, symmetry,
        div-free).  The Newton operator is exactly the identity on range(I - P), but the streak blocks are
        not symmetry-projected: on the non-symmetric sector they behave like the (unstable) streak
        linearisation and were O(1) wrong there (|M^-1 v - v| = 0.81|v|).  Unprojected, every Newton update
        injected non-symmetric junk that came back as residual, and GMRES stagnated (session 25:
        201 its / rel res 0.14 unprojected vs 24 its / 9e-7 projected, on the same system)."""
        W = self.W
        h = W.from_vec(xvec)
        hp = W.project(h)
        return W.phys(W.project(self.solve_hybrid(hp)) + (h - hp)).ravel()


class HarmonicSGS:
    """Symmetric block Gauss-Seidel over streamwise harmonics (harmonic-balance / vortex-wave-interaction
    preconditioner).  Splits the Newton operator about a 3D state u = U + u_w (U = streamwise mean) as
        J = M + C,   M = block-diagonal in kx (exact streak blocks, StreakPreconditioner),
                     C v = S P[u_w x curl(P v) + (P v) x curl u_w]   (wave coupling: shifts kx by the wave's)
    and applies one symmetric GS sweep over the harmonics m = 0..mmax (forward then backward), followed by
    a block-Jacobi correction of the harmonics m > mmax.  C has no diagonal blocks (u_w has no kx = 0
    content), so each GS update is  y_m = M_m^-1 (r_m - [C y]_m)  with the latest y.
    Cost per application: 2*mmax + 2 evaluations of C (one full-grid bilinear term each)."""

    def __init__(self, pc, h, mmax=2):
        self.pc, self.W, self.mmax = pc, pc.W, mmax
        W = self.W
        uw = h.copy(); uw[:, 0] = 0.0
        self.uw = W.phys(uw)
        self.cw = W.phys(W.curl(uw))
        mx = np.rint(sf.fftfreq(W.Nx) * W.Nx).astype(int)
        self.low = sorted([i for i in pc.kx_list if mx[i] <= mmax], key=lambda i: mx[i])
        self.high = [i for i in pc.kx_list if mx[i] > mmax]

    def C(self, y):
        W = self.W
        py = W.project(y)
        prod = W._cross(self.uw, W.phys(W.curl(py))) + W._cross(W.phys(py), self.cw)
        return W.stokes_solve(W.project(W.spec(prod)))

    def solve_hybrid(self, r):
        y = np.zeros_like(r)
        for i in self.low:                      # forward sweep
            self.pc.solve_one(r - self.C(y), i, y)
        for i in reversed(self.low[:-1]):       # backward sweep
            self.pc.solve_one(r - self.C(y), i, y)
        res = r - self.C(y)                     # block-Jacobi for the high harmonics
        for i in self.high:
            self.pc.solve_one(res, i, y)
        return y

    def __call__(self, xvec):
        W = self.W
        h = W.from_vec(xvec)
        hp = W.project(h)
        return W.phys(W.project(self.solve_hybrid(hp)) + (h - hp)).ravel()


def block_eigs(pc, i):
    """Eigenvalues/vectors of the linearisation restricted to harmonic i, for an
    x-INDEPENDENT base state (then the block is exact):  A_i = (Lap/Re) M_i.
    Spurious eigenvalues -k^2/Re from gradient fields are stable and harmless."""
    W = pc.W
    M = pc.dense[i]
    n = pc.n
    nz = len(pc.kz_idx)
    Lb = np.zeros((n, n), complex)
    idx = np.arange(n).reshape(pc.shape)
    for c in range(3):
        for k in range(nz):
            q = idx[c, :, k]
            Lb[np.ix_(q, q)] = W._Lap[W._kidx[i, pc.kz_idx[k]]]
    from scipy.linalg import eig
    vals, vecs = eig((Lb / W.Re) @ M)
    return vals, vecs


def block_vec_to_field(pc, i, v, theta=0.0):
    """Real hybrid field from a block eigenvector of harmonic i (plus conjugate partner)."""
    W = pc.W
    h = np.zeros((3, W.Nx, W.Ny, W.Nz), complex)
    vb = (np.exp(1j * theta) * v).reshape(pc.shape)
    tmp = h[:, i]
    tmp[:, :, pc.kz_idx] = vb
    h[:, i] = tmp
    j = pc.neg_of[i]
    if j != i:
        tmp = h[:, j]
        tmp[:, :, pc.kz_idx] = np.conj(vb)[:, :, pc.zperm]
        h[:, j] = tmp
    return h


_SYM_BASIS_CACHE = {}


def block_sym_basis(pc, i):
    key = (pc.W.Nx, pc.W.Ny, pc.W.Nz, pc.W.Lx, pc.W.Lz, pc.W.a, tuple(pc.W.syms), i)
    if key not in _SYM_BASIS_CACHE:
        _SYM_BASIS_CACHE[key] = _block_sym_basis(pc, i)
    return _SYM_BASIS_CACHE[key]


def _block_sym_basis(pc, i):
    """Orthonormal basis of the block-i subspace invariant under the symmetries that act
    WITHIN a single streamwise harmonic (those with no x-reflection: 'wall', 's1').
    The remaining generator (s2, x-reflection) pairs harmonic i with -i and only fixes
    the phase of the real field built from a block eigenvector."""
    from .waleffe import SYMS
    W = pc.W
    n = pc.n
    Ny = W.Ny
    m = int(round(W.KX[i, 0, 0] * W.Lx / (2 * np.pi)))
    ops = []
    for name in W.syms:
        sg, R, sh = SYMS[name]
        if R[0] == -1:
            continue
        sidx = W._s_index[name]
        zp = pc.zperm if R[2] == -1 else np.arange(len(pc.kz_idx))
        phase_x = np.exp(1j * np.pi * 2 * m * sh[0])            # shift sh[0]*Lx in x
        phase_z = np.exp(1j * pc.kz[zp] * sh[2] * W.Lz) if R[2] == 1 else np.exp(-1j * pc.kz[zp] * sh[2] * W.Lz)
        S = np.zeros((n, n), complex)
        idx = np.arange(n).reshape(pc.shape)
        for c in range(3):
            for k in range(len(pc.kz_idx)):
                for j in range(Ny):
                    S[idx[c, j, k], idx[c, sidx[j], zp[k]]] = sg[c] * phase_x * phase_z[k]
        ops.append(S)
    Q = np.eye(n, dtype=complex)
    for S in ops:
        Q = Q @ (0.5 * (np.eye(n) + S))
    w, V = np.linalg.eigh(0.5 * (Q + Q.conj().T))
    return V[:, w > 0.5]


def block_eigs_sym(pc, i):
    """Eigenpairs of the harmonic-i linearisation restricted to its (wall, s1)-symmetric subspace."""
    vals_all = None
    W = pc.W
    n = pc.n
    nz = len(pc.kz_idx)
    Lb = np.zeros((n, n), complex)
    idx = np.arange(n).reshape(pc.shape)
    for c in range(3):
        for k in range(nz):
            q = idx[c, :, k]
            Lb[np.ix_(q, q)] = W._Lap[W._kidx[i, pc.kz_idx[k]]]
    A = (Lb / W.Re) @ pc.dense[i]
    B = block_sym_basis(pc, i)
    from scipy.linalg import eig
    vals, Y = eig(B.conj().T @ A @ B)
    return vals, B @ Y
