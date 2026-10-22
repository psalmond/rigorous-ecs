"""Waleffe flow on a GRADED wall-normal grid (mapped Fourier), clustering
resolution at the critical layer y = 0.

Coordinates
-----------
x, z: uniform Fourier (periods Lx, Lz), 2/3-dealiased.
y: the free-slip slab |y| <= 1 is extended to the period-4 interval as in
ecs.waleffe (mirror symmetry about the walls).  On that period we use the
analytic, period-preserving map

    y(s) = s - (a/pi) sin(pi s),      J(s) = dy/ds = 1 - a cos(pi s),   0 <= a < 1,

with s uniform.  Grid spacing in y is J * (uniform spacing): finer by
1/(1 - a) at the critical layer s = y = 0 (and at its mirror image y = 2),
coarser by 1/(1 + a) at the walls (s = +-1), where the flow is smooth.
The map is odd in s and mirror-symmetric about s = +-1, so every symmetry
of the problem (wall, s1, s2) acts on the s-grid exactly as on the y-grid.

Discretisation ("hybrid" representation)
----------------------------------------
Arrays h have shape (3, Nx, Ny, Nz): Fourier in x and z, POINT VALUES in s.
d/dy = diag(1/J) Ds, with Ds the Fourier differentiation matrix in s
(Nyquist mode removed, so Ds is exactly skew-symmetric).  Hence d/dy is
skew-adjoint in the J-weighted inner product  <u, v>_J = sum_s J(s) u v.

Per wavenumber pair (kx, kz) every linear operator is a dense Ny x Ny block:
    Lap_k = -(kx^2 + kz^2) I + Dy Dy
Leray projection:   P h = h - grad_k Lap_k^{-1} div_k h
The discrete divergence of P h is zero to round-off, P is idempotent and
J-orthogonal, and Lap_k commutes with Dy, so P, Lap and its inverse all
commute.  (This is the block structure of channel-flow DNS, Kim-Moin-Moser
1987, transplanted to a mapped Fourier basis: Kosloff-Tal-Ezer 1993,
Bayliss-Turkel adaptive mappings.)

The s direction is NOT dealiased (collocation, as in wall-normal Chebyshev
codes); the rotational nonlinear term u x omega is exactly energy-neutral
pointwise, so the discrete energy budget is exact in the time-continuous
limit regardless.  With a = 0 and dealias_s=True the class reproduces
ecs.waleffe.Waleffe (gate M1).
"""

from __future__ import annotations

import numpy as np
import scipy.fft as sf

from .waleffe import SYMS, WORKERS, _flip_index


def fourier_diff_matrix(N, period):
    """Real, skew-symmetric spectral differentiation matrix on N equispaced points."""
    k = 2 * np.pi * sf.fftfreq(N) * N / period
    k[N // 2] = 0.0  # remove Nyquist -> exact skew-symmetry
    I = np.eye(N)
    return np.real(sf.ifft(1j * k[:, None] * sf.fft(I, axis=0), axis=0))


class WaleffeMapped:
    def __init__(self, Lx, Lz, Nx, Ny, Nz, Re, a=0.5, syms=("wall", "s1", "s2"), dealias_s=False):
        assert Ny % 4 == 0 and Nx % 2 == 0 and Nz % 2 == 0
        assert 0.0 <= a < 1.0
        if dealias_s and a != 0.0:
            raise ValueError("s-dealiasing commutes with the projection only for a = 0")
        self.Lx, self.Lz, self.Re, self.a = float(Lx), float(Lz), float(Re), float(a)
        self.Nx, self.Ny, self.Nz = Nx, Ny, Nz
        self.syms = tuple(syms)
        self.dealias_s = dealias_s
        self.x = np.arange(Nx) * self.Lx / Nx
        self.z = np.arange(Nz) * self.Lz / Nz
        S = np.arange(Ny) * 4.0 / Ny
        self.s = S - 1.0
        self.y = self.s - (a / np.pi) * np.sin(np.pi * self.s)
        self.J = 1.0 - a * np.cos(np.pi * self.s)
        self.Jsum = self.J.sum()
        Ds = fourier_diff_matrix(Ny, 4.0)
        self.Dy = Ds / self.J[:, None]
        mx = sf.fftfreq(Nx) * Nx
        mz = sf.fftfreq(Nz) * Nz
        kx = 2 * np.pi * mx / self.Lx
        kz = 2 * np.pi * mz / self.Lz
        sh = (Nx, Ny, Nz)
        self.KX = np.broadcast_to(kx[:, None, None], sh).copy()
        self.KZ = np.broadcast_to(kz[None, None, :], sh).copy()
        self.mask = np.broadcast_to(((np.abs(mx)[:, None] < Nx / 3) & (np.abs(mz)[None, :] < Nz / 3))[:, None, :], sh).copy()
        # per-(kx,kz) Laplacian blocks, grouped by kperp^2
        kp2 = (kx[:, None] ** 2 + kz[None, :] ** 2)
        uniq, inv = np.unique(np.round(kp2, 12), return_inverse=True)
        self._kp2_uniq = uniq
        self._kidx = inv.reshape(Nx, Nz)
        DD = self.Dy @ self.Dy
        self._Lap = np.stack([DD - q * np.eye(Ny) for q in uniq])
        self._LapInv = np.stack([np.linalg.pinv(M, rcond=1e-12) if q == 0 else np.linalg.inv(M) for q, M in zip(uniq, self._Lap)])
        self._cn_cache = {}
        if dealias_s:
            ms = sf.fftfreq(Ny) * Ny
            self._Fs = np.real(sf.ifft((np.abs(ms) < Ny / 3)[:, None] * sf.fft(np.eye(Ny), axis=0), axis=0))
        # forcing and laminar state
        Yg = np.broadcast_to(self.y[None, :, None], sh)
        f = np.zeros((3,) + sh)
        f[0] = np.sqrt(2.0) * np.pi**2 / (4.0 * self.Re) * np.sin(np.pi * Yg / 2.0)
        self.fh = self.spec(f)
        lam = np.zeros((3,) + sh)
        lam[0] = np.sqrt(2.0) * np.sin(np.pi * Yg / 2.0)
        self.lam = lam
        self.lamh = self.spec(lam)
        self.gh = np.zeros_like(self.fh)
        # symmetry: x,z act by Fourier flips/phases; s acts by grid-index maps
        self._xz_phase = {}
        self._s_index = {}
        j = np.arange(Ny)
        for name, (sg, R, sh_frac) in SYMS.items():
            ax, ay, az = sh_frac[0] * self.Lx, sh_frac[1] * 4.0, sh_frac[2] * self.Lz
            self._xz_phase[name] = np.exp(1j * (R[0] * self.KX * ax + R[2] * self.KZ * az))
            # point values: (S u)(S_j) = s_c u(R*S_j + shift) -> source index (R*j + shift*Ny/4) mod Ny
            self._s_index[name] = (R[1] * j + int(round(ay * Ny / 4.0))) % Ny

    def set_Re(self, Re):
        if float(Re) != self.Re:
            self._cn_cache = {}   # CN block inverses depend on Re (cache is keyed by dt only)
        self.fh *= self.Re / float(Re)
        self.Re = float(Re)

    # ------------------------------------------------------------- transforms (hybrid)
    def spec(self, u):
        return sf.fftn(u, axes=(1, 3), workers=WORKERS)

    def phys(self, h):
        return sf.ifftn(h, axes=(1, 3), workers=WORKERS).real

    # ------------------------------------------------------------- block operators
    def _blocks(self, M, h):
        """Apply per-(kx,kz) block M[kidx] along the s axis of h (3,Nx,Ny,Nz) or (Nx,Ny,Nz)."""
        Mk = M[self._kidx]  # (Nx, Nz, Ny, Ny)
        if h.ndim == 4:
            return np.einsum("xzst,cxtz->cxsz", Mk, h, optimize=True)
        return np.einsum("xzst,xtz->xsz", Mk, h, optimize=True)

    def ddy(self, h):
        return np.einsum("st,...tz->...sz", self.Dy, h, optimize=True)

    def lap(self, h):
        return self._blocks(self._Lap, h)

    def lap_inv(self, h):
        return self._blocks(self._LapInv, h)

    def div(self, h):
        return 1j * self.KX * h[0] + self.ddy(h[1]) + 1j * self.KZ * h[2]

    def grad(self, phi):
        return np.stack([1j * self.KX * phi, self.ddy(phi), 1j * self.KZ * phi])

    # ------------------------------------------------------------- projections
    def project_div(self, h):
        return h - self.grad(self.lap_inv(self.div(h)))

    def apply_sym(self, h, name):
        sg, R, _ = SYMS[name]
        out = h
        if R[0] == -1:
            out = _flip_index(out, 1)
        if R[2] == -1:
            out = _flip_index(out, 3)
        out = out * self._xz_phase[name][None]
        out = out[:, :, self._s_index[name], :]
        return out * np.array(sg)[:, None, None, None]

    def project_sym(self, h):
        out = h
        for name in self.syms:
            out = 0.5 * (out + self.apply_sym(out, name))
        return out

    def _dealias(self, h):
        h = h * self.mask[None]
        if self.dealias_s:
            h = np.einsum("st,cxtz->cxsz", self._Fs, h, optimize=True)
        return h

    def project(self, h):
        return self.project_div(self.project_sym(self._dealias(h)))

    # ------------------------------------------------------------- nonlinear terms
    def curl(self, h):
        return np.stack([
            self.ddy(h[2]) - 1j * self.KZ * h[1],
            1j * self.KZ * h[0] - 1j * self.KX * h[2],
            1j * self.KX * h[1] - self.ddy(h[0]),
        ])

    @staticmethod
    def _cross(a, b):
        return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])

    def nonlin(self, h):
        u = self.phys(h)
        w = self.phys(self.curl(h))
        return self.project(self.spec(self._cross(u, w)))

    def dnonlin(self, h, v):
        u = self.phys(h)
        wu = self.phys(self.curl(h))
        vv = self.phys(v)
        wv = self.phys(self.curl(v))
        return self.project(self.spec(self._cross(u, wv) + self._cross(vv, wu)))

    # ------------------------------------------------------------- generic linear interface
    def visc(self, h):
        return self.lap(h) / self.Re

    def stokes_solve(self, h):
        return self.Re * self.lap_inv(h)

    def cn_apply(self, h, ex, dt):
        key = round(dt * 1e12) / 1e12
        if key not in self._cn_cache:
            I = np.eye(self.Ny)
            Ai = np.stack([np.linalg.inv(I - 0.5 * dt * M / self.Re) for M in self._Lap])
            Ap = np.stack([I + 0.5 * dt * M / self.Re for M in self._Lap])
            self._cn_cache[key] = (Ai, Ap)
        Ai, Ap = self._cn_cache[key]
        return self._blocks(Ai, self._blocks(Ap, h) + dt * ex)

    def rhs(self, h):
        return self.nonlin(h) + self.visc(h) + self.project(self.fh) + self.gh

    def step(self, h, dt, nsteps, Nprev=None):
        fh = self.project(self.fh) + self.gh
        Nm = self.nonlin(h) if Nprev is None else Nprev
        first = Nprev is None
        for _ in range(nsteps):
            N0 = self.nonlin(h)
            ex = N0 if first else 1.5 * N0 - 0.5 * Nm
            first = False
            h = self.project(self.cn_apply(h, ex + fh, dt))
            Nm = N0
        return h, Nm

    # ------------------------------------------------------------- inner products / diagnostics
    def inner(self, h1, h2):
        """J-weighted volume mean of u1 . u2 (Parseval in x, z)."""
        n2 = (self.Nx * self.Nz) ** 2
        per_s = np.real(np.sum(np.conj(h1) * h2, axis=(0, 1, 3))) / n2
        return float(np.sum(self.J * per_s) / self.Jsum)

    def norm(self, h):
        return np.sqrt(max(self.inner(h, h), 0.0))

    def energy(self, h):
        return 0.5 * self.inner(h, h)

    def dissipation(self, h):
        """mean |grad u|^2 = -<u, Lap u>_J (exact for the discrete operators)."""
        return -self.inner(h, self.lap(h))

    def input_power(self, h):
        return self.inner(self.fh, h)

    def to_vec(self, h):
        return self.phys(h).ravel()

    def from_vec(self, x):
        return self.spec(x.reshape(3, self.Nx, self.Ny, self.Nz))


def from_uniform(Wu, uh_uniform, Wm):
    """Spectrally interpolate a state of the uniform solver onto a mapped grid.
    Exact evaluation of the (dealiased) uniform Fourier series at y(s_j)."""
    Ny = Wu.Ny
    my = sf.fftfreq(Ny) * Ny
    ky = 2 * np.pi * my / 4.0
    keep = np.abs(my) < Ny / 3
    E = np.exp(1j * np.outer(Wm.y + 1.0, ky[keep])) / Ny  # (Nym, nk)
    # x,z: copy retained Fourier modes into the new (possibly larger) x,z grids
    hy = np.einsum("jk,cxkz->cxjz", E, uh_uniform[:, :, keep, :])
    out = np.zeros((3, Wm.Nx, Wm.Ny, Wm.Nz), complex)
    def idx(N, M):
        m = np.rint(sf.fftfreq(N) * N).astype(int)
        k = np.abs(m) < N / 3
        return np.where(k)[0], m[k] % M
    ix, jx = idx(Wu.Nx, Wm.Nx)
    iz, jz = idx(Wu.Nz, Wm.Nz)
    sc = (Wm.Nx * Wm.Nz) / (Wu.Nx * Wu.Nz)
    for c in range(3):
        out[c][np.ix_(jx, np.arange(Wm.Ny), jz)] = hy[c][np.ix_(ix, np.arange(Wm.Ny), iz)] * sc
    return Wm.project(out)


def refine_mapped(Wa, ha, Wb):
    """Spectrally interpolate a hybrid state of WaleffeMapped Wa onto Wb (same map parameter a).
    s: point values on a uniform periodic s-grid (period 4) -> Fourier zero-padding/truncation in s
    (the Nyquist mode is dropped); x, z: copy the dealiased Fourier modes.  Exact for band-limited
    data; the result is re-projected on Wb."""
    assert abs(Wa.a - Wb.a) < 1e-14, "map parameter must agree"
    Na, Nb = Wa.Ny, Wb.Ny
    if Na == Nb:
        hy = ha.copy()
    else:
        hs = sf.fft(ha, axis=2)
        ms_a = np.rint(sf.fftfreq(Na) * Na).astype(int)
        keep = np.abs(ms_a) < min(Na, Nb) / 2
        hsb = np.zeros(ha.shape[:2] + (Nb,) + ha.shape[3:], complex)
        hsb[:, :, ms_a[keep] % Nb, :] = hs[:, :, keep, :] * (Nb / Na)
        if Nb > Na:  # coarse Nyquist mode = cos: split equally between +-Na/2 on the fine grid
            ny = Na // 2
            hsb[:, :, ny, :] += 0.5 * hs[:, :, ny, :] * (Nb / Na)
            hsb[:, :, Nb - ny, :] += 0.5 * hs[:, :, ny, :] * (Nb / Na)
        hy = sf.ifft(hsb, axis=2)
    out = np.zeros((3, Wb.Nx, Wb.Ny, Wb.Nz), complex)
    def idx(N, M):
        m = np.rint(sf.fftfreq(N) * N).astype(int)
        k = np.abs(m) < min(N, M) / 3
        return np.where(k)[0], m[k] % M
    ix, jx = idx(Wa.Nx, Wb.Nx)
    iz, jz = idx(Wa.Nz, Wb.Nz)
    sc = (Wb.Nx * Wb.Nz) / (Wa.Nx * Wa.Nz)
    for c in range(3):
        out[c][np.ix_(jx, np.arange(Wb.Ny), jz)] = hy[c][np.ix_(ix, np.arange(Wb.Ny), iz)] * sc
    return Wb.project(out)


def remap(Wa, ha, Wb):
    """Spectrally interpolate a hybrid state from mapped grid Wa (map parameter a_A) onto Wb (any a_B,
    e.g. a_B = 0: the uniform Fourier grid used by the proof).  In y: evaluate the trigonometric
    interpolant in s_A (period 4) at s_A(y_B(s_B)), inverting the map y = s - (a/pi) sin(pi s) by Newton.
    x, z: copy the dealiased Fourier modes.  Exact for data band-limited in s_A."""
    Na = Wa.Ny
    sB = np.arange(Wb.Ny) * 4.0 / Wb.Ny - 1.0
    yB = sB - (Wb.a / np.pi) * np.sin(np.pi * sB)
    sA = yB.copy()
    for _ in range(60):                      # invert y = s - (a/pi) sin(pi s) for s_A
        f = sA - (Wa.a / np.pi) * np.sin(np.pi * sA) - yB
        sA -= f / (1.0 - Wa.a * np.cos(np.pi * sA))
    ms = np.rint(sf.fftfreq(Na) * Na).astype(int)
    ks = 2 * np.pi * ms / 4.0
    E = np.exp(1j * np.outer(sA + 1.0, ks)) / Na          # (NyB, NyA): value at s_A from DFT coefficients
    ny = Na // 2                                          # Nyquist: use cos (real) convention
    E[:, ms == -ny] = np.cos(ny * 2 * np.pi / 4.0 * (sA + 1.0))[:, None] / Na
    hs = sf.fft(ha, axis=2)
    hy = np.einsum("jk,cxkz->cxjz", E, hs, optimize=True)
    out = np.zeros((3, Wb.Nx, Wb.Ny, Wb.Nz), complex)
    def idx(N, M):
        m = np.rint(sf.fftfreq(N) * N).astype(int)
        k = np.abs(m) < min(N, M) / 3
        return np.where(k)[0], m[k] % M
    ix, jx = idx(Wa.Nx, Wb.Nx)
    iz, jz = idx(Wa.Nz, Wb.Nz)
    sc = (Wb.Nx * Wb.Nz) / (Wa.Nx * Wa.Nz)
    for c in range(3):
        out[c][np.ix_(jx, np.arange(Wb.Ny), jz)] = hy[c][np.ix_(ix, np.arange(Wb.Ny), iz)] * sc
    return Wb.project(out)
