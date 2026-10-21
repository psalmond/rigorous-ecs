"""Pseudospectral Navier-Stokes solver for Waleffe flow.

Waleffe flow: incompressible NS in (x, y, z) with x, z periodic (Lx, Lz) and
stress-free (free-slip) walls at y = -1, +1, driven by the body force

    f = (sqrt(2) pi^2 / (4 Re)) sin(pi y / 2) e_x,

whose steady laminar response is U = sqrt(2) sin(pi y / 2) e_x (rms velocity 1;
Re = U_rms * h / nu with h the half-gap), following Beaume, Knobloch et al.

Free-slip walls (v = 0, du/dy = dw/dy = 0) are encoded *exactly* by extending
y to the period-4 interval [-1, 3) and restricting to the mirror-symmetric
subspace (u, w even and v odd about y = 1, equivalently about y = -1).  In
that subspace the Fourier series in Y = y + 1 are cosine series for u, w and
sine series for v in eta = pi (y + 1) / 2, i.e. exactly the free-slip basis.
So the whole problem is triply periodic and every operation is a pure
Fourier operation -- which is also the setting needed for the later
computer-assisted proof.

Conventions
-----------
* Grid: x_i = i Lx/Nx, Y_j = j 4/Ny (y = Y - 1), z_k = k Lz/Nz.
  Ny counts points on the *extended* period-4 interval (must be even).
* Spectral arrays uh have shape (3, Nx, Ny, Nz), complex, numpy FFT ordering,
  coefficients of exp(i (kx x + ky Y + kz z)).
* The state is the *total* velocity (laminar profile included).
* Dealiasing: 2/3 rule (modes with |m| >= N/3 in any direction are zeroed).

Symmetries (all act as  (S u)_c(X) = s_c u_c(R X + a)  in grid coordinates)
------------------------------------------------------------------------------
* 'wall': free-slip mirror about y = 1:  signs (+,-,+), Y -> -Y.
* 's1'  : [u,v,w](x,y,z) -> [u,v,-w](x + Lx/2, y, -z).
* 's2'  : [u,v,w](x,y,z) -> [-u,-v,w](-x + Lx/2, -y, z + Lz/2).
  (s1, s2 generate the symmetry group of the Nagata/EQ1 family in plane
  Couette flow; Waleffe flow has the same base-flow parity in y.)
"""

from __future__ import annotations

import numpy as np
import scipy.fft as sf

WORKERS = 2

SYMS = {
    #          component signs      R (x, Y, z)      shift a: fractions of (Lx, 4, Lz)
    "wall": ((1.0, -1.0, 1.0), (1, -1, 1), (0.0, 0.0, 0.0)),
    "s1": ((1.0, 1.0, -1.0), (1, 1, -1), (0.5, 0.0, 0.0)),
    "s2": ((-1.0, -1.0, 1.0), (-1, -1, 1), (0.5, 0.5, 0.5)),
}


def _flip_index(a: np.ndarray, axis: int) -> np.ndarray:
    """Return array b with b[m] = a[-m mod N] along `axis`."""
    return np.roll(np.flip(a, axis=axis), 1, axis=axis)


class Waleffe:
    def __init__(self, Lx, Lz, Nx, Ny, Nz, Re, syms=("wall", "s1", "s2")):
        assert Ny % 2 == 0 and Nx % 2 == 0 and Nz % 2 == 0
        self.Lx, self.Lz, self.Re = float(Lx), float(Lz), float(Re)
        self.Nx, self.Ny, self.Nz = Nx, Ny, Nz
        self.L = np.array([self.Lx, 4.0, self.Lz])
        self.syms = tuple(syms)
        self.x = np.arange(Nx) * self.Lx / Nx
        self.Y = np.arange(Ny) * 4.0 / Ny
        self.y = self.Y - 1.0
        self.z = np.arange(Nz) * self.Lz / Nz
        mx = sf.fftfreq(Nx) * Nx
        my = sf.fftfreq(Ny) * Ny
        mz = sf.fftfreq(Nz) * Nz
        kx = 2 * np.pi * mx / self.Lx
        ky = 2 * np.pi * my / 4.0
        kz = 2 * np.pi * mz / self.Lz
        self.KX, self.KY, self.KZ = np.meshgrid(kx, ky, kz, indexing="ij")
        self.K = np.stack([self.KX, self.KY, self.KZ])
        self.K2 = self.KX**2 + self.KY**2 + self.KZ**2
        MX, MY, MZ = np.meshgrid(mx, my, mz, indexing="ij")
        self.mask = (np.abs(MX) < Nx / 3) & (np.abs(MY) < Ny / 3) & (np.abs(MZ) < Nz / 3)
        self.K2inv = np.zeros_like(self.K2)
        nz = self.K2 > 0
        self.K2inv[nz] = 1.0 / self.K2[nz]
        # forcing and laminar state
        Yg = np.broadcast_to(self.y[None, :, None], (Nx, Ny, Nz))
        f = np.zeros((3, Nx, Ny, Nz))
        f[0] = np.sqrt(2.0) * np.pi**2 / (4.0 * self.Re) * np.sin(np.pi * Yg / 2.0)
        self.fh = self.spec(f)
        lam = np.zeros((3, Nx, Ny, Nz))
        lam[0] = np.sqrt(2.0) * np.sin(np.pi * Yg / 2.0)
        self.lam = lam
        self.lamh = self.spec(lam)
        # optional extra (homotopy) body force, spectral, already projected; zero by default
        self.gh = np.zeros_like(self.fh)
        # cached symmetry phases
        self._phase = {}
        for name, (s, R, a) in SYMS.items():
            a_abs = np.array(a) * self.L
            self._phase[name] = np.exp(
                1j * (R[0] * self.KX * a_abs[0] + R[1] * self.KY * a_abs[1] + R[2] * self.KZ * a_abs[2])
            )

    def set_Re(self, Re):
        """Change Re in place (forcing scales as 1/Re so the laminar state is fixed)."""
        self.fh *= self.Re / float(Re)
        self.Re = float(Re)

    # ---------------------------------------------------------------- transforms
    def spec(self, u):
        return sf.fftn(u, axes=(1, 2, 3), workers=WORKERS)

    def phys(self, uh):
        return sf.ifftn(uh, axes=(1, 2, 3), workers=WORKERS).real

    # ---------------------------------------------------------------- projections
    def project_div(self, uh):
        kdotu = np.einsum("i...,i...->...", self.K, uh)
        out = uh - self.K * (kdotu * self.K2inv)[None]
        out[:, 0, 0, 0] = 0.0
        return out

    def apply_sym(self, uh, name):
        s, R, _ = SYMS[name]
        out = uh
        for ax, r in enumerate(R):
            if r == -1:
                out = _flip_index(out, ax + 1)
        out = out * self._phase[name][None]
        return out * np.array(s)[:, None, None, None]

    def project_sym(self, uh):
        out = uh
        for name in self.syms:
            out = 0.5 * (out + self.apply_sym(out, name))
        return out

    def project(self, uh):
        """Projection onto the solution space: dealiased, symmetric, div-free."""
        return self.project_div(self.project_sym(uh * self.mask))

    # ---------------------------------------------------------------- operators
    def curl(self, uh):
        kx, ky, kz = self.K
        return 1j * np.stack([ky * uh[2] - kz * uh[1], kz * uh[0] - kx * uh[2], kx * uh[1] - ky * uh[0]])

    def nonlin(self, uh):
        """P[ u x omega ] (rotational form; pressure absorbed by projection)."""
        u = self.phys(uh)
        w = self.phys(self.curl(uh))
        uxw = np.stack([u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]])
        return self.project(self.spec(uxw))

    def dnonlin(self, uh, vh):
        """Derivative of nonlin at uh in direction vh."""
        u = self.phys(uh)
        wu = self.phys(self.curl(uh))
        v = self.phys(vh)
        wv = self.phys(self.curl(vh))
        a = np.stack([u[1] * wv[2] - u[2] * wv[1], u[2] * wv[0] - u[0] * wv[2], u[0] * wv[1] - u[1] * wv[0]])
        b = np.stack([v[1] * wu[2] - v[2] * wu[1], v[2] * wu[0] - v[0] * wu[2], v[0] * wu[1] - v[1] * wu[0]])
        return self.project(self.spec(a + b))

    def rhs(self, uh):
        """du/dt for the projected system."""
        return self.nonlin(uh) - self.K2 / self.Re * uh + self.project(self.fh) + self.gh

    # ---------------------------------------------------------------- generic linear-operator interface
    # (shared with ecs.mapped.WaleffeMapped so Newton/continuation/eigs code is grid-agnostic)
    def visc(self, h):
        """Viscous operator L h = (1/Re) Lap h."""
        return -self.K2 / self.Re * h

    def stokes_solve(self, h):
        """L^{-1} h on the non-kernel modes (kernel = mean modes, mapped to 0)."""
        return -self.Re * self.K2inv * h

    def cn_apply(self, h, ex, dt):
        """One CN(implicit L)/AB(explicit ex) update: (I - dt/2 L)^{-1}[(I + dt/2 L) h + dt ex]."""
        Lop = -self.K2 / self.Re
        return ((1 + 0.5 * dt * Lop) * h + dt * ex) / (1 - 0.5 * dt * Lop)

    # ---------------------------------------------------------------- norms
    def norm(self, uh):
        """L2 norm over the physical slab |y| <= 1, normalised by volume (= rms)."""
        # Parseval on the extended domain; the symmetric extension doubles the
        # integral, so the mean over the extended domain equals the slab mean.
        n = self.Nx * self.Ny * self.Nz
        return np.sqrt(np.sum(np.abs(uh) ** 2) / n**2)

    def energy(self, uh):
        return 0.5 * self.norm(uh) ** 2

    def dissipation(self, uh):
        """Volume-mean |grad u|^2 / Re ... returned as mean |curl u|^2 (equal for div-free)."""
        n = self.Nx * self.Ny * self.Nz
        return np.sum(self.K2 * np.abs(uh) ** 2) / n**2

    def input_power(self, uh):
        """Volume-mean f . u."""
        n = self.Nx * self.Ny * self.Nz
        return np.real(np.sum(np.conj(self.fh) * uh)) / n**2

    # ---------------------------------------------------------------- vectorisation for Newton
    def to_vec(self, uh):
        return self.phys(uh).ravel()

    def from_vec(self, x):
        return self.spec(x.reshape(3, self.Nx, self.Ny, self.Nz))

    # ---------------------------------------------------------------- time stepping (CNAB2)
    def step(self, uh, dt, nsteps, Nprev=None):
        fh = self.project(self.fh) + self.gh
        N0 = self.nonlin(uh) if Nprev is None else Nprev
        Nm = N0
        first = Nprev is None
        for _ in range(nsteps):
            N0 = self.nonlin(uh)
            if first:
                Nex = N0  # Euler start for the explicit part
                first = False
            else:
                Nex = 1.5 * N0 - 0.5 * Nm
            uh = self.project(self.cn_apply(uh, Nex + fh, dt))
            Nm = N0
        return uh, Nm
