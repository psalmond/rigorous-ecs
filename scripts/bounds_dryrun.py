"""Floating-point dry run of the IX-2 coercivity bound for an equilibrium.

For u = Pbar x (saved state), compute
  * the symmetric strain S = sym grad u on a fine (zero-padded) grid,
  * s_minus = max over the slab of the most negative eigenvalue of S (|.|),
  * the tail radius K with K^2 / Re > s_minus (viscous coercivity beats strain),
  * the number of independent unknowns in the finite block |k| < K
    (symmetric, divergence-free: 2 per independent Fourier mode, counted by
    projecting a basis).
This is NOT rigorous (grid sampling of a max); it estimates the size of the
proof and checks prediction W3 / kill criterion K2.

Usage: python scripts/bounds_dryrun.py STATE.npy alpha gamma Re Nx Ny Nz [margin]
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.waleffe import Waleffe  # noqa: E402

path = sys.argv[1]
alpha, gamma, Re = map(float, sys.argv[2:5])
Nx, Ny, Nz = map(int, sys.argv[5:8])
margin = float(sys.argv[8]) if len(sys.argv) > 8 else 2.0
W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, Nx, Ny, Nz, Re)
uh = W.project(W.from_vec(np.load(path)))

# zero-pad to 3x grid for sampling the strain field
F = 3
Wf = Waleffe(W.Lx, W.Lz, F * Nx, F * Ny, F * Nz, Re, syms=())
uhf = np.zeros((3, F * Nx, F * Ny, F * Nz), complex)
ix = np.rint(np.fft.fftfreq(Nx) * Nx)
iy = np.rint(np.fft.fftfreq(Ny) * Ny)
iz = np.rint(np.fft.fftfreq(Nz) * Nz)
I = (ix.astype(int) % (F * Nx))[:, None, None]
J = (iy.astype(int) % (F * Ny))[None, :, None]
Kk = (iz.astype(int) % (F * Nz))[None, None, :]
for c in range(3):
    uhf[c][I, J, Kk] = uh[c] * F**3
grad = np.empty((3, 3) + uhf.shape[1:])
for i in range(3):
    for j in range(3):
        grad[i, j] = Wf.phys((1j * Wf.K[j] * uhf[i])[None])[0]
S = 0.5 * (grad + grad.transpose(1, 0, 2, 3, 4))
Sm = np.moveaxis(S, (0, 1), (-2, -1))
ev = np.linalg.eigvalsh(Sm)  # ascending
s_minus = float(np.max(-ev[..., 0]))
s_lam = np.sqrt(2.0) * np.pi / 2  # laminar max shear |U'| = sqrt(2) pi/2 (strain eig = half of it)
K = np.sqrt(margin * Re * s_minus)
# count unknowns: modes with |k| < K, keep those surviving the symmetric div-free projection
Wc = Waleffe(W.Lx, W.Lz, 2 * int(np.ceil(K / (2 * np.pi / W.Lx))) + 4,
             2 * int(np.ceil(K / (np.pi / 2))) + 4, 2 * int(np.ceil(K / (2 * np.pi / W.Lz))) + 4, Re)
inside = (Wc.K2 < K**2)
# dimension of projected space restricted to |k|<K: trace of the (orthogonal) projector on that set
# P_sym and P_div commute and are orthogonal projectors; trace = sum over modes of rank of the 3x3 block
rng = np.random.default_rng(0)
# Hutchinson-free exact count: the div-free projector has rank 2 for k != 0; symmetry averaging divides
# the orbit count; estimate trace with random probes (cheap and accurate to ~1%)
tr = 0.0
nprobe = 20
for _ in range(nprobe):
    z = rng.standard_normal((3,) + Wc.KX.shape)
    zh = Wc.spec(z) * inside[None]
    pz = Wc.project_div(Wc.project_sym(zh))
    tr += np.real(np.sum(np.conj(zh) * pz)) / np.real(np.sum(np.conj(zh) * zh)) * (2 * inside.sum() * 3) / 2
tr /= nprobe
print(f"state: {path}")
print(f"max |negative strain eigenvalue| s_minus = {s_minus:.4f}   (laminar: {s_lam/2:.4f})")
print(f"tail radius K = sqrt({margin} * Re * s_minus) = {K:.1f}")
print(f"modes with |k| < K on the extended torus: {inside.sum()}")
print(f"estimated real unknowns in the finite block (symmetric, div-free): {tr:.0f}")
print(f"dense float64 inverse of that block: {tr**2 * 8 / 1e9:.2f} GB")
