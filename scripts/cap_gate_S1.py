"""Gate S1/S3a: proof-domain residual for EQ1 (Re 600) on the uniform grid 32x96x32.
Checks: (1) ubar = U_lam + curl psi reproduces the solver coefficients;
(2) the rigorous (ball) residual midpoint agrees with an independent alias-free numpy computation and encloses it;
(3) in-band agreement with the solver rhs (approximate: the solver aliases in y);  (4) delta = ||E||_H*."""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.mapped import WaleffeMapped, remap
from cap.fourier import Space, embed
from cap.ball import Ball
from cap import state as st

Re = 600.0; Nx, Ny, Nz = 32, 96, 32
WA = WaleffeMapped(4*np.pi, np.pi, 32, 96, 32, Re, a=0.6)
hA = WA.project(WA.from_vec(np.load("results/refine_EQ1_Nz32_Ny96/xB.npy")))
WU = WaleffeMapped(4*np.pi, np.pi, Nx, Ny, Nz, Re, a=0.0)
hU = remap(WA, hA, WU)
S = Space(0.5, 2.0, (10, 31, 10))
S2 = Space(0.5, 2.0, (20, 62, 20))
c = st.coeffs_from_solver(hU, Nx, Ny, Nz, S)
psi = st.potential_from_velocity(c - st.laminar_coeffs(S).mid, S)
t = time.time()
ub = st.ubar_from_potential(psi, S)
print(f"(1) ubar vs solver coeffs: max |diff| = {np.abs(ub.mid - c).max():.1e}, max radius {ub.rad.max():.1e}")
Pe, e = st.residual_functional(ub, S, Re, S2)
print(f"    residual computed in {time.time()-t:.0f}s;  max radius of Pi e: {Pe.rad.max():.1e}")

# (2) independent alias-free numpy computation of e (all modes)
P = (64, 128, 64)
def phys(cc):
    A = np.zeros(cc.shape[:-3] + P, complex)
    A[..., S.m % P[0], S.n % P[1], S.l % P[2]] = cc
    return np.fft.ifftn(A, axes=(-3, -2, -1)) * np.prod(P)
K = [0.5*S.m, (np.pi/2)*S.n, 2.0*S.l]
u = phys(ub.mid)
adv = np.zeros_like(u)
for i in range(3):
    for j in range(3):
        adv[i] += u[j] * phys(1j*K[j]*ub.mid[i])
A = np.fft.fftn(adv, axes=(-3, -2, -1)) / np.prod(P)
nl = A[:, S2.m % P[0], S2.n % P[1], S2.l % P[2]]
k2b = (0.5*S2.m)**2 + ((np.pi/2)*S2.n)**2 + (2.0*S2.l)**2
e_np = nl + embed(ub, S, S2).mid * k2b[None] / Re - embed(st.forcing_coeffs(S, Re), S, S2).mid
d = np.abs(e_np - e.mid)
print(f"(2) numpy alias-free vs ball midpoint: max |diff| = {d.max():.1e}; max radius of e = {e.rad.max():.1e}; "
      f"diff <= radius + 1e-15 (numpy's own rounding) everywhere: {bool(np.all(d <= e.rad + 1e-15))}")

# (3) in-band vs solver rhs
rc = st.coeffs_from_solver(WU.rhs(hU), Nx, Ny, Nz, S)
sl = (slice(None), slice(S2.M-S.M, S2.M+S.M+1), slice(S2.N-S.N, S2.N+S.N+1), slice(S2.L-S.L, S2.L+S.L+1))
print(f"(3) in-band max |Pi e + solver rhs| = {np.abs(Pe.mid[sl] + rc).max():.1e} (max |rhs| {np.abs(rc).max():.1e}; solver aliases in y)")

# (4) delta
d2 = S2.Hstar_norm_sq_upper(Pe)
ob = Pe.absmax().copy(); ob[sl] = 0
print(f"(4) delta = ||E||_H* <= {np.sqrt(d2):.3e};  out-of-band max |Pi e| = {ob.max():.1e}")
