"""FLOAT evidence for the instability criterion (docs/INSTABILITY_PLAN.md).  Nothing here is rigorous.

    python scripts/instability_float.py Re PSI.npy M N L  s_up K_N

On the band (M, N, L): the Galerkin matrices A (of L = DF(ubar)) and A_mu (of L_mu), the growth rates
sigma (eigenvalues of -A against the L2 Gram), the sign of det A, and the emulation on this band of the
matrix of the finite-rank identity, G - mu C with C = Phi^T Gram A_mu^{-1} Gram Phi over the basis functions
with |k| < K_N.
"""
import sys, os, json, time
import numpy as np
from scipy.linalg import eigvals, cholesky, solve_triangular, lu_factor
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cap.ball import Ball
from cap.fourier import Space
from cap import scale
from cap.linear import Problem

def slogdet_sign(M):
    lu, piv = lu_factor(M)
    d = np.diag(lu)
    return int(np.prod(np.sign(d)) * (-1) ** int((piv != np.arange(len(piv))).sum())), float(np.abs(d).min()), float(np.abs(d).max())

Re, psi_path = float(sys.argv[1]), sys.argv[2]
band = tuple(int(a) for a in sys.argv[3:6]); s_up, KN = float(sys.argv[6]), float(sys.argv[7])
mu = s_up * (1 + 1e-6)
S = Space(0.5, 2.0, band)
t0 = time.time()
B = scale.build_basis(S, log=lambda *a: None)
vol = S.volume_mid
from cap import state as st
ub = st.ubar_from_potential(np.load(psi_path), S)
A = np.array(scale.galerkin_parallel(Problem(ub, S, Re, 0.0, 0.1, S), B, log=lambda *a: None)[0])
GL = (B.GL[0] * vol).toarray()
inN = B.k2hi < KN ** 2
A_mu = A + mu * GL * inN[None, :]
# growth rates: G da/dt = -A a
Lc = cholesky(GL, lower=True)
Ms = solve_triangular(Lc, solve_triangular(Lc, -A, lower=True).T, lower=True).T
ev = eigvals(Ms)
uns = ev[ev.real > 0]; uns = uns[np.argsort(-uns.real)]
n_real = int((np.abs(uns.imag) < 1e-9 * np.maximum(1, np.abs(uns))).sum())
sA = slogdet_sign(A); sAmu = slogdet_sign(A_mu)
idx = np.where(inN)[0]
X = np.linalg.solve(A_mu, GL[:, idx])
Cw = GL[idx, :] @ X
Aw = GL[np.ix_(idx, idx)] - mu * Cw
sW = slogdet_sign(Aw)
near0 = ev[np.argsort(np.abs(ev))[:3]]
print(f"Re = {Re:g}, band {band}, {B.nb} functions, N_band = {len(idx)} with |k| < {KN}  ({time.time()-t0:.0f}s)")
print(f"  eigenvalues with positive real part: {len(uns)}, of which real: {n_real}")
for z in uns:
    print(f"     sigma = {z.real:+.6f} {z.imag:+.6f}i")
print(f"  eigenvalues nearest zero: " + ", ".join(f"{z.real:+.5f}{z.imag:+.5f}i" for z in near0))
print(f"  sign det A (Galerkin L) = {sA[0]:+d}    sign det A_mu = {sAmu[0]:+d}    sign det(G - mu C) emulated = {sW[0]:+d}"
      f"    (-1)^(number of real positive eigenvalues) = {(-1) ** n_real:+d}")
json.dump(dict(Re=Re, band=list(band), nb=int(B.nb), N_band=int(len(idx)), unstable=[[float(z.real), float(z.imag)] for z in uns],
               n_unstable=int(len(uns)), n_real_unstable=n_real, sign_det_A=sA[0], sign_det_Amu=sAmu[0], sign_det_GmuC=sW[0]),
          open(os.path.join(ROOT, "results", "contProof_%d_%d_%d" % band, f"instability_float_Re{Re:g}.json"), "w"), indent=1)
