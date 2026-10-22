"""FLOAT (non-rigorous) estimate of ||L^{-1}||_{H*->H} at target A by dense Galerkin on a moderate invariant band:
basis orthonormalised in H within each k-orbit, so  ||L^{-1}|| ~ 1/sigma_min(A),  A_ij = <L b_j, b_i>_L2 (|T| included).
sigma_min from LU + power iteration on A^{-T} A^{-1}.  Compare two bands to judge convergence.
Usage: float_Linv_dense.py Re M N L   (target A state)"""
import sys, os, time, json; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from scipy import sparse
from scipy.linalg import lu_factor, lu_solve
from cap.fourier import Space
from cap import state as st
from cap.linear import Problem
from cap.basis import invariant_potential_basis
from cap.ball import Ball
from cap.verify import galerkin

def P(*s): print(*s, flush=True)
Re = float(sys.argv[1]); band = tuple(int(a) for a in sys.argv[2:5])
d = json.load(open("results/cap_targetA/scalars.json"))
Su = Space(0.5, 2.0, tuple(d["band"])); ub = st.ubar_from_potential(np.load("results/cap_targetA/psi.npy"), Su)
Ss = Space(0.5, 2.0, band); shape = (3,) + Ss.shape
t = time.time()
PsiS, reps = invariant_potential_basis(Ss, sparse=True)
vol = Ss.volume_mid
k2w = np.tile(Ss.k2.mid.real.ravel(), 3)
groups = {}
for k, r in enumerate(reps):
    groups.setdefault(r, []).append(k)
rows = []
for r, ks in groups.items():
    Pk = PsiS[ks]
    B = sparse.vstack([sparse.csr_matrix(Ss.curl(Ball.exact(Pk[i].toarray().reshape(shape))).mid.reshape(1, -1)) for i in range(len(ks))])
    G = vol * (B.conj() @ B.multiply(k2w[None, :]).T).real.toarray()
    w, V = np.linalg.eigh(G)
    T = V / np.sqrt(w)[None, :]                         # columns: G^{-1/2}
    rows.append(sparse.csr_matrix(T.T @ Pk.toarray()))
Q = sparse.vstack(rows).tocsr()
nb = Q.shape[0]
P(f"=== target A Re={Re}, band {band}: {nb} H-orthonormal invariant functions ({time.time()-t:.0f}s)")
prob = Problem(ub, Su, Re, 0.0, 0.1, Ss)
A, _, _ = galerkin(prob, Q)
P(f"   Galerkin assembled ({time.time()-t:.0f}s)")
lu = lu_factor(A, overwrite_a=True, check_finite=False)
x = np.random.default_rng(0).standard_normal(nb); x /= np.linalg.norm(x)
prev = 0
for it in range(200):
    y = lu_solve(lu, x)
    z = lu_solve(lu, y, trans=1)
    lam = np.linalg.norm(z); x = z / lam
    if it % 10 == 9:
        P(f"   it {it+1}: ||L^-1|| ~ {np.sqrt(lam):.6e}")
    if abs(lam - prev) < 1e-8 * lam:
        break
    prev = lam
P(f"=== RESULT band {band}: ||L^-1||_(H*->H) ~ {np.sqrt(lam):.6e}  (power its {it+1}; {time.time()-t:.0f}s)")
