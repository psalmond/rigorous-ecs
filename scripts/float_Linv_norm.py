"""FLOAT (non-rigorous) estimate of ||L^{-1}||_{H* -> H} for the linearisation L at a base flow ubar, restricted to
the G-invariant divergence-free fields on a Fourier band.  Used for go/no-go before the rigorous run:
NK needs 4 C_L^2 C_B delta < 1, and C_L >= ||L^{-1}||.

Scaled operator  A = D Pi L Pi D  (D = diag 1/|k|, Pi = Leray o symmetrisation; all commute per |k|), so that
||L^{-1}||_{H*->H} = ||A^{-1}||_2.  Lanczos (eigsh) on Pi A^{-H} A^{-1} Pi, each application two GMRES solves.
Usage:  float_Linv_norm.py laminar Re M N L      |   float_Linv_norm.py targetA Re M N L
"""
import sys, os, time, json; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from scipy.sparse.linalg import LinearOperator, gmres, eigsh
from cap.fourier import Space
from cap import state as st
from cap.linear import Problem

def P(*s): print(*s, flush=True)
which = sys.argv[1]; Re = float(sys.argv[2]); band = tuple(int(a) for a in sys.argv[3:6])
if which == "laminar":
    Su = Space(0.5, 2.0, (1, 2, 1)); ub = st.laminar_coeffs(Su)
else:
    d = json.load(open("results/cap_targetA/scalars.json"))
    Su = Space(0.5, 2.0, tuple(d["band"])); ub = st.ubar_from_potential(np.load("results/cap_targetA/psi.npy"), Su)
Ss = Space(0.5, 2.0, band)
prob = Problem(ub, Su, Re, 0.0, 0.1, Ss)
shape = (3,) + Ss.shape
k2 = Ss.k2.mid.real; nz = ~Ss.zero
Dinv = np.zeros(Ss.shape); Dinv[nz] = 1 / np.sqrt(k2[nz])
K = [Ss.alpha * Ss.m, (np.pi / 2) * Ss.n, Ss.gamma * Ss.l]

def Pi(v):
    v = Ss.sym_project(v)
    kv = sum(K[i] * v[i] for i in range(3))
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(nz, kv / np.where(nz, k2, 1), 0)
    v = np.stack([v[i] - K[i] * f for i in range(3)]) * nz[None]
    return v

nmv = [0]
def A(x, adj=False):
    nmv[0] += 1
    v = Pi(x.reshape(shape) * Dinv[None])
    w = Pi(prob.apply_float(v, adjoint=adj)) * Dinv[None] * Re
    return (w + (x.reshape(shape) - Pi(x.reshape(shape)))).ravel()     # identity on the complement

n = int(np.prod(shape))
Aop = LinearOperator((n, n), matvec=lambda x: A(x), dtype=complex)
AHop = LinearOperator((n, n), matvec=lambda x: A(x, True), dtype=complex)
# ---- two-level preconditioner: exact Galerkin inverse on the invariant modes |k| < K0, identity elsewhere
K0 = float(os.environ.get("K0", "0"))
Q = None
if K0 > 0:
    from scipy import sparse
    from scipy.linalg import lu_factor, lu_solve
    from cap.basis import invariant_potential_basis
    from cap.ball import Ball
    t0 = time.time()
    Psc, reps = invariant_potential_basis(Ss, K=K0, sparse=True)
    cols, groups = [], {}
    for k in range(Psc.shape[0]):
        b = Ss.curl(Ball.exact(Psc[k].toarray().reshape(shape))).mid
        x = (b * np.sqrt(np.where(nz, k2, 0))[None]).ravel()             # scaled coordinates x = |k| v
        groups.setdefault(reps[k], []).append(x)
    for r, xs in groups.items():                                           # orthonormalise within each orbit
        M = np.array(xs).T
        idx = np.nonzero(np.abs(M).sum(axis=1))[0]
        q, _ = np.linalg.qr(M[idx])
        for c in range(q.shape[1]):
            v = np.zeros(n, complex); v[idx] = q[:, c]
            cols.append(sparse.csc_matrix(v.reshape(-1, 1)))
    Q = sparse.hstack(cols).tocsc(); nc = Q.shape[1]
    Ac = np.zeros((nc, nc), complex)
    for j in range(nc):
        Ac[:, j] = Q.conj().T @ A(Q[:, j].toarray().ravel())
    luA = lu_factor(Ac); luAH = lu_factor(Ac.conj().T)
    P(f"   coarse space K0={K0}: {nc} functions, cond(Ac) ~ {np.linalg.cond(Ac):.2e}  ({time.time()-t0:.0f}s)")

def Minv(r, adj=False):
    if Q is None:
        return r
    c = Q.conj().T @ r
    return r - Q @ c + Q @ lu_solve(luAH if adj else luA, c)

t = time.time()
its = []
def solve(op, b, adj=False):
    cnt = [0]
    AP = LinearOperator(op.shape, matvec=lambda y: op.matvec(Minv(y, adj)), dtype=complex)
    y, info = gmres(AP, b, rtol=1e-9, atol=0, restart=150, maxiter=40, callback=lambda r: cnt.__setitem__(0, cnt[0] + 1), callback_type="pr_norm")
    its.append(cnt[0])
    if info != 0: P(f"   gmres info {info}")
    if len(its) <= 6 or len(its) % 10 == 0: P(f"   {len(its)} solves, last {cnt[0]} its, {time.time()-t:.0f}s")
    return Minv(y, adj)
def B(x):
    x = Pi(x.reshape(shape)).ravel()
    y = solve(Aop, x)
    z = solve(AHop, y, adj=True)
    return Pi(z.reshape(shape)).ravel()
vals = eigsh(LinearOperator((n, n), matvec=B, dtype=complex), k=4, which="LM", tol=1e-4, return_eigenvectors=False,
             v0=Pi(np.random.default_rng(0).standard_normal(shape) * (1 + 0j)).ravel())
vals = np.sort(vals.real)[::-1]
norm = Re * np.sqrt(vals)
P(f"=== {which} Re={Re} band {band}: ||L^-1||_(H*->H) ~ {norm[0]:.4e}  (next {norm[1:]});  "
  f"GMRES its mean {np.mean(its):.0f} max {max(its)};  {len(its)} solves, {time.time()-t:.0f}s")
