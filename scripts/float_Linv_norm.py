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
its = []
def solve(op, b):
    cnt = [0]
    x, info = gmres(op, b, rtol=1e-9, atol=0, restart=300, maxiter=20, callback=lambda r: cnt.__setitem__(0, cnt[0] + 1), callback_type="pr_norm")
    its.append(cnt[0])
    if info != 0: P(f"   gmres info {info}")
    return x
def B(x):
    x = Pi(x.reshape(shape)).ravel()
    y = solve(Aop, x)
    z = solve(AHop, y)
    return Pi(z.reshape(shape)).ravel()
t = time.time()
vals = eigsh(LinearOperator((n, n), matvec=B, dtype=complex), k=4, which="LM", tol=1e-4, return_eigenvectors=False,
             v0=Pi(np.random.default_rng(0).standard_normal(shape) * (1 + 0j)).ravel())
vals = np.sort(vals.real)[::-1]
norm = Re * np.sqrt(vals)
P(f"=== {which} Re={Re} band {band}: ||L^-1||_(H*->H) ~ {norm[0]:.4e}  (next {norm[1:]});  "
  f"GMRES its mean {np.mean(its):.0f} max {max(its)};  {len(its)} solves, {time.time()-t:.0f}s")
