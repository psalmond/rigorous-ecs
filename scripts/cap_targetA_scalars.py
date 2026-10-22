"""Rigorous scalar inputs for target A (EQ1 branch, Re = 250, uniform 32x80x40):
delta = ||F(ubar)||_H*  (ball arithmetic, all product modes) and an upper bound on s_minus (branch and bound)."""
import sys, os, time, json; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.mapped import WaleffeMapped
from cap.fourier import Space
from cap import state as st
from cap.strain import s_minus_upper

X = sys.argv[1] if len(sys.argv) > 1 else "results/contRe_targetA/EQA_Re250_uniform_32x80x40.npy"
Re = float(sys.argv[2]) if len(sys.argv) > 2 else 250.0
Nx, Ny, Nz = (int(a) for a in (sys.argv[3:6] if len(sys.argv) > 5 else (32, 80, 40)))
def P(*s): print(*s, flush=True)
W = WaleffeMapped(4*np.pi, np.pi, Nx, Ny, Nz, Re, a=0.0)
h = W.project(W.from_vec(np.load(X)))
band = (int(np.ceil(Nx/3)) - 1, int(np.ceil(Ny/3)) - 1, int(np.ceil(Nz/3)) - 1)
S = Space(0.5, 2.0, band)
S2 = Space(0.5, 2.0, tuple(2*b for b in band))
P(f"=== target scalars: {X}, Re={Re}, band {band}")
c = st.coeffs_from_solver(h, Nx, Ny, Nz, S)
psi = st.potential_from_velocity(c - st.laminar_coeffs(S).mid, S)
ub = st.ubar_from_potential(psi, S)
P(f"ubar (U_lam + curl psi) vs solver coefficients: {np.abs(ub.mid - c).max():.1e}; max ball radius {ub.rad.max():.1e}")
t = time.time()
Pe, e = st.residual_functional(ub, S, Re, S2)
delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
P(f"delta = ||E||_H* <= {delta:.4e}   ({time.time()-t:.0f}s)")
# nontriviality measure ||ubar - U_lam||_H (lower bound: midpoint minus radius effect is negligible here)
d = ub - st.laminar_coeffs(S)
Hn = float(np.sqrt(S.H_norm_sq_upper(d)))
P(f"||ubar - U_lam||_H ~ {Hn:.4e}")
t = time.time()
s_up, s_samp, nev = s_minus_upper(ub, S, log=P, tol=0.02)
P(f"s_minus: sampled {s_samp:.6f}, certified upper bound {s_up:.6f}  ({time.time()-t:.0f}s)")
os.makedirs("results/cap_targetA", exist_ok=True)
np.save("results/cap_targetA/psi.npy", psi)
json.dump(dict(Re=Re, band=band, delta=delta, s_up=s_up, s_samp=s_samp, ubar_minus_lam_H=Hn),
          open("results/cap_targetA/scalars.json", "w"), indent=1)
