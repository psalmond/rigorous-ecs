"""Rigorous scalar inputs of a polished target state: delta, distance to the laminar flow, and s_minus by a
perturbation bound from an earlier certified state.

s_minus bound.  For traceless symmetric S,  -lambda_min(S) <= sqrt(2/3) ||S||_F  (cap.strain, Frobenius route).
With ubar1 = ubar0 + d:   sup_x ||S[ubar1]||_F <= sup_x ||S[ubar0]||_F + sup_x ||S[d]||_F,
                          sup_x ||S[d](x)||_F <= sum_k ||S_k[d]||_F   (cap.strain.lipschitz_upper, power 0).
Hence  s_minus(ubar1) <= s_up_frob(ubar0) + sqrt(2/3) sum_k ||S_k[d]||_F.
The certificate for ubar0 is the branch-and-bound run recorded in results/cap_targetA/scalars.json (s_up_frob) and
logs/cap_targetA_strain_aniso.log; scripts/cap_targetA_strain.py reruns it.
"""
from __future__ import annotations

import hashlib
import numpy as np

from .ball import Ball, U
from .fourier import Space, embed
from . import state as st
from .strain import strain_coeffs, lipschitz_upper


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def polished_state(psi0, S0: Space, psi1, S1: Space, Re, s_up_frob0, log=print):
    ub1 = st.ubar_from_potential(psi1, S1)
    S2 = Space(S1.alpha, S1.gamma, (2 * S1.M, 2 * S1.N, 2 * S1.L))
    Pe, _ = st.residual_functional(ub1, S1, Re, S2)
    delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
    dlam = ub1 - st.laminar_coeffs(S1)
    d_lo, d_up = float(np.sqrt(S1.H_norm_sq_lower(dlam))), float(np.sqrt(S1.H_norm_sq_upper(dlam)))
    diff = ub1 - embed(st.ubar_from_potential(psi0, S0), S0, S1)
    dH = float(np.sqrt(S1.H_norm_sq_upper(diff)))
    sup_d = lipschitz_upper(strain_coeffs(diff, S1), S1, power=0)
    s_up = float((s_up_frob0 + np.sqrt(2.0 / 3.0) * (1 + 4 * U) * sup_d) * (1 + 8 * U))
    log(f"   delta = ||F(ubar)||_H* <= {delta:.4e};  ||ubar - U_lam||_H in [{d_lo:.6f}, {d_up:.6f}];  "
        f"||ubar1 - ubar0||_H <= {dH:.3e};  s_minus <= {s_up_frob0:.6f} + {np.sqrt(2/3)*sup_d:.3e} = {s_up:.6f}")
    return ub1, S2, Pe, dict(Re=float(Re), band=[S1.M, S1.N, S1.L], delta=delta, dist_lam_lo=d_lo, dist_lam_up=d_up,
                             dH=dH, s_up=s_up, s_up_frob0=float(s_up_frob0), strain_sup_diff=float(sup_d))
